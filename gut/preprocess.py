"""QC (fastp) and host-read removal (bowtie2 vs GRCh38).

Stool DNA is typically <10% human, but those reads are YOUR genome: they're removed before
anything else touches the data, and only the dehosted reads feed profiling. The human
fraction is recorded because a very high one means low microbial depth.
"""

from __future__ import annotations

import json
import shutil
import tempfile
from pathlib import Path

from gut import config, samples
from gut.util import docker, log, fingerprint, completed, mark_completed, require_completed, sample_locked, reference_locked
from gut.setup import index_files


def qc_paths(s: samples.Sample) -> dict[str, Path]:
    d = config.QC_DIR / s.sample_id
    return {"dir": d, "r1": d / "trimmed_1.fq.gz", "r2": d / "trimmed_2.fq.gz",
            "json": d / "fastp.json", "html": d / "fastp.html"}


@sample_locked
def qc(sample_id: str) -> dict[str, Path]:
    s = samples.get(sample_id)
    samples.verify_reads(s)
    p = qc_paths(s)
    inputs = fingerprint([s.r1] + ([s.r2] if s.r2 else []),
                         {"image": config.IMAGES["fastp"], "length": 50, "threads": min(config.THREADS, 16)})
    outputs = [p["r1"], p["json"], p["html"]] + ([p["r2"]] if s.paired else [])
    stamp = p["dir"] / ".qc.done.json"
    if completed(stamp, inputs, outputs):
        log.info("%s: qc done, skipping", sample_id)
        return p
    p["dir"].mkdir(parents=True, exist_ok=True)
    stamp.unlink(missing_ok=True)
    for output in outputs:
        output.unlink(missing_ok=True)
    args = ["fastp", "-i", str(s.r1), "-o", str(p["r1"]),
            "--json", str(p["json"]), "--html", str(p["html"]),
            "--thread", str(min(config.THREADS, 16)), "--length_required", "50"]
    if s.paired:
        args += ["-I", str(s.r2), "-O", str(p["r2"]), "--detect_adapter_for_pe"]
    docker("fastp", args, mounts=[s.r1.parent, p["dir"]] + ([s.r2.parent] if s.r2 else []))
    mark_completed(stamp, inputs, outputs)
    return p


def dehost_paths(s: samples.Sample) -> dict[str, Path]:
    d = config.DEHOST_DIR / s.sample_id
    return {"dir": d, "r1": d / "clean_1.fq.gz", "r2": d / "clean_2.fq.gz",
            "single": d / "clean.fq.gz", "log": d / "bowtie2.log",
            "summary": d / "dehost.json"}


@sample_locked
@reference_locked(shared=True)
def dehost(sample_id: str) -> dict[str, Path]:
    s = samples.get(sample_id)
    samples.verify_reads(s)
    q, p = qc_paths(s), dehost_paths(s)
    require_completed(q["dir"] / ".qc.done.json")
    indices = index_files(config.HOST_BT2_INDEX)
    if not indices:
        raise SystemExit(f"incomplete bowtie2 index at {config.HOST_BT2_INDEX} — run setup")
    require_completed(config.HOST_BT2_INDEX.parent / ".host-index.done.json")
    reads = [q["r1"], q["r2"]] if s.paired else [q["r1"]]
    inputs = fingerprint(reads + [q["json"]] + indices, {"bowtie2": config.IMAGES["bowtie2"],
                         "samtools": config.IMAGES["samtools"], "filter": "both-unmapped-v2-mate-suffix"})
    outputs = [p["log"], p["summary"]] + ([p["r1"], p["r2"]] if s.paired else [p["single"]])
    stamp = p["dir"] / ".dehost.done.json"
    if completed(stamp, inputs, outputs):
        log.info("%s: dehost done, skipping", sample_id)
        return p
    p["dir"].mkdir(parents=True, exist_ok=True)
    stamp.unlink(missing_ok=True)
    for output in outputs:
        output.unlink(missing_ok=True)
    private_dir = Path(tempfile.mkdtemp(prefix=".dehost-private-", dir=p["dir"]))
    sam = private_dir / "pending.sam"
    args = ["bowtie2", "-p", str(config.THREADS), "--very-sensitive", "--reorder",
            "-x", str(config.HOST_BT2_INDEX), "-S", str(sam)]
    args += (["-1", str(q["r1"]), "-2", str(q["r2"])] if s.paired
             else ["-U", str(q["r1"])])
    mounts = [q["dir"], p["dir"], config.HOST_BT2_INDEX.parent]
    try:
        res = docker("bowtie2", args, mounts=mounts, capture=True)
        p["log"].write_text(res.stderr)
        # Require both reads to be unmapped. Exclude secondary/supplementary alignments.
        flags = "12" if s.paired else "4"
        counts = docker("samtools", ["samtools", "view", "-c", "-f", flags, "-F", "2304", str(sam)],
                        mounts=[p["dir"]], capture=True)
        kept = int(counts.stdout.strip())
        # Keep the /1 and /2 mate suffixes: HUMAnN keys reads by name, so identical mate
        # names make it count each pair as one read.
        fastq = ["samtools", "fastq", "-f", flags, "-F", "2304", "-N" if s.paired else "-n"]
        if s.paired:
            fastq += ["-1", str(p["r1"]), "-2", str(p["r2"]), "-0", "/dev/null", "-s", "/dev/null"]
        else:
            fastq += ["-0", str(p["single"]), "-s", "/dev/null"]
        docker("samtools", fastq + [str(sam)], mounts=[p["dir"]])
        total = json.loads(q["json"].read_text())["summary"]["after_filtering"]["total_reads"]
        if total <= 0 or kept > total or (s.paired and kept % 2):
            raise RuntimeError("invalid dehosting read counts")
        p["summary"].write_text(json.dumps({"alignment_rate": _overall_rate(res.stderr),
            "input_reads": total, "retained_reads": kept, "removed_fraction": (total - kept) / total}, indent=2))
        mark_completed(stamp, inputs, outputs)
    finally:
        shutil.rmtree(private_dir)

    return p


def _overall_rate(bowtie2_stderr: str) -> float | None:
    for line in bowtie2_stderr.splitlines():
        if "overall alignment rate" in line:
            return float(line.split("%")[0]) / 100
    return None


def clean_reads(s: samples.Sample) -> list[Path]:
    p = dehost_paths(s)
    return [p["r1"], p["r2"]] if s.paired else [p["single"]]
