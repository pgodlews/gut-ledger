"""Taxonomic (MetaPhlAn 4.1) and functional (HUMAnN 3.9) profiling.

MetaPhlAn runs once; HUMAnN reuses its profile (--taxonomic-profile) so both describe the
same taxa and HUMAnN never invokes its bundled MetaPhlAn (see config.IMAGES). HUMAnN wants
a single FASTQ, so the dehosted mates are concatenated — standard practice, HUMAnN ignores
pairing.
"""

from __future__ import annotations

import shutil
import json
from pathlib import Path

from gut import config, samples
from gut.preprocess import clean_reads, dehost_paths
from gut.reference import verify_record
from gut.util import docker, log, fingerprint, completed, mark_completed, require_completed, sample_locked, reference_locked


def validate_profile_references(s: samples.Sample) -> None:
    """Validate both reference contents and the identities used by completed profiles."""
    mpa = verify_record(config.METAPHLAN_DB_DIR)
    db = config.HUMANN_DB_DIR
    refs = {name: verify_record(db / name)
            for name in ("chocophlan", "uniref", "utility_mapping")}
    try:
        ts = json.loads((taxa_paths(s)["dir"] / ".taxa.done.json").read_text())
        fs = json.loads((function_paths(s)["dir"] / ".function.done.json").read_text())
        if ts["provenance"]["settings"]["reference"] != mpa or fs["provenance"]["settings"]["references"] != refs:
            raise ValueError("profile reference identity changed")
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise SystemExit(f"profile reference provenance is missing or stale: {e}") from e


def check_mate_names(reads: list[Path]) -> None:
    """HUMAnN keys reads by name; mates sharing a name would count each pair as one read."""
    if len(reads) != 2:
        return
    import gzip
    with gzip.open(reads[0], "rt") as a, gzip.open(reads[1], "rt") as b:
        heads = a.readline().split(), b.readline().split()
    if not heads[0] or not heads[1]:
        raise SystemExit("no reads left after host filtering: nothing to profile")
    first = heads[0][0], heads[1][0]
    if first[0] == first[1]:
        raise SystemExit(f"mates share read names ({first[0]}); rerun dehost to add /1 and /2")


def taxa_paths(s: samples.Sample) -> dict[str, Path]:
    d = config.TAXA_DIR / s.sample_id
    return {"dir": d, "profile": d / "metaphlan.tsv", "bowtie2out": d / "metaphlan.bt2.bz2"}


@sample_locked
@reference_locked(shared=True)
def taxa(sample_id: str) -> Path:
    s = samples.get(sample_id)
    samples.verify_reads(s)
    p = taxa_paths(s)
    require_completed(dehost_paths(s)["dir"] / ".dehost.done.json")
    reference_identity = verify_record(config.METAPHLAN_DB_DIR)
    require_completed(config.METAPHLAN_DB_DIR / ".metaphlan.done.json")
    reads = clean_reads(s)
    db_files = sorted(config.METAPHLAN_DB_DIR.glob(config.METAPHLAN_INDEX + "*"))
    inputs = fingerprint(reads + db_files, {"image": config.IMAGES["metaphlan"], "index": config.METAPHLAN_INDEX,
                                           "reference": reference_identity, "format": "rel_ab"})
    outputs = [p["profile"], p["bowtie2out"]]
    stamp = p["dir"] / ".taxa.done.json"
    if completed(stamp, inputs, outputs):
        log.info("%s: taxa done, skipping", sample_id)
        return p["profile"]
    p["dir"].mkdir(parents=True, exist_ok=True)
    stamp.unlink(missing_ok=True)
    for output in outputs:
        output.unlink(missing_ok=True)
    docker("metaphlan", [
        "metaphlan", ",".join(map(str, reads)), "--input_type", "fastq",
        "--bowtie2db", str(config.METAPHLAN_DB_DIR), "--index", config.METAPHLAN_INDEX,
        "--nproc", str(config.THREADS), "--bowtie2out", str(p["bowtie2out"]),
        # Default rel_ab: HUMAnN 3.9 reads the second-to-last column as abundance, which in
        # rel_ab_w_read_stats is coverage.
        "--sample_id", sample_id, "-t", "rel_ab", "-o", str(p["profile"]),
    ], mounts=[reads[0].parent, p["dir"], config.METAPHLAN_DB_DIR])
    mark_completed(stamp, inputs, outputs)
    return p["profile"]


def function_paths(s: samples.Sample) -> dict[str, Path]:
    d = config.FUNCTION_DIR / s.sample_id
    return {"dir": d, "merged": d / "merged.fq.gz",
            "genefamilies": d / f"{s.sample_id}_genefamilies.tsv",
            "pathabundance": d / f"{s.sample_id}_pathabundance.tsv",
            "ko": d / f"{s.sample_id}_ko_cpm.tsv", "log": d / f"{s.sample_id}_humann.log"}


@sample_locked
@reference_locked(shared=True)
def function(sample_id: str) -> dict[str, Path]:
    s = samples.get(sample_id)
    samples.verify_reads(s)
    p, t = function_paths(s), taxa_paths(s)
    require_completed(dehost_paths(s)["dir"] / ".dehost.done.json")
    require_completed(t["dir"] / ".taxa.done.json")
    reads = clean_reads(s)
    db = config.HUMANN_DB_DIR
    reference_ids = {name: verify_record(db / name)
                     for name in ("chocophlan", "uniref", "utility_mapping")}
    references = [db / "chocophlan", db / "uniref", db / "utility_mapping",
                  db / "utility_mapping" / "map_ko_uniref90.txt.gz"]
    inputs = fingerprint(reads + [t["profile"]] + references, {"image": config.IMAGES["humann"],
                         "db": str(db), "references": reference_ids,
                         "mapping": str(db / "utility_mapping" / "map_ko_uniref90.txt.gz")})
    outputs = [p["genefamilies"], p["pathabundance"], p["ko"], p["log"]]
    stamp = p["dir"] / ".function.done.json"
    if completed(stamp, inputs, outputs):
        log.info("%s: function done, skipping", sample_id)
        return p
    if not t["profile"].exists():
        raise SystemExit(f"{sample_id}: run `taxa` first")
    p["dir"].mkdir(parents=True, exist_ok=True)
    stamp.unlink(missing_ok=True)
    for output in outputs:
        output.unlink(missing_ok=True)
    check_mate_names(reads)
    mounts = [p["dir"], t["dir"], db]
    try:
        # Always rebuild; a previous interruption may have left an incomplete gzip member.
        with p["merged"].open("wb") as out:
            for r in reads:
                with r.open("rb") as fh:
                    shutil.copyfileobj(fh, out)
        docker("humann", [
            "humann", "--input", str(p["merged"]), "--output", str(p["dir"]),
            "--output-basename", sample_id, "--threads", str(config.THREADS),
            "--taxonomic-profile", str(t["profile"]),
            "--nucleotide-database", str(db / "chocophlan"),
            "--protein-database", str(db / "uniref"), "--remove-temp-output",
            "--o-log", str(p["log"]),
        ], mounts=mounts)
    finally:
        p["merged"].unlink(missing_ok=True)
    # UniRef90 → KEGG orthologs, then to copies-per-million: the unit marker calls use.
    # The mapping file is passed with -c rather than `-g uniref90_ko`: the named group
    # resolves through humann_config inside the image, which can't point at our refs dir.
    raw_ko = p["dir"] / f"{sample_id}_ko.tsv"
    docker("humann", ["humann_regroup_table", "-i", str(p["genefamilies"]),
                      "-c", str(db / "utility_mapping" / "map_ko_uniref90.txt.gz"),
                      "-o", str(raw_ko)], mounts=mounts)
    docker("humann", ["humann_renorm_table", "-i", str(raw_ko), "-u", "cpm",
                      "-o", str(p["ko"])], mounts=mounts)
    mark_completed(stamp, inputs, outputs)
    return p
