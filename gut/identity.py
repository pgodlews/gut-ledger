"""Whose DNA are the human reads in a stool sample?

The host filter removes about 1 % of stool reads as human. Those reads should be the stool
donor's own. This stage compares them with Genome Ledger genotypes: the donor's genotypes
should be contradicted only at the sequencing-error rate, a parent or child at roughly half
the rate of an unrelated person. That catches a swapped or mixed-up sample, including a swap
with a relative, and bounds how much human DNA could come from someone else.

Two halves, because the genotypes and the reads live on different hosts:

- `sites(person)` on the genome host (needs bcftools): streams the per-person variant-only
  VCFs of the donor and comparison genomes into one table of biallelic autosomal SNP sites
  with each person's allele dosage. The table holds family genotypes; it is written mode 0600.
- `check(sample_id, sites_path)` on the compute host: realigns the trimmed reads to GRCh38
  into a private temporary directory, piles up the human reads at those sites, scores each
  person, writes `host_identity.json` (summary numbers only) and deletes the reads.
"""

from __future__ import annotations

import gzip
import heapq
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Iterator

from gut import config, samples
from gut.preprocess import qc_paths, dehost_paths
from gut.setup import index_files
from gut.util import (docker, log, fingerprint, completed, mark_completed, read_tsv,
                      require_completed, sample_locked, reference_locked)

FORMAT = "gut-identity-sites/1"
AUTOSOMES = [str(i) for i in range(1, 23)]
GT_DOSE = {"0/1": 1, "1/0": 1, "1/1": 2}
ERROR = 0.005          # per-base error assumed in the likelihoods
MIN_OBSERVATIONS = 1000  # fewer allele observations than this → inconclusive
MIN_LOG10_MARGIN = 10    # donor must beat the next person by this much


# --- genome host: site table -------------------------------------------------------------

def comparison_people(person: str) -> list[str]:
    """The donor first, then everyone in Genome Ledger's family table who has a VCF."""
    family = read_tsv(config.GENOMES_ROOT / "family" / "family.tsv")
    others = [r["id"] for r in family if r.get("id") and r["id"] != person]
    return [person] + [p for p in others if _vcf(p).exists()]


def _vcf(person: str) -> Path:
    return Path(str(config.HOST_VCF).format(person=person))


def _records(vcf: Path, person: str) -> Iterator[tuple]:
    proc = subprocess.Popen(["bcftools", "query", "-r", ",".join(AUTOSOMES),
                             "-f", "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\n", str(vcf)],
                            stdout=subprocess.PIPE, text=True)
    assert proc.stdout
    for line in proc.stdout:
        chrom, pos, ref, alt, filt, gt = line.rstrip("\n").split("\t")
        yield (AUTOSOMES.index(chrom), int(pos), ref, alt, filt, gt.replace("|", "/"), person)
    if proc.wait():
        raise SystemExit(f"bcftools failed on {vcf}")


def merge_sites(streams: Iterable[Iterator[tuple]], people: list[str]) -> Iterator[tuple]:
    """(chrom index, pos, ref, alt, dosages) for sites every person can be scored at.

    The VCFs list variant sites only, so a person without a record is homozygous reference
    (these are 30x genomes). A site is dropped if any record there failed a filter, is not
    a biallelic SNP, disagrees on the ALT allele, or repeats a person: absence would then
    be read as a confident 0/0 for someone whose call was merely filtered."""
    current, recs = None, []
    for rec in heapq.merge(*streams):
        if rec[:2] != current:
            if recs:
                yield from _judge(current, recs, people)
            current, recs = rec[:2], []
        recs.append(rec)
    if recs:
        yield from _judge(current, recs, people)


def _judge(key, recs, people):
    ref, alt = recs[0][2], recs[0][3]
    dose = {}
    for _, _, r, a, filt, gt, person in recs:
        if (filt != "PASS" or len(r) != 1 or len(a) != 1 or (r, a) != (ref, alt)
                or gt not in GT_DOSE or person in dose):
            return
        dose[person] = GT_DOSE[gt]
    yield key[0], key[1], ref, alt, "".join(str(dose.get(p, 0)) for p in people)


def sites(person: str, out: Path | None = None, compare: list[str] | None = None) -> Path:
    samples.make_id(person, "2000-01-01")
    people = [person] + [p for p in (compare or comparison_people(person)[1:]) if p != person]
    missing = [p for p in people if not _vcf(p).exists()]
    if missing:
        raise SystemExit(f"no host VCF for {', '.join(missing)}")
    out = out or config.REPORTS_DIR / person / f"{person}_identity_sites.tsv.gz"
    out.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=out.parent, prefix=".identity-sites-")
    n = 0
    try:
        os.fchmod(fd, 0o600)
        with os.fdopen(fd, "wb") as raw, gzip.open(raw, "wt") as fh:
            fh.write(f"# {FORMAT}\n# person\t{person}\n# people\t{','.join(people)}\n")
            for ci, pos, ref, alt, doses in merge_sites((_records(_vcf(p), p) for p in people), people):
                fh.write(f"{AUTOSOMES[ci]}\t{pos}\t{ref}\t{alt}\t{doses}\n")
                n += 1
        os.replace(tmp, out)
    finally:
        Path(tmp).unlink(missing_ok=True)
    log.info("%s: %d identity sites for %s → %s", person, n, ",".join(people), out)
    return out


def read_header(path: Path) -> dict[str, str]:
    meta = {}
    with gzip.open(path, "rt") as fh:
        first = fh.readline().strip()
        if first != f"# {FORMAT}":
            raise SystemExit(f"{path} is not an identity site table ({FORMAT})")
        for line in fh:
            if not line.startswith("# "):
                break
            k, _, v = line[2:].rstrip("\n").partition("\t")
            meta[k] = v
    return meta


# --- compute host: score the human reads -------------------------------------------------

def pileup_bases(bases: str) -> list[str]:
    """Read bases from a samtools mpileup column run without a reference."""
    out, i = [], 0
    while i < len(bases):
        c = bases[i]
        if c == "^":
            i += 2
        elif c in "+-":
            m = re.match(r"[+-](\d+)", bases[i:])
            i += len(m.group(0)) + int(m.group(1))
        else:
            if c.upper() in "ACGT":
                out.append(c.upper())
            i += 1
    return out


def score(pileup: Iterable[str], site_rows: Iterable[str], people: list[str]) -> dict:
    """Per-person mismatch rates at that person's homozygous sites and log-likelihoods."""
    pile = {}
    for line in pileup:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 5:
            pile[(f[0], f[1])] = pileup_bases(f[4])
    hom_obs, hom_mis, ll = defaultdict(int), defaultdict(int), defaultdict(float)
    n_sites = n_obs = base_obs = base_mis = 0
    for line in site_rows:
        if line.startswith("#"):
            continue
        chrom, pos, ref, alt, doses = line.rstrip("\n").split("\t")
        bases = pile.get((chrom, pos))
        if not bases:
            continue
        r, a = bases.count(ref), bases.count(alt)
        if r + a == 0:
            continue
        n_sites += 1
        n_obs += r + a
        for p, d in zip(people, map(int, doses)):
            pa = (ERROR, 0.5, 1 - ERROR)[d]
            ll[p] += r * math.log(1 - pa) + a * math.log(pa)
            if d != 1:
                hom_obs[p] += r + a
                hom_mis[p] += a if d == 0 else r
        if len(set(doses)) == 1 and doses[0] != "1":
            base_obs += r + a
            base_mis += a if doses[0] == "0" else r
    best = max(ll.values(), default=0.0)
    per = [{"person": p, "hom_observations": hom_obs[p], "mismatches": hom_mis[p],
            "mismatch_rate": hom_mis[p] / hom_obs[p] if hom_obs[p] else None,
            "log10_lr_vs_best": (ll[p] - best) / math.log(10)} for p in people]
    per.sort(key=lambda x: -x["log10_lr_vs_best"])
    return {"sites": n_sites, "observations": n_obs,
            "error_baseline": base_mis / base_obs if base_obs else None, "people": per}


def verdict(result: dict, donor: str) -> dict:
    """Plain-language call plus a rough bound on DNA from an unrelated person."""
    per = result["people"]
    if result["observations"] < MIN_OBSERVATIONS or not per:
        return {"verdict": "inconclusive", "detail": "too few human reads at known sites"}
    best = per[0]
    if best["person"] != donor:
        return {"verdict": "mismatch", "detail": f"human reads match {best['person']} better than {donor}"}
    if len(per) == 1:
        return {"verdict": "consistent", "detail": "no comparison genomes; rate only"}
    runner = per[1]
    if -runner["log10_lr_vs_best"] < MIN_LOG10_MARGIN:
        return {"verdict": "inconclusive", "detail": f"{donor} and {runner['person']} fit about equally"}
    out = {"verdict": "match", "detail": f"human reads match {donor}; closest other genome {runner['person']}"}
    rates = [p["mismatch_rate"] for p in per if p["mismatch_rate"] is not None]
    base = result["error_baseline"]
    if base is not None and len(rates) > 1 and max(rates) > base:
        # The most distant genome stands in for an unrelated person; foreign DNA at fraction c
        # raises the donor's mismatch rate by about c × (that genome's rate − baseline).
        out["foreign_dna_upper_bound"] = max(0.0, (best["mismatch_rate"] - base) / (max(rates) - base))
    return out


def identity_paths(s: samples.Sample) -> dict[str, Path]:
    d = config.DEHOST_DIR / s.sample_id
    return {"dir": d, "json": d / "host_identity.json", "stamp": d / ".identity.done.json"}


@sample_locked
@reference_locked(shared=True)
def check(sample_id: str, sites_path: Path) -> Path:
    s = samples.get(sample_id)
    samples.verify_reads(s)
    q, p = qc_paths(s), identity_paths(s)
    require_completed(q["dir"] / ".qc.done.json")
    require_completed(dehost_paths(s)["dir"] / ".dehost.done.json")
    meta = read_header(sites_path)
    if meta.get("person") != s.person:
        raise SystemExit(f"site table is for {meta.get('person')}, sample belongs to {s.person}")
    people = meta["people"].split(",")
    indices = index_files(config.HOST_BT2_INDEX)
    require_completed(config.HOST_BT2_INDEX.parent / ".host-index.done.json")
    reads = [q["r1"], q["r2"]] if s.paired else [q["r1"]]
    inputs = fingerprint(reads + [sites_path] + indices,
                         {"bowtie2": config.IMAGES["bowtie2"], "samtools": config.IMAGES["samtools"],
                          "mapq": 30, "baseq": 20, "identity_format": 1})
    if completed(p["stamp"], inputs, [p["json"]]):
        log.info("%s: identity done, skipping", sample_id)
        return p["json"]
    p["stamp"].unlink(missing_ok=True)
    p["json"].unlink(missing_ok=True)
    private = Path(tempfile.mkdtemp(prefix=".identity-private-", dir=p["dir"]))
    try:
        sam, bam, positions = private / "human.sam", private / "human.bam", private / "sites.pos"
        args = ["bowtie2", "-p", str(config.THREADS), "--very-sensitive", "--no-unal",
                "-x", str(config.HOST_BT2_INDEX), "-S", str(sam)]
        args += ["-1", str(q["r1"]), "-2", str(q["r2"])] if s.paired else ["-U", str(q["r1"])]
        docker("bowtie2", args, mounts=[q["dir"], p["dir"], config.HOST_BT2_INDEX.parent], capture=True)
        docker("samtools", ["samtools", "sort", "-@", "4", "-o", str(bam), str(sam)], mounts=[p["dir"]])
        sam.unlink()
        docker("samtools", ["samtools", "index", str(bam)], mounts=[p["dir"]])
        with gzip.open(sites_path, "rt") as src, positions.open("w") as dst:
            for line in src:
                if not line.startswith("#"):
                    dst.write("\t".join(line.split("\t", 2)[:2]) + "\n")
        pile = docker("samtools", ["samtools", "mpileup", "-B", "-q", "30", "-Q", "20",
                                   "-l", str(positions), str(bam)], mounts=[p["dir"]], capture=True)
        with gzip.open(sites_path, "rt") as rows:
            result = score(pile.stdout.splitlines(), rows, people)
    finally:
        shutil.rmtree(private)
    result.update(verdict(result, s.person), donor=s.person)
    p["json"].write_text(json.dumps(result, indent=2))
    p["json"].chmod(0o600)
    mark_completed(p["stamp"], inputs, [p["json"]])
    log.info("%s: %s (%s)", sample_id, result["verdict"], result["detail"])
    return p["json"]
