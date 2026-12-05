"""Host genotypes for the gut-relevant sites, read from the person's Genome Ledger VCF.

Read-only on GENOMES_ROOT. Needs `bcftools` on PATH, so this step runs on the genome host (where the
VCFs are), not necessarily on the compute host.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

from gut import config
from gut.util import read_tsv


@dataclass(frozen=True)
class Genotype:
    link: str
    gene: str
    rsid: str
    gt: str          # e.g. "G/A", "A/A"
    alt_count: int | None
    source: str
    depth: str       # "ref,alt" read counts when called
    note: str


def _query(vcf: Path, chrom: str, pos: str) -> list[str]:
    res = subprocess.run(
        ["bcftools", "query", "-r", f"{chrom}:{pos}", "-f", "%REF\t%ALT\t[%GT\t%AD]\t%FILTER\n", str(vcf)],
        check=True, capture_output=True, text=True)
    return [ln for ln in res.stdout.splitlines() if ln]


def genotype_row(link: dict[str, str], records: list[str]) -> Genotype:
    """Turn bcftools output at one site into a Genotype.

    Prefer a record containing the panel ALT, but retain other called alleles when possible.
    A record that failed a VCF filter is shown as filtered, never as a called genotype."""
    ref, alt = link["ref"], link["alt"]
    ordered = sorted(records, key=lambda rec: alt not in rec.split("\t")[1].split(","))
    for rec in ordered:
        fields = rec.split("\t")
        if len(fields) not in (4, 5):
            raise SystemExit("host VCF must hold a single sample")
        r, a, gt, ad = fields[:4]
        filt = fields[4] if len(fields) == 5 else "PASS"
        alts = a.split(",")
        if r != ref:
            continue
        idx = str(alts.index(alt) + 1) if alt in alts else None
        alleles = gt.replace("|", "/").split("/")
        bases = [ref] + alts
        decoded = [bases[int(x)] if x.isdigit() and int(x) < len(bases) else "?" for x in alleles]
        n = None if "?" in decoded else sum(1 for x in alleles if x == idx)
        gt_str = "/".join(decoded)
        source = "called" if n is not None else "no call"
        if n is not None and filt not in ("PASS", "."):
            n, source = None, f"filtered ({filt})"
        return Genotype(link["link"], link["gene"], link["rsid"], gt_str, n, source, ad,
                        link["note"])
    return Genotype(link["link"], link["gene"], link["rsid"], "?", None,
                    "unknown (no matching record)", "", link["note"])


def genotypes(person: str) -> list[Genotype]:
    vcf = Path(str(config.HOST_VCF).format(person=person))
    if not vcf.exists():
        raise SystemExit(f"no host VCF for {person}: {vcf}")
    return [genotype_row(l, _query(vcf, l["chrom"], l["pos"]))
            for l in read_tsv(config.HOST_LINKS_TSV)]
