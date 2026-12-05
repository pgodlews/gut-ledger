"""One Markdown page per sample: QC, host genotypes, marker genes, key taxa.

The host section can be rendered on its own (`report --person`) before any FASTQ exists,
which is also how the host-genotype plumbing gets tested against real data today.
"""

from __future__ import annotations

import json
import subprocess
from datetime import date
from pathlib import Path

from gut import config, host, samples
from gut.identity import identity_paths
from gut.preprocess import dehost_paths, qc_paths
from gut.util import log, read_tsv, require_completed, data_lock, write_private
from gut.profile import function_paths, taxa_paths, validate_profile_references

SKIPPED = "_Skipped:"


def _host_section(person: str, required: bool = False) -> list[str]:
    """The genotype table. `required` is for the host-only page, where it is the whole point."""
    try:
        gts = host.genotypes(person)
    # The compute host may have neither bcftools nor the VCFs: the gut half of the page must still render.
    except (SystemExit, FileNotFoundError, subprocess.CalledProcessError) as e:
        reason = "bcftools query failed (is the VCF indexed?)" if isinstance(e, subprocess.CalledProcessError) else e
        if required:
            raise SystemExit(f"host genotypes unavailable for {person}: {reason}") from e
        return ["## Host genotypes", "", f"{SKIPPED} {reason}. Re-run `report` on the genome host._", ""]
    return host_table(gts)


def host_table(gts: list[host.Genotype]) -> list[str]:
    lines = ["## Host genotypes (from Genome Ledger)", "",
             "| Link | Gene | rsID | Genotype | Source | AD | Why it matters for the gut |",
             "|---|---|---|---|---|---|---|"]
    for g in gts:
        lines.append(f"| {g.link} | {g.gene} | {g.rsid} | {g.gt} | {g.source} | {g.depth} | {g.note} |")
    lines += ["", "_A missing variant-only VCF record is unknown, not a reference genotype._", ""]
    return lines


def _qc_section(s: samples.Sample, partial: bool = False) -> list[str]:
    lines = ["## Sequencing and QC", ""]
    q, d = qc_paths(s)["json"], dehost_paths(s)["summary"]
    if not partial or q.exists():
        require_completed(q.parent / ".qc.done.json")
    if not partial or d.exists():
        require_completed(d.parent / ".dehost.done.json")
    if q.exists():
        summ = json.loads(q.read_text())["summary"]
        before, after = summ["before_filtering"], summ["after_filtering"]
        lines += [f"- Reads: {before['total_reads']:,} raw → {after['total_reads']:,} after fastp",
                  f"- Q30 after filtering: {after['q30_rate']:.1%}"]
    else:
        lines.append("- QC not run yet")
    if d.exists():
        summary = json.loads(d.read_text())
        removed = summary.get("removed_fraction")
        rate = summary.get("alignment_rate", summary.get("human_fraction"))
        lines.append(f"- Reads discarded by host filter: {removed:.2%}" if removed is not None
                     else "- Reads discarded by host filter: unknown (legacy output)")
        if rate is not None:
            lines.append(f"- Bowtie2 overall host alignment rate: {rate:.2%}")
        lines.append("- Reference filtering does not guarantee removal of all human reads")
    lines += _identity_lines(s)
    return lines + [""]


def _identity_lines(s: samples.Sample) -> list[str]:
    """Whose DNA the human reads are, if `identity` has been run for this sample."""
    p = identity_paths(s)
    if not p["json"].exists():
        return ["- Host identity: not checked (`run.py identity`)"]
    # The site table is deleted after use and QC can be rerun, so a saved result going stale
    # must not stop the gut report. It just can't be shown as current.
    try:
        require_completed(p["stamp"])
    except SystemExit as e:
        log.warning("%s: identity result not shown: %s", s.sample_id, e)
        return ["- Host identity: saved result not shown, its inputs changed or were removed "
                "(rerun `run.py identity`)"]
    r = json.loads(p["json"].read_text())
    if r["verdict"] != "match":
        return [f"- Host identity: **{r['verdict']}**: {r['detail']}"]
    donor, *others = r["people"]
    rate = lambda v, spec: format(v, spec) if v is not None else "n/a"
    line = (f"- Host identity: human reads match {donor['person']}. "
            f"{rate(donor['mismatch_rate'], '.2%')} of {donor['hom_observations']:,} read alleles at "
            f"{donor['person']}'s homozygous sites disagree")
    if r.get("error_baseline") is not None:
        line += f" (error baseline {r['error_baseline']:.2%})"
    if others:
        line += "; " + ", ".join(f"{o['person']} {rate(o['mismatch_rate'], '.1%')}" for o in others)
    line += f"; {r['sites']:,} sites"
    if "foreign_dna_upper_bound" in r:
        line += f". At most ~{r['foreign_dna_upper_bound']:.1%} of the human DNA could be someone else's"
    return [line]


def _markers_section(s: samples.Sample, partial: bool = False) -> list[str]:
    path = config.MARKERS_DIR / s.sample_id / "markers.tsv"
    if not path.exists():
        if not partial:
            raise SystemExit("markers are missing; rerun markers or use report --partial")
        return ["## Marker genes and key taxa", "", "_Not computed yet — run `markers`._", ""]
    require_completed(path.parent / ".markers.done.json")
    lines = ["## Marker genes and key taxa", "",
             "Gene values are summed community gene abundances over the UniRef90 clusters listed in "
             "`panels/marker_uniref90.tsv` (KO members plus curated UniProt name matches), not pathway "
             "activity or completeness. Taxa are genus shares of the marker's reads from HUMAnN's strata, "
             "which are 2019 pangenome labels rather than species calls; \"unclassified\" reads came "
             "from the translated search. A KO component shows HUMAnN's KO table value in brackets where it "
             "differs, because that table also holds clusters the panel excludes. "
             "No reference ranges are applied.", "",
             "| Marker | Genes | Value | Unit | Components (CPM) | Main taxa | Status |",
             "|---|---|---|---|---|---|---|"]
    for r in read_tsv(path):
        lines.append(f"| {r['marker']} | {r['genes']} | {r['value']} | {r['unit']} | {r.get('components', '')} | "
                     f"{r.get('taxa', '')} | {r['status']} |")
    return lines + [""]


def render(sample_id: str | None = None, person: str | None = None,
           host_section: Path | None = None, partial: bool = False) -> Path:
    if sample_id:
        samples.parse_id(sample_id)
        lock_name = "sample-" + sample_id
    elif person:
        samples.make_id(person, "2000-01-01")
        lock_name = "person-" + person
    else:
        raise SystemExit("render needs a sample id or --person")
    with data_lock(lock_name):
        with data_lock("references", shared=True):
            return _render(sample_id, person, host_section, partial)


def _render(sample_id: str | None, person: str | None, host_section: Path | None,
            partial: bool) -> Path:
    if sample_id:
        s = samples.get(sample_id)
        samples.verify_reads(s)
        marker_path = config.MARKERS_DIR / sample_id / "markers.tsv"
        if not partial or marker_path.exists():
            require_completed(taxa_paths(s)["dir"] / ".taxa.done.json")
            require_completed(function_paths(s)["dir"] / ".function.done.json")
            validate_profile_references(s)
        person = s.person
        title, name = f"Gut metagenome — {sample_id}", sample_id
        if host_section:
            content = host_section.read_text()
            expected = f"# Gut-relevant host genotypes — {person}\n"
            if not content.startswith(expected) or "## Host genotypes" not in content:
                raise SystemExit("host report does not match sample person or has no host section")
            if SKIPPED in content:
                raise SystemExit("host report has no genotypes (it was skipped); regenerate it on the genome host")
            host_lines = content[content.index("## Host genotypes"):].splitlines() + [""]
        else:
            host_lines = _host_section(person)
        body = (["_Partial report: some sample stages may be missing._", ""] if partial else [])
        body += _qc_section(s, partial) + host_lines + _markers_section(s, partial)
    elif person:
        samples.make_id(person, "2000-01-01")
        if host_section:
            raise SystemExit("--host-section requires a sample")
        title, name = f"Gut-relevant host genotypes — {person}", f"{person}_host"
        body = _host_section(person, required=True)
    else:
        raise SystemExit("render needs a sample id or --person")
    out = config.REPORTS_DIR / person / f"{name}.md"
    head = [f"# {title}", "", f"_Generated {date.today().isoformat()}. Research use, not a diagnosis._", ""]
    write_private(out, "\n".join(head + body))
    log.info("wrote %s", out)
    return out
