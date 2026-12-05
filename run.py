#!/usr/bin/env python3
"""Gut Ledger: single CLI entry point.

    python3 run.py demo                          # synthetic person end to end, no data or Docker needed
    python3 run.py setup                         # compute host: images, databases, host index
    python3 run.py ingest R1.fq.gz R2.fq.gz --person alex --collected 2025-03-14
    python3 run.py all alex_gut_2025-03-14       # qc → dehost → taxa → function → markers → report
    python3 run.py report --person alex          # host genotypes only (genome host; needs bcftools)
    python3 run.py marker-panel                  # compute host: rebuild panels/marker_uniref90.tsv
    python3 run.py dashboard --person alex        # samples over time as one HTML page
    python3 run.py event --person alex --date 2025-02-01 --kind diet --label "Started diet"
    python3 run.py identity-sites --person alex     # genome host: family genotype table (needs bcftools)
    python3 run.py identity alex_gut_2025-03-14 --sites FILE  # compute host: whose DNA the human reads are

Stages are stdlib-only; run with plain python3 on the compute host (no uv needed).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from gut import demo, identity, ingest as ingest_mod, markers, timeline, preprocess, profile, report, setup as setup_mod
from gut.util import setup_logging, data_lock, private_root

STAGES = {
    "qc": preprocess.qc,
    "dehost": preprocess.dehost,
    "taxa": profile.taxa,
    "function": profile.function,
    "markers": markers.call,
}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-v", "--verbose", action="store_true")
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("demo", help="a synthetic person end to end: reports and timeline, no data needed")
    s.add_argument("--out", type=Path, default=Path("demo_output"), help="demo data root (default demo_output/)")

    s = sub.add_parser("setup", help="directories, docker images, reference DBs, host index")
    s.add_argument("--no-images", action="store_true")
    s.add_argument("--no-dbs", action="store_true")
    s.add_argument("--no-host-index", action="store_true")

    s = sub.add_parser("ingest", help="register a FASTQ delivery from any shotgun sequencing lab")
    s.add_argument("r1", type=Path)
    s.add_argument("r2", type=Path, nargs="?")
    s.add_argument("--person", required=True, help="Genome Ledger person id, e.g. alex")
    s.add_argument("--collected", required=True, help="stool collection date YYYY-MM-DD")
    s.add_argument("--lab", "--vendor", dest="vendor", default="", help="sequencing lab (free text, optional)")
    s.add_argument("--lab-id", "--vendor-id", dest="vendor_id", default="", help="the lab's own sample id")
    s.add_argument("--note", default="")

    for name in STAGES:
        sub.add_parser(name).add_argument("sample")
    sub.add_parser("all", help="every stage in order, then the report").add_argument("sample")

    s = sub.add_parser("marker-panel", help="rebuild panels/marker_uniref90.tsv from the HUMAnN mapping files")
    s.add_argument("--out", type=Path, help="write here instead of panels/marker_uniref90.tsv")

    s = sub.add_parser("identity-sites", help="genome host: genotype table for the host identity check")
    s.add_argument("--person", required=True)
    s.add_argument("--compare", help="comma-separated comparison genomes (default: family.tsv)")
    s.add_argument("--out", type=Path)

    s = sub.add_parser("identity", help="match the sample's human reads to host genotypes")
    s.add_argument("sample")
    s.add_argument("--sites", type=Path, required=True, help="table from identity-sites")

    s = sub.add_parser("dashboard", help="one person's samples over time as an HTML page")
    s.add_argument("--person", required=True)
    s.add_argument("--out", type=Path)

    s = sub.add_parser("event", help="record something that happened between samples")
    s.add_argument("--person", required=True)
    s.add_argument("--date", required=True, help="YYYY-MM-DD")
    s.add_argument("--label", required=True)
    s.add_argument("--kind", default="other", choices=timeline.EVENT_KINDS)

    s = sub.add_parser("report")
    s.add_argument("sample", nargs="?")
    s.add_argument("--person", help="host-genotype page only, no gut sample needed")
    s.add_argument("--host-section", type=Path, help="host-only report transferred from the genome host")
    s.add_argument("--partial", action="store_true", help="allow missing stages and label the report partial")

    a = ap.parse_args(argv)
    setup_logging(a.verbose)
    if a.cmd == "demo":          # its own data root; never touches GUT_ROOT
        demo.run(a.out)
        return 0
    private_root()

    if a.cmd == "setup":
        setup_mod.setup(images=not a.no_images, dbs=not a.no_dbs, index=not a.no_host_index)
    elif a.cmd == "ingest":
        ingest_mod.ingest(a.r1, a.r2, a.person, a.collected, a.vendor, a.vendor_id, a.note)
    elif a.cmd in STAGES:
        STAGES[a.cmd](a.sample)
    elif a.cmd == "all":
        from gut.samples import parse_id
        parse_id(a.sample)
        with data_lock("sample-" + a.sample):
            for fn in STAGES.values():
                fn(a.sample)
            report.render(sample_id=a.sample)
    elif a.cmd == "marker-panel":
        markers.build_panel(a.out)
    elif a.cmd == "identity-sites":
        identity.sites(a.person, a.out, a.compare.split(",") if a.compare else None)
    elif a.cmd == "identity":
        identity.check(a.sample, a.sites)
    elif a.cmd == "dashboard":
        timeline.build(a.person, a.out)
    elif a.cmd == "event":
        timeline.add_event(a.person, a.date, a.label, a.kind)
    elif a.cmd == "report":
        report.render(sample_id=a.sample, person=a.person, host_section=a.host_section, partial=a.partial)
    return 0


if __name__ == "__main__":
    sys.exit(main())
