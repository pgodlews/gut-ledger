"""Zero-data demonstration: one synthetic person through the real report and timeline code.

No reads, reference databases, Docker or genomes are needed. `run(out)` points every data
path at `out` (default `demo_output/`) and writes what a real run would leave behind for the
made-up samples of `timeline.demo_timeline()`: a manifest with tiny synthetic FASTQ files,
fastp and host-filter summaries, MetaPhlAn profiles, marker tables, host identity results and
events. Each output gets a real completion record, so the per-sample reports and the timeline
read them through the same checks as real data. Host genotypes are invented too and are
rendered with the report's own table. Every page says it is a demo.

The upstream tools (fastp, bowtie2, MetaPhlAn, HUMAnN) are not run: what the demo exercises is
everything after them.
"""

from __future__ import annotations

import gzip
import json
import os
import random
import tempfile
from datetime import date
from pathlib import Path

from gut import config, host, identity, markers, report, samples, timeline
from gut.util import fingerprint, log, mark_completed, read_tsv, write_private, write_tsv, sha256

PERSON = "Demo"
LAB = "Example Lab"
MARKER_FILE = ".gut-demo"
NOTICE = ("_**Demo only: synthetic person.** These samples do not exist; every number was "
          "generated to exercise the pages. Nothing here is a finding about a real person._")

# Where each genus sits in MetaPhlAn's taxonomy, so the demo profiles look like real ones.
_LINEAGE = {
    "Bacteroides": "k__Bacteria|p__Bacteroidota", "Alistipes": "k__Bacteria|p__Bacteroidota",
    "Parabacteroides": "k__Bacteria|p__Bacteroidota",
    "Bifidobacterium": "k__Bacteria|p__Actinomycetota", "Collinsella": "k__Bacteria|p__Actinomycetota",
    "Akkermansia": "k__Bacteria|p__Verrucomicrobiota",
    "Escherichia": "k__Bacteria|p__Pseudomonadota", "Enterobacter": "k__Bacteria|p__Pseudomonadota",
    "Methanobrevibacter": "k__Archaea|p__Methanobacteriota",
}
# Genera the demo credits with each marker's reads (the report's "Main taxa" column).
_CARRIERS = {
    "butyrate_kinase": ("Coprococcus", "Roseburia", "Eubacterium"),
    "butyrate_cotransferase": ("Faecalibacterium", "Roseburia", "Anaerostipes", "Eubacterium"),
    "bile_salt_hydrolase": ("Bacteroides", "Bifidobacterium", "Blautia"),
    "gaba": ("Bacteroides", "Parabacteroides", "Bifidobacterium"),
    "beta_glucuronidase": ("Bacteroides", "Escherichia", "Faecalibacterium"),
    "indole": ("Escherichia", "Bacteroides", "Alistipes"),
    "methanogenesis": ("Methanobrevibacter",), "urease": ("Collinsella", "Enterobacter", "Bifidobacterium"),
    "lps_lipidA": ("Bacteroides", "Escherichia", "Enterobacter", "Parabacteroides"),
    "tma_choline": ("Escherichia", "Enterobacter"), "tma_carnitine": ("Escherichia",),
    "oxalate_degradation": ("Bifidobacterium",), "histamine": ("Enterobacter",),
}


def _write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    with os.fdopen(fd, "wb") as fh:
        fh.write(data)
    Path(name).replace(path)


def _fastq(rng: random.Random, sample_id: str, mate: int) -> bytes:
    reads = []
    for i in range(4):
        seq = "".join(rng.choice("ACGT") for _ in range(150))
        reads.append(f"@{sample_id}.demo.{i}/{mate} synthetic\n{seq}\n+\n{'I' * 150}\n")
    return gzip.compress("".join(reads).encode(), mtime=0)


def _profile(sample_id: str, species: dict[str, float], genera: dict[str, float]) -> str:
    lines = ["#mpa_vJun23_CHOCOPhlAnSGB_202403", "#demo: synthetic profile, MetaPhlAn was not run",
             f"#SampleID\t{sample_id}", "#clade_name\tNCBI_tax_id\trelative_abundance\tadditional_species"]
    for g, v in sorted(genera.items(), key=lambda kv: -kv[1]):
        lines.append(f"{_LINEAGE.get(g, 'k__Bacteria|p__Bacillota')}|g__{g}\t\t{v:.5f}\t")
    for s, v in sorted(species.items(), key=lambda kv: -kv[1]):
        g = s.split("_")[0]
        lines.append(f"{_LINEAGE.get(g, 'k__Bacteria|p__Bacillota')}|g__{g}|s__{s}\t\t{v:.5f}\t")
    return "\n".join(lines) + "\n"


def _marker_rows(point: timeline.Point, rng: random.Random) -> list[dict]:
    """Rows in the shape `markers.call` writes, from the demo point's marker values."""
    _, uniref = markers.load_uniref_list(config.MARKER_UNIREF_TSV)
    rows = []
    for m in markers.load_panel():
        row = {"marker": m["marker"], "genes": m["genes"], "method": m["method"],
               "value": "", "unit": "", "status": ""}
        ids = uniref.get(m["marker"], {})
        if m["method"] in markers.GENE_METHODS and ids:
            value = point.markers.get(m["marker"], {}).get("value", 0.0)
            name_only = value * (1.0 if m["method"] == "uniref" else rng.uniform(.05, .2))
            parts = []
            kos = markers.panel_kos(m)
            if kos:
                weights = [rng.uniform(.5, 1.5) for _ in kos]
                parts.append(", ".join(f"{k}={(value - name_only) * w / sum(weights):.2f}"
                                       for k, w in zip(kos, weights)))
            parts.append(f"name-only clusters={name_only:.2f}")
            detected = round(len(ids) * min(.9, .1 + value / 150)) if value else 0
            parts.append(f"{detected}/{len(ids)} clusters detected")
            carriers = [(g, point.genera.get(g, 0.0)) for g in _CARRIERS.get(m["marker"], ())]
            carriers = sorted(((g, v) for g, v in carriers if v > 0), key=lambda kv: -kv[1])[:3]
            found = sum(v for _, v in carriers)
            row.update(value=f"{value:.2f}", unit="CPM (UniRef90 sum)", components="; ".join(parts),
                       taxa="; ".join(f"{g} {100 * v / found:.0f}%" for g, v in carriers) if value and found else "",
                       status="gene abundances; not pathway activity")
        elif m["method"] == "taxon" and m["marker"] == "f_nucleatum":
            row.update(value=f"{point.species.get('Fusobacterium_nucleatum', 0.0):.4f}",
                       unit="% rel. abundance", status="ok")
        else:
            row["status"] = "not implemented"
        rows.append(row)
    for t in markers.KEY_TAXA:
        rows.append({"marker": t, "method": "taxon", "unit": "% rel. abundance",
                     "value": f"{point.species.get(t[3:], 0.0):.4f}", "status": "ok"})
    return rows


def _identity_result(point: timeline.Point, rng: random.Random) -> dict:
    """Numbers shaped like `identity.score`, judged by the real `identity.verdict`."""
    sites = rng.randint(30_000, 60_000)
    obs = int(sites * rng.uniform(1.1, 1.4))

    def person(name: str, rate: float, lr: float) -> dict:
        hom = int(obs * .55)
        return {"person": name, "hom_observations": hom, "mismatches": round(hom * rate),
                "mismatch_rate": round(hom * rate) / hom, "log10_lr_vs_best": lr}
    base = rng.uniform(.003, .005)
    people = [person(PERSON, base * rng.uniform(1.0, 1.2), 0.0),
              person("DemoParent", rng.uniform(.13, .16), -rng.uniform(300, 600)),
              person("DemoUnrelated", rng.uniform(.27, .31), -rng.uniform(900, 1400))]
    result = {"sites": sites, "observations": obs, "error_baseline": base, "people": people}
    result.update(identity.verdict(result, PERSON), donor=PERSON)
    return result


def _genotypes(rng: random.Random) -> list[host.Genotype]:
    out = []
    for link in read_tsv(config.HOST_LINKS_TSV):
        n = rng.choices((0, 1, 2), weights=(5, 3, 2))[0]
        ref, alt = link["ref"], link["alt"]
        depth = rng.randint(18, 40)
        alt_reads = (0, depth // 2, depth)[n] + (rng.randint(-2, 2) if n == 1 else 0)
        out.append(host.Genotype(link["link"], link["gene"], link["rsid"],
                                 "/".join([ref] * (2 - n) + [alt] * n), n, "called (demo)",
                                 f"{depth - alt_reads},{alt_reads}", link["note"]))
    return out


def run(out: Path = Path("demo_output")) -> dict[str, Path]:
    out = out.expanduser().absolute()
    if (out / "manifest" / "samples.tsv").exists() and not (out / MARKER_FILE).exists():
        raise SystemExit(f"{out} holds a sample manifest that the demo did not write; pick another --out")
    config.use_root(out, out / "genomes")
    out.mkdir(parents=True, exist_ok=True, mode=0o700)
    (out / MARKER_FILE).write_text("written by `run.py demo`; safe to delete\n")
    from gut.identity import identity_paths
    from gut.preprocess import dehost_paths, qc_paths
    from gut.profile import taxa_paths

    rng = random.Random(7)
    demo = timeline.demo_timeline()
    rows, written = [], {}
    for point in demo.points:
        sid = point.sample_id
        incoming = config.INCOMING_DIR / sid
        r1, r2 = incoming / "demo_R1.fq.gz", incoming / "demo_R2.fq.gz"
        _write_bytes(r1, _fastq(rng, sid, 1))
        _write_bytes(r2, _fastq(rng, sid, 2))
        s = samples.Sample(sid, PERSON, point.collected.isoformat(), LAB, point.vendor_id, r1, r2,
                           sha256(r1), sha256(r2), "synthetic demo sample")
        rows.append({f: str(getattr(s, f) or "") for f in samples.FIELDS})

        q = qc_paths(s)
        before = int(point.reads / rng.uniform(.9, .95))
        write_private(q["json"], json.dumps({"summary": {
            "before_filtering": {"total_reads": before, "q30_rate": rng.uniform(.88, .91)},
            "after_filtering": {"total_reads": point.reads, "q30_rate": rng.uniform(.93, .95)}}}, indent=2))
        mark_completed(q["dir"] / ".qc.done.json", fingerprint([r1, r2], {"demo": True}), [q["json"]])

        d = dehost_paths(s)
        write_private(d["summary"], json.dumps({"removed_fraction": point.human,
                                                "alignment_rate": point.human * rng.uniform(1.0, 1.05)}))
        mark_completed(d["dir"] / ".dehost.done.json", fingerprint([q["json"]], {"demo": True}), [d["summary"]])

        t = taxa_paths(s)
        write_private(t["profile"], _profile(sid, point.species, point.genera))
        mark_completed(t["dir"] / ".taxa.done.json", fingerprint([d["summary"]], {"demo": True}), [t["profile"]])

        m = config.MARKERS_DIR / sid / "markers.tsv"
        write_tsv(m, _marker_rows(point, rng), ["marker", "genes", "method", "value", "unit", "status",
                                                "components", "taxa"])
        mark_completed(m.parent / ".markers.done.json",
                       fingerprint([config.MARKER_GENES_TSV, t["profile"]], {"demo": True}), [m])

        ident = identity_paths(s)
        write_private(ident["json"], json.dumps(_identity_result(point, rng), indent=2))
        mark_completed(ident["stamp"], fingerprint([q["json"]], {"demo": True}), [ident["json"]])
    write_tsv(config.SAMPLES_TSV, rows, samples.FIELDS)
    write_tsv(timeline.events_path(), [{"person": PERSON, "date": e.when.isoformat(), "kind": e.kind,
                                        "label": e.label} for e in demo.events],
              ["person", "date", "kind", "label"])

    gts = _genotypes(rng)
    for sid, s in samples.load().items():
        page = config.REPORTS_DIR / PERSON / f"{sid}.md"
        head = [f"# Gut metagenome — {sid}", "", NOTICE, "",
                f"_Generated {date.today().isoformat()}. Research use, not a diagnosis._", ""]
        body = report._qc_section(s) + report.host_table(gts) + report._markers_section(s)
        write_private(page, "\n".join(head + body))
        written[sid] = page

    t = timeline.collect(PERSON)
    t.demo = True
    written["timeline"] = timeline.write(t)
    for name, path in written.items():
        log.info("demo %s → %s", name, path)
    return written
