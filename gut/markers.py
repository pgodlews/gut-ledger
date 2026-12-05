"""Marker-gene and key-taxon calls from HUMAnN's gene families and MetaPhlAn's profile.

Outputs raw quantities (CPM, % abundance) with no "low/normal/high" label: there is no
reference cohort here yet, and a label without one would be an invented threshold.
Labels come once there's a baseline to compare against (repeat samples, or a public cohort).

Gene markers are sums over a fixed list of UniRef90 clusters (panels/marker_uniref90.tsv):
the clusters the 2019 KO map assigns to the marker's KOs, plus clusters whose UniProt name
matches the marker's curated name patterns. The KO map alone misses real clusters.
"""

from __future__ import annotations

import bz2
import csv
import gzip
import hashlib
import json
import os
import re
import tempfile
from collections import defaultdict
from pathlib import Path

from gut import config, samples
from gut.profile import function_paths, taxa_paths, validate_profile_references
from gut.reference import recorded_digests, verify_record
from gut.util import (log, read_tsv, write_tsv, require_completed, fingerprint, completed, mark_completed,
                      sample_locked, reference_locked)

KEY_TAXA = [
    "s__Faecalibacterium_prausnitzii", "s__Akkermansia_muciniphila",
    "s__Bifidobacterium_longum", "s__Bifidobacterium_adolescentis",
    "s__Segatella_copri", "s__Prevotella_copri", "s__Bilophila_wadsworthia",
    "s__Escherichia_coli", "s__Fusobacterium_nucleatum", "s__Methanobrevibacter_smithii",
    "s__Oxalobacter_formigenes",
]

KO_MAP = "map_ko_uniref90.txt.gz"
NAME_MAP = "map_uniref90_name.txt.bz2"
GENE_METHODS = ("ko", "uniref")
BUILT_FROM = "# built-from "
_FRAGMENT = re.compile(r"\s*\(fragment\)\s*$", re.I)


def load_panel(path: Path | None = None) -> list[dict[str, str]]:
    return read_tsv(path or config.MARKER_GENES_TSV)


def panel_kos(m: dict[str, str]) -> list[str]:
    if m["method"] not in GENE_METHODS:
        return []
    return [k for k in (m.get("kos") or "").split(",") if k and k != "-"]


def panel_key(panel: list[dict[str, str]]) -> str:
    """Digest of the columns the UniRef90 list is built from; editing `why` needs no rebuild."""
    rows = [[m["marker"], m["method"], m.get("kos") or "", m.get("uniref_include") or "",
             m.get("uniref_exclude") or ""] for m in panel if m["method"] in GENE_METHODS]
    return hashlib.sha256(json.dumps(rows).encode()).hexdigest()


def _patterns(m: dict[str, str]):
    include = (m.get("uniref_include") or "").strip()
    exclude = (m.get("uniref_exclude") or "").strip()
    return (re.compile(include, re.I) if include else None,
            re.compile(exclude, re.I) if exclude else None)


def name_matcher(m: dict[str, str]):
    """Case-insensitive include/exclude regex search on a UniProt name minus "(Fragment)"."""
    if m["method"] not in GENE_METHODS:
        return None
    inc, exc = _patterns(m)
    if not inc:
        return None

    def match(name: str) -> bool:
        base = _FRAGMENT.sub("", name)
        return bool(inc.search(base)) and not (exc and exc.search(base))
    return match


def name_excluded(m: dict[str, str], name: str) -> bool:
    """`uniref_exclude` also drops KO members whose UniProt name matches it."""
    _, exc = _patterns(m)
    return bool(exc and exc.search(_FRAGMENT.sub("", name)))


def build_uniref_list(mapping_dir: Path, out: Path, panel_path: Path | None = None) -> Path:
    """Write the marker → UniRef90 list from the KO map and the UniProt name map."""
    panel = load_panel(panel_path)
    by_ko: dict[str, list[str]] = defaultdict(list)
    for m in panel:
        for k in panel_kos(m):
            by_ko[k].append(m["marker"])
    matchers = [(m["marker"], f) for m in panel if (f := name_matcher(m))]
    # One combined search per name line; the per-marker patterns only run on candidates.
    prefilter = re.compile("|".join(f"(?:{(m.get('uniref_include') or '').strip()})"
                                    for m in panel if name_matcher(m)), re.I) if matchers else None
    sources: dict[tuple[str, str], set[str]] = defaultdict(set)
    with gzip.open(mapping_dir / KO_MAP, "rt") as fh:
        for line in fh:
            ko, *members = line.rstrip("\n").split("\t")
            for marker in by_ko.get(ko, ()):
                for u in members:
                    sources[(marker, u)].add(ko)
    wanted = {u for _, u in sources}
    names: dict[str, str] = {}
    with bz2.open(mapping_dir / NAME_MAP, "rt") as fh:
        for line in fh:
            uid, _, name = line.rstrip("\n").partition("\t")
            hit = False
            if prefilter and prefilter.search(_FRAGMENT.sub("", name)):
                for marker, match in matchers:
                    if match(name):
                        sources[(marker, uid)].add("name")
                        hit = True
            if hit or uid in wanted:
                names[uid] = name
    by_marker = {m["marker"]: m for m in panel}
    for key in [k for k, src in sources.items() if src != {"name"}]:
        marker, u = key
        if name_excluded(by_marker[marker], names.get(u, "")):
            del sources[key]
    digests = recorded_digests(mapping_dir)
    meta = {"panel": panel_key(panel), KO_MAP: digests[KO_MAP], NAME_MAP: digests[NAME_MAP]}
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", newline="", dir=out.parent, delete=False) as fh:
        tmp = Path(fh.name)
        try:
            fh.write("# Marker → UniRef90 clusters. Generated by `run.py marker-panel`; do not edit by hand.\n")
            fh.write("# source: KO ids from map_ko_uniref90, `name` = UniProt name matched the panel patterns.\n")
            fh.write(BUILT_FROM + json.dumps(meta, sort_keys=True) + "\n")
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["marker", "uniref90", "source", "name"])
            for (marker, u), src in sorted(sources.items()):
                w.writerow([marker, u, ",".join(sorted(src)), names.get(u, "")])
            fh.flush()
            os.fsync(fh.fileno())
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    tmp.replace(out)
    log.info("UniRef90 marker list: %d clusters → %s", len(sources), out)
    return out


@reference_locked(shared=True)
def build_panel(out: Path | None = None) -> Path:
    mapping_dir = config.HUMANN_DB_DIR / "utility_mapping"
    verify_record(mapping_dir)
    return build_uniref_list(mapping_dir, out or config.MARKER_UNIREF_TSV)


def load_uniref_list(path: Path) -> tuple[dict[str, str], dict[str, dict[str, str]]]:
    meta: dict[str, str] = {}
    try:
        with path.open() as fh:
            for line in fh:
                if line.startswith(BUILT_FROM):
                    meta = json.loads(line[len(BUILT_FROM):])
                    break
    except (OSError, ValueError) as e:
        raise SystemExit(f"unreadable UniRef90 marker list {path}: {e}") from e
    lists: dict[str, dict[str, str]] = defaultdict(dict)
    for r in read_tsv(path):
        lists[r["marker"]][r["uniref90"]] = r["source"]
    return meta, lists


def check_uniref_list(meta: dict[str, str], panel: list[dict[str, str]], mapping: dict[str, str]) -> None:
    if (not meta or meta.get("panel") != panel_key(panel)
            or any(meta.get(f) != mapping.get(f) for f in (KO_MAP, NAME_MAP))):
        raise SystemExit("panels/marker_uniref90.tsv does not match the marker panel or the installed "
                         "UniRef90 mapping; rebuild it with `run.py marker-panel` on the compute host")


def read_ko_cpm(path: Path) -> dict[str, float]:
    """Community-level KO totals. HUMAnN also emits per-taxon `KO|g__...` stratified rows;
    only the unstratified row is summed so nothing is counted twice."""
    out: dict[str, float] = {}
    with path.open() as fh:
        next(fh)
        for line in fh:
            feat, val = line.rstrip("\n").split("\t")[:2]
            if "|" in feat:
                continue
            out[feat.split(":")[0]] = float(val)
    return out


def taxon_label(stratum: str) -> str:
    """Genus of a HUMAnN stratum. Strata are 2019 ChocoPhlAn pangenome labels assigned to
    MetaPhlAn vJun23 SGBs, not species calls, so species names would overstate precision."""
    m = re.match(r"g__([^.]+)", stratum)
    return m.group(1).replace("_", " ") if m else stratum


def read_genefamilies(path: Path, wanted: set[str]):
    """RPK totals and per-taxon strata for `wanted` clusters, plus the CPM denominator.

    The denominator is the sum of all unstratified rows (UNMAPPED included). The KO CPM table
    is normalised after regrouping, which credits a cluster to every KO it belongs to, so its
    total is very slightly larger and the two scales agree closely rather than exactly.
    """
    total = 0.0
    totals: dict[str, float] = {}
    strata: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    with path.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            feat, val = line.rstrip("\n").split("\t")[:2]
            uid, sep, stratum = feat.partition("|")
            if not sep:
                total += float(val)
                if uid in wanted:
                    totals[uid] = float(val)
            elif uid in wanted:
                strata[uid][taxon_label(stratum)] += float(val)
    return total, totals, strata


def read_metaphlan(path: Path) -> dict[str, float]:
    """Species-level relative abundance (%), keyed by the leaf clade name (s__...)."""
    out: dict[str, float] = {}
    with path.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            leaf = cols[0].split("|")[-1]
            # MetaPhlAn 4: clade_name, clade_taxid, relative_abundance, [coverage, reads...]
            if leaf.startswith("s__") and len(cols) >= 3:
                out[leaf] = float(cols[2])
    return out


def gene_marker(m: dict[str, str], ids: dict[str, str], ko: dict[str, float],
                total: float, totals: dict[str, float], strata) -> dict[str, str]:
    cpm = (lambda rpk: rpk * 1e6 / total) if total else (lambda rpk: 0.0)
    by_ko = sum(totals.get(u, 0.0) for u, src in ids.items() if src != "name")
    by_name = sum(totals.get(u, 0.0) for u, src in ids.items() if src == "name")
    taxa: dict[str, float] = defaultdict(float)
    for u in ids:
        for t, v in strata.get(u, {}).items():
            taxa[t] += v
    parts = []
    kos = panel_kos(m)
    if kos:
        # Counted KO members per KO. HUMAnN's KO table also holds members uniref_exclude drops,
        # so show its value only where the two differ.
        counted: dict[str, float] = defaultdict(float)
        for u, src in ids.items():
            for k in src.split(","):
                if k != "name":
                    counted[k] += totals.get(u, 0.0)
        shown = []
        for k in kos:
            mine, table = cpm(counted.get(k, 0.0)), ko.get(k, 0.0)
            shown.append(f"{k}={mine:.2f}" + (f" (KO table {table:.2f})"
                                              if abs(mine - table) >= 0.005 else ""))
        parts.append(", ".join(shown))
    parts.append(f"name-only clusters={cpm(by_name):.2f}")
    detected = sum(1 for u in ids if totals.get(u, 0.0) > 0)
    parts.append(f"{detected}/{len(ids)} clusters detected")
    found = sum(taxa.values())
    top = sorted(taxa.items(), key=lambda kv: -kv[1])[:3]
    return {"value": f"{cpm(by_ko + by_name):.2f}", "unit": "CPM (UniRef90 sum)",
            "components": "; ".join(parts),
            "taxa": "; ".join(f"{t} {100 * v / found:.0f}%" for t, v in top) if found else "",
            "status": "gene abundances; not pathway activity"}


@sample_locked
@reference_locked(shared=True)
def call(sample_id: str) -> Path:
    s = samples.get(sample_id)
    samples.verify_reads(s)
    out = config.MARKERS_DIR / sample_id / "markers.tsv"
    fp = function_paths(s)
    ko_path, gf_path, mpa_path = fp["ko"], fp["genefamilies"], taxa_paths(s)["profile"]
    require_completed(ko_path.parent / ".function.done.json")
    require_completed(mpa_path.parent / ".taxa.done.json")
    validate_profile_references(s)
    panel = load_panel()
    meta, uniref = load_uniref_list(config.MARKER_UNIREF_TSV)
    # validate_profile_references has just re-hashed utility_mapping against its record.
    check_uniref_list(meta, panel, recorded_digests(config.HUMANN_DB_DIR / "utility_mapping"))
    provenance = fingerprint([config.MARKER_GENES_TSV, config.MARKER_UNIREF_TSV]
                             + [p for p in (ko_path, gf_path, mpa_path) if p.exists()],
                             {"marker_format": 5})
    stamp = out.parent / ".markers.done.json"
    if completed(stamp, provenance, [out]):
        log.info("%s: markers done, skipping", sample_id)
        return out
    stamp.unlink(missing_ok=True)
    have_function = ko_path.exists() and gf_path.exists()
    ko = read_ko_cpm(ko_path) if have_function else {}
    wanted = {u for ids in uniref.values() for u in ids}
    total, totals, strata = read_genefamilies(gf_path, wanted) if have_function else (0.0, {}, {})
    mpa = read_metaphlan(mpa_path) if mpa_path.exists() else None

    rows = []
    for m in panel:
        row = {"marker": m["marker"], "genes": m["genes"], "method": m["method"],
               "value": "", "unit": "", "status": ""}
        ids = uniref.get(m["marker"], {})
        if m["method"] in GENE_METHODS and ids:
            if not have_function:
                row["status"] = "no HUMAnN output"
            else:
                row.update(gene_marker(m, ids, ko, total, totals, strata))
        elif m["method"] == "taxon":
            taxon = "s__Fusobacterium_nucleatum" if m["marker"] == "f_nucleatum" else ""
            if not taxon:
                row["status"] = "not implemented"
            elif mpa is None:
                row["status"] = "no MetaPhlAn output"
            else:
                row.update(value=f"{mpa.get(taxon, 0.0):.4f}", unit="% rel. abundance", status="ok")
        else:
            row["status"] = "not implemented"
        rows.append(row)

    for t in KEY_TAXA:
        rows.append({"marker": t, "method": "taxon", "unit": "% rel. abundance",
                     "value": "" if mpa is None else f"{mpa.get(t, 0.0):.4f}",
                     "status": "no MetaPhlAn output" if mpa is None else "ok"})

    write_tsv(out, rows, ["marker", "genes", "method", "value", "unit", "status",
                          "components", "taxa"])
    mark_completed(stamp, provenance, [out])
    log.info("%s: %d markers → %s", sample_id, len(rows), out)
    return out
