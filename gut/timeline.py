"""One person's stool samples over time, as a single self-contained HTML page.

The page uses Genome Ledger's visual layer unchanged (`gut/theme.py` is a copy of its
`pipeline/theme.py`, and the same bundled fonts are embedded), so the two projects look like
one product. Colour keeps Genome Ledger's rule of carrying meaning: coral (`--hom`) marks a
strong change, amber (`--het`) a moderate one, the accent colour neutral data. Composition
bars need categorical colours; those avoid coral and amber.

A gut sample is a snapshot of something that drifts, so the page leads with time: when the
samples were taken, what happened in between (`manifest/events.tsv`), how far the community
moved, and what changed most between the last two samples. Changes smaller than ordinary
day-to-day variation (under 2×, or below 0.1 % in both samples) are not listed.
"""

from __future__ import annotations

import base64
import csv
import html
import json
import math
import random
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

from gut import config, samples, theme
from gut.util import data_lock, log, read_tsv, require_completed, write_private

EVENT_KINDS = ("diet", "antibiotics", "illness", "travel", "medication", "other")
STALE_DAYS = 180       # older than this, treat a sample as history
MIN_PCT = 0.1          # % abundance: below this in both samples, a change is noise
MIN_CPM = 1.0          # marker CPM: same idea
MIN_FOLD = 2.0
STRONG_FOLD = 4.0
TOP_GENERA = 9
# Categorical colours for composition bars: mid-lightness so they read on both themes, and
# none close to --hom (coral) or --het (amber), which mean "strong" and "moderate change".
PALETTE = ("#3FB8AF", "#5B9CF5", "#8E7CF0", "#A3C95A", "#E8698A", "#4FC1E8", "#C78B5E",
           "#7FD1A8", "#B58BD8")
FONTS_DIR = Path(__file__).resolve().parent / "fonts"


@dataclass
class Point:
    sample_id: str
    collected: date
    vendor_id: str = ""
    species: dict[str, float] = field(default_factory=dict)   # % relative abundance
    genera: dict[str, float] = field(default_factory=dict)
    markers: dict[str, dict] = field(default_factory=dict)    # name -> value, unit, genes
    reads: int | None = None
    human: float | None = None
    identity: str = ""


@dataclass
class Event:
    when: date
    label: str
    kind: str = "other"


@dataclass
class Timeline:
    person: str
    points: list[Point]
    events: list[Event]
    demo: bool = False


# --- data ---------------------------------------------------------------------------------

def events_path() -> Path:
    return config.MANIFEST_DIR / "events.tsv"


def read_events(person: str) -> list[Event]:
    out = []
    for r in read_tsv(events_path()):
        if r.get("person") == person:
            out.append(Event(date.fromisoformat(r["date"]), r["label"], r.get("kind") or "other"))
    return sorted(out, key=lambda e: e.when)


def add_event(person: str, when: str, label: str, kind: str = "other") -> None:
    samples.make_id(person, when)          # validates both
    if kind not in EVENT_KINDS:
        raise SystemExit(f"kind must be one of {', '.join(EVENT_KINDS)}")
    if any(c in label for c in "\t\r\n"):
        raise SystemExit("label must be one line without tabs")
    path = events_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with data_lock("events"):
        new = not path.exists() or path.stat().st_size == 0
        with path.open("a", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            if new:
                w.writerow(["person", "date", "kind", "label"])
            w.writerow([person, when, kind, label])
    log.info("event for %s on %s: %s", person, when, label)


def read_profile(path: Path) -> tuple[dict[str, float], dict[str, float]]:
    """Species and genus abundances from a MetaPhlAn profile (default rel_ab format)."""
    species, genera, col = {}, {}, 2
    with path.open() as fh:
        for line in fh:
            if line.startswith("#clade_name"):
                col = line[1:].rstrip("\n").split("\t").index("relative_abundance")
                continue
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            clade = f[0].split("|")[-1]
            if clade.startswith("s__"):
                species[clade[3:]] = float(f[col])
            elif clade.startswith("g__"):
                genera[clade[3:]] = float(f[col])
    return species, genera


def read_markers(path: Path) -> dict[str, dict]:
    out = {}
    for r in read_tsv(path):
        try:
            value = float(r["value"])
        except (KeyError, ValueError):
            continue
        if r.get("method") in ("ko", "uniref"):
            out[r["marker"]] = {"value": value, "unit": "CPM", "genes": r.get("genes", "")}
    return out


def _current(stamp: Path, sample_id: str) -> bool:
    """Whether a stage's result may be shown. A stale one is left out; it never stops the page."""
    try:
        require_completed(stamp)
        return True
    except SystemExit as e:
        log.warning("%s: result not shown: %s", sample_id, e)
        return False


def collect(person: str) -> Timeline:
    from gut.identity import identity_paths
    from gut.preprocess import dehost_paths, qc_paths
    from gut.profile import taxa_paths
    points = []
    for s in samples.load().values():
        if s.person != person:
            continue
        tp = taxa_paths(s)
        try:
            require_completed(tp["dir"] / ".taxa.done.json")
        except SystemExit as e:
            log.warning("%s: left out of the timeline: %s", s.sample_id, e)
            continue
        species, genera = read_profile(tp["profile"])
        p = Point(s.sample_id, date.fromisoformat(s.collected), s.vendor_id, species, genera)
        mk = config.MARKERS_DIR / s.sample_id / "markers.tsv"
        if mk.exists() and _current(mk.parent / ".markers.done.json", s.sample_id):
            p.markers = read_markers(mk)
        q = qc_paths(s)["json"]
        if q.exists() and _current(q.parent / ".qc.done.json", s.sample_id):
            p.reads = json.loads(q.read_text())["summary"]["after_filtering"]["total_reads"]
        d = dehost_paths(s)["summary"]
        if d.exists() and _current(d.parent / ".dehost.done.json", s.sample_id):
            p.human = json.loads(d.read_text()).get("removed_fraction")
        ident = identity_paths(s)
        if ident["json"].exists():
            p.identity = (json.loads(ident["json"].read_text()).get("verdict", "")
                          if _current(ident["stamp"], s.sample_id) else "unverified")
        points.append(p)
    if not points:
        raise SystemExit(f"no profiled samples for {person}")
    return Timeline(person, sorted(points, key=lambda p: p.collected), read_events(person))


# --- measures -----------------------------------------------------------------------------

def shannon(species: dict[str, float]) -> float | None:
    total = sum(species.values())
    if total <= 0:
        return None
    return -sum((v / total) * math.log(v / total) for v in species.values() if v > 0)


def bray_curtis(a: dict[str, float], b: dict[str, float]) -> float:
    keys = a.keys() | b.keys()
    den = sum(a.get(k, 0.0) + b.get(k, 0.0) for k in keys)
    return sum(abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in keys) / den if den else 0.0


def _strong(fold: float, a: float, b: float, floor: float) -> bool:
    """One rule for coral everywhere: a large fold change that is also well above the floor."""
    return fold >= STRONG_FOLD and max(a, b) >= 5 * floor


def changes(before: dict[str, float], after: dict[str, float], floor: float) -> list[dict]:
    """Changes of at least MIN_FOLD where either side reaches `floor`, largest first."""
    out = []
    for k in before.keys() | after.keys():
        b, a = before.get(k, 0.0), after.get(k, 0.0)
        if max(a, b) < floor:
            continue
        if b <= 0 or a <= 0:
            kind, fold = ("new" if b <= 0 else "gone"), math.inf
        else:
            fold = max(a, b) / min(a, b)
            if fold < MIN_FOLD:
                continue
            kind = "up" if a > b else "down"
        out.append({"name": k, "before": b, "after": a, "fold": fold, "kind": kind,
                    "strong": _strong(fold, a, b, floor), "size": abs(a - b)})
    return sorted(out, key=lambda c: (-min(c["fold"], 1e6), -c["size"]))


# --- rendering ------------------------------------------------------------------------------

def _e(s) -> str:
    return html.escape(str(s), quote=True)


def _label(name: str) -> str:
    return name.replace("_", " ")


def _pct(v: float) -> str:
    return f"{v:.2f}%" if v < 10 else f"{v:.1f}%"


def _num(v: float) -> str:
    return f"{v:.2f}" if v < 10 else f"{v:.1f}" if v < 100 else f"{v:.0f}"


def _font_faces() -> str:
    """theme's @font-face rules with the bundled fonts embedded, so the page is one file."""
    out = []
    for family, weight, name in theme._FACES:
        f = FONTS_DIR / name
        if f.exists():
            data = base64.b64encode(f.read_bytes()).decode()
            out.append(f"@font-face{{font-family:'{family}';font-weight:{weight};"
                       f"font-style:normal;font-display:swap;"
                       f"src:url(data:font/woff2;base64,{data}) format('woff2')}}")
    return "".join(out)


GUT_STYLE = """
.tl { position:relative; height:12px; border-radius:6px; background:var(--track);
  margin:3.6rem 0 1.4rem; }
.tl .pin { position:absolute; top:-6px; width:24px; height:24px; margin-left:-12px;
  border-radius:50%; background:var(--accent); border:4px solid var(--panel); }
.tl .pin.ev { background:var(--dn); border-radius:8px; display:flex; align-items:center;
  justify-content:center; }
.tl .pin.ev b, .evlist b { font-family:var(--mono); font-size:.66rem; font-weight:500;
  color:var(--bg); }
.evlist { list-style:none; padding:0; margin:1rem 0 0; display:flex; flex-wrap:wrap;
  gap:.5rem 1.4rem; font-size:.86rem; color:var(--fg2); }
.evlist li { display:flex; align-items:center; gap:.5rem; margin:0; }
.evlist b { display:inline-flex; align-items:center; justify-content:center; width:18px;
  height:18px; border-radius:6px; background:var(--dn); }
.evlist code { font-size:.76rem; }
.tl .now { position:absolute; top:-8px; width:2px; height:28px; margin-left:-1px;
  background:var(--tick); }
.tl .lab { position:absolute; transform:translateX(-50%); font-family:var(--mono);
  font-size:.74rem; white-space:nowrap; color:var(--fg2); }
.tl .lab.r0 { top:-2.1rem; } .tl .lab.r1 { top:-3.3rem; } .tl .lab.r2 { top:-4.5rem; }
.tl .lab.left { transform:none; } .tl .lab.right { transform:translateX(-100%); }
.comp { display:grid; grid-template-columns:6.6rem minmax(0,1fr); gap:.4rem .9rem;
  align-items:center; }
.comp .d { font-family:var(--mono); font-size:.78rem; color:var(--muted); }
.comp .bar { display:flex; height:26px; border-radius:8px; overflow:hidden;
  background:var(--track); }
.comp .bar i { display:block; height:100%; min-width:1px; }
.comp .bar i + i { box-shadow:inset 1px 0 0 var(--panel); }
.keys { display:flex; flex-wrap:wrap; gap:.35rem 1rem; margin-top:1rem; font-size:.84rem;
  color:var(--fg2); }
.keys span::before { content:""; display:inline-block; width:10px; height:10px;
  border-radius:3px; margin-right:.4rem; background:var(--c); vertical-align:-1px; }
.spark { display:grid; grid-template-columns:minmax(0,1fr) 120px 4.6rem 4.4rem;
  gap:.55rem .9rem; align-items:center; font-size:.9rem; }
.spark .nm small { display:block; font-family:var(--mono); font-size:.72rem;
  color:var(--muted); }
.spark svg { width:120px; height:30px; overflow:visible; }
.spark svg polyline { fill:none; stroke:var(--accent); stroke-width:2;
  stroke-linejoin:round; stroke-linecap:round; }
.spark svg circle { fill:var(--accent); }
.spark b { font-family:var(--mono); font-weight:500; text-align:right; }
.spark .ch { font-family:var(--mono); font-size:.76rem; text-align:right; color:var(--muted); }
.ch.hom { color:var(--hom-text); } .ch.het { color:var(--het-text); }
.legend2 span.smp::before { background:var(--accent); }
.legend2 span.evt::before { background:var(--dn); border-radius:3px; }
.finding .z.acc { background:var(--accent); color:var(--bg); }
.finding .z.mut { background:var(--raised); color:var(--fg2); }
main.content > .card, main.content > .grid { margin:0 0 1rem; }
section[id] { scroll-margin-top:1rem; }
@media (max-width: 720px) {
  .spark { grid-template-columns:minmax(0,1fr) 80px 4rem; }
  .spark svg { width:80px; } .spark .ch { display:none; }
  .comp { grid-template-columns:5.6rem minmax(0,1fr); }
}
"""

LOGO = ('<svg width="26" height="26" viewBox="0 0 26 26" fill="none" stroke="currentColor" '
        'stroke-width="2" stroke-linecap="round" aria-hidden="true">'
        '<path d="M5 4h13a3.5 3.5 0 0 1 0 7H8a3.5 3.5 0 0 0 0 7h11a3.5 3.5 0 0 1 0 7"/>'
        '<path d="M5 4v0"/></svg>')

SECTIONS = (("overview", "Overview"), ("changes", "What changed"), ("composition", "Composition"),
            ("markers", "Marker genes"), ("taxa", "Key species"), ("samples", "Samples"))

KEY_SPECIES = ("Faecalibacterium_prausnitzii", "Akkermansia_muciniphila", "Bifidobacterium_longum",
               "Bifidobacterium_adolescentis", "Segatella_copri", "Methanobrevibacter_smithii",
               "Bilophila_wadsworthia", "Escherichia_coli", "Fusobacterium_nucleatum",
               "Oxalobacter_formigenes")


def _head(t: Timeline, today: date) -> str:
    style = theme.STYLE.replace(theme.FONTS_TOKEN, _font_faces()) + theme.SHELL_STYLE + GUT_STYLE
    return ("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
            "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n"
            f"<title>Gut Ledger · {_e(t.person)}</title>\n<style>{style}</style>\n"
            f"{theme.SCRIPT}\n</head>\n")


def _nav(t: Timeline) -> str:
    has_markers = any(p.markers for p in t.points)
    items = "".join(f'<li><a href="#{k}">{_e(v)}</a></li>' for k, v in SECTIONS
                    if k != "markers" or has_markers)
    return (f'<nav class="tree" aria-label="Sections"><p class="brand">{LOGO}Gut Ledger</p>'
            f'<p class="who">{_e(t.person)}</p>'
            f'<details open><summary>Over time</summary><ul>{items}</ul></details>'
            f'{theme.SWITCHER}</nav>')


def _tile(label: str, value: str, sub: str, cls: str = "") -> str:
    return (f'<div class="card"><p class="k">{_e(label)}</p>'
            f'<p class="big {cls}">{value}</p><p class="v">{_e(sub)}</p></div>')


def _card(id_: str, title: str, body: str, aside: str = "") -> str:
    return (f'<section class="card" id="{id_}" aria-label="{_e(title)}">'
            '<div style="display:flex;align-items:baseline;justify-content:space-between;gap:1rem">'
            f'<h2>{_e(title)}</h2>{aside}</div>{body}</section>')


def _axis(t: Timeline, today: date) -> str:
    dates = [p.collected for p in t.points] + [e.when for e in t.events] + [today]
    start, end = min(dates), max(dates)
    span = max(1, (end - start).days)

    def x(d: date) -> float:
        return 2 + 96 * (d - start).days / span

    # A date label is about 26 % of the track on a phone; placing by that width keeps labels
    # apart on every screen (wider screens just use more rows than they strictly need).
    width = 26.0
    rows_end: list[float] = []
    parts = [f'<span class="now" style="left:{x(today):.1f}%" title="today"></span>']
    for p in t.points:
        pos = x(p.collected)
        anchor, lo = ((" left", pos) if pos < width / 2 + 2 else
                      (" right", pos - width) if pos > 98 - width / 2 else ("", pos - width / 2))
        row = next((i for i, end in enumerate(rows_end) if lo > end + 1), None)
        if row is None:
            row = min(len(rows_end), 2)
            if row == len(rows_end):
                rows_end.append(0.0)
        rows_end[row] = lo + width
        parts.append(f'<span class="pin" style="left:{pos:.1f}%" title="{_e(p.sample_id)}"></span>'
                     f'<span class="lab r{row}{anchor}" style="left:{pos:.1f}%">'
                     f'{p.collected}</span>')
    items = []
    for i, e in enumerate(t.events, 1):
        pos = x(e.when)
        parts.append(f'<span class="pin ev" style="left:{pos:.1f}%" title="{_e(e.label)}">'
                     f'<b>{i}</b></span>')
        items.append(f'<li><b>{i}</b><code>{e.when}</code>{_e(e.label)}</li>')
    events = f'<ol class="evlist">{"".join(items)}</ol>' if items else ""
    top = 2.4 + 1.2 * max(0, len(rows_end) - 1)
    legend = '<div class="legend2"><span class="smp">sample</span><span class="evt">event</span></div>'
    return _card("overview", "When the samples were taken",
                 f'<div class="tl" style="margin-top:{top + 1.2:.1f}rem">{"".join(parts)}</div>'
                 f'<div class="gaxis"><span>{start}</span>'
                 f'<span>{f"today · {today}" if end == today else end}</span></div>'
                 f'{events}', legend)


def _tiles(t: Timeline, today: date) -> str:
    first, last = t.points[0], t.points[-1]
    age = (today - last.collected).days
    tiles = [_tile("Samples", str(len(t.points)),
                   f"{first.collected} → {last.collected}" if len(t.points) > 1 else
                   f"collected {last.collected}", "c-acc")]
    stale = age > STALE_DAYS
    tiles.append(_tile("Latest sample, days old", str(age),
                       "older than six months: read it as history" if stale else
                       f"collected {last.collected}", "c-het" if stale else ""))
    if len(t.points) > 1 and not (t.points[-2].species and last.species):
        tiles.append(_tile("Community change", "—", "needs species results in both samples", "c-mut"))
    elif len(t.points) > 1:
        bc = bray_curtis(t.points[-2].species, last.species)
        tiles.append(_tile("Community change", f'{bc * 100:.0f}<span style="font-size:1.3rem" '
                           'class="c-mut">%</span>', f"Bray–Curtis since {t.points[-2].collected}",
                           "c-hom" if bc >= .6 else "c-het" if bc >= .4 else "c-acc"))
    else:
        tiles.append(_tile("Community change", "—", "needs a second sample", "c-mut"))
    h = shannon(last.species)
    sub = "Shannon, species level"
    if len(t.points) > 1 and h is not None:
        hp = shannon(t.points[-2].species)
        if hp is not None:
            sub = f"Shannon · {h - hp:+.2f} since {t.points[-2].collected}"
    tiles.append(_tile("Diversity", f"{h:.2f}" if h is not None else "—", sub))
    return f'<section class="grid g4">{"".join(tiles)}</section>'


def _change_item(c: dict, fmt, seen_before: bool = False) -> str:
    if c["kind"] in ("new", "gone"):
        back = seen_before and c["kind"] == "new"
        z, cls = ("back" if back else c["kind"]), "hom" if c["strong"] else "het"
        verb = ("detected again after a sample without it" if back
                else "appeared" if c["kind"] == "new" else "no longer detected")
    else:
        z = f'{"↑" if c["kind"] == "up" else "↓"}{c["fold"]:.0f}×' if c["fold"] >= 10 else \
            f'{"↑" if c["kind"] == "up" else "↓"}{c["fold"]:.1f}×'
        cls = "hom" if c["strong"] else "het"
        verb = f'{"rose" if c["kind"] == "up" else "fell"} {c["fold"]:.1f}-fold'
    return (f'<div class="finding"><div class="z {cls}">{_e(z)}</div><div>'
            f'<p class="n">{_e(_label(c["name"]))}</p>'
            f'<p class="m">{fmt(c["before"])} → {fmt(c["after"])}</p>'
            f'<p class="s">{_e(verb[:1].upper() + verb[1:])}.</p></div></div>')


def _changes(t: Timeline) -> str:
    if len(t.points) < 2:
        body = ('<p class="v">One sample so far. The next one will show what changed, '
                'and which findings are stable enough to act on.</p>')
        return _card("changes", "What changed", body)
    prev, last = t.points[-2], t.points[-1]
    sp = changes(prev.species, last.species, MIN_PCT)[:6]
    earlier = {k for p in t.points[:-2] for k, v in p.species.items() if v > 0}
    # A marker missing from a sample was not measured there, which is not the same as zero.
    measured = prev.markers.keys() & last.markers.keys()
    mk = changes({k: prev.markers[k]["value"] for k in measured},
                 {k: last.markers[k]["value"] for k in measured}, MIN_CPM)[:6]
    no_marker = ("No marker changed beyond day-to-day variation." if measured
                 else "Marker genes were not measured in both samples.")
    between = [e for e in t.events if prev.collected < e.when <= last.collected]
    lead = ""
    if between:
        lead = ('<p class="v">In between: ' + "; ".join(f"{e.when} {_e(e.label)}" for e in between)
                + ".</p>")
    cols = []
    cols.append('<div><h3>Species</h3>' + ("".join(_change_item(c, _pct, c["name"] in earlier) for c in sp)
                or '<p class="v">No species changed beyond day-to-day variation.</p>') + '</div>')
    cols.append('<div><h3>Marker genes</h3>' + ("".join(
        _change_item(c, lambda v: f"{_num(v)} CPM") for c in mk)
        or f'<p class="v">{no_marker}</p>') + '</div>')
    legend = (f'<div class="legend2"><span class="hom">≥ {STRONG_FOLD:.0f}× and ≥ {5 * MIN_PCT:g} % '
              f'/ {5 * MIN_CPM:g} CPM</span><span>other changes ≥ {MIN_FOLD:.0f}×</span></div>')
    return _card("changes", f"What changed since {prev.collected}",
                 lead + f'<div class="grid g2" style="margin-top:.6rem">{"".join(cols)}</div>',
                 legend)


def _composition(t: Timeline) -> str:
    mean = {}
    for p in t.points:
        for g, v in p.genera.items():
            mean[g] = mean.get(g, 0.0) + v / len(t.points)
    top = [g for g, _ in sorted(mean.items(), key=lambda kv: -kv[1])[:TOP_GENERA]]
    color = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(top)}
    rows = []
    for p in t.points:
        # Bars have a 1 px minimum width, so an absent genus must not get a segment at all.
        segs = "".join(f'<i style="width:{p.genera[g]:.3f}%;background:{color[g]}" '
                       f'title="{_e(_label(g))} {_pct(p.genera[g])}"></i>' for g in top
                       if p.genera.get(g, 0.0) >= .0005)
        other = max(0.0, 100 - sum(p.genera.get(g, 0.0) for g in top))
        if other >= .0005:
            segs += f'<i style="width:{other:.3f}%;background:var(--tick)" title="Other {_pct(other)}"></i>'
        rows.append(f'<span class="d">{p.collected}</span><div class="bar">{segs}</div>')
    keys = "".join(f'<span style="--c:{color[g]}">{_e(_label(g))}</span>' for g in top)
    keys += '<span style="--c:var(--tick)">Other</span>'
    return _card("composition", "Composition by genus",
                 f'<div class="comp">{"".join(rows)}</div><div class="keys">{keys}</div>'
                 '<p class="v" style="margin-top:.9rem">The nine most abundant genera across all '
                 'samples, from MetaPhlAn. Hover a segment for its share.</p>')


def _spark(values: list[float | None], dates: list[date]) -> str:
    pts = [(d, v) for d, v in zip(dates, values) if v is not None]
    if not pts:
        return '<svg viewBox="0 0 120 30"></svg>'
    lo, hi = 0.0, max(v for _, v in pts) or 1.0
    d0, d1 = dates[0], dates[-1]
    span = max(1, (d1 - d0).days)
    # A single point has no trend: centre it rather than imply a level.
    xy = [((6 + 108 * (d - d0).days / span) if len(dates) > 1 else 60,
           (26 - 22 * (v - lo) / (hi - lo)) if len(pts) > 1 else 15) for d, v in pts]
    line = " ".join(f"{x:.1f},{y:.1f}" for x, y in xy)
    dots = "".join(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{3.5 if i == len(xy) - 1 else 2.4}"/>'
                   for i, (x, y) in enumerate(xy))
    poly = f'<polyline points="{line}"/>' if len(xy) > 1 else ""
    return f'<svg viewBox="0 0 120 30" role="img" aria-label="trend">{poly}{dots}</svg>'


def _delta(prev: float | None, last: float | None, floor: float) -> str:
    if prev is None or last is None:
        return '<span class="ch"></span>'
    if max(prev, last) < floor or prev == last:
        return '<span class="ch">·</span>'
    if prev <= 0 or last <= 0:
        cls = "hom" if _strong(math.inf, prev, last, floor) else "het"
        return f'<span class="ch {cls}">{"new" if prev <= 0 else "gone"}</span>'
    fold = max(prev, last) / min(prev, last)
    arrow = "↑" if last > prev else "↓"
    cls = "hom" if _strong(fold, prev, last, floor) else "het" if fold >= MIN_FOLD else ""
    return f'<span class="ch {cls}">{arrow}{fold:.1f}×</span>'


def _series_card(id_: str, title: str, rows: list[tuple[str, str, list[float | None]]],
                 dates: list[date], fmt, floor: float, note: str) -> str:
    out = []
    for name, sub, values in rows:
        last = values[-1]
        prev = values[-2] if len(values) > 1 else None
        out.append(f'<span class="nm">{_e(name)}<small>{_e(sub)}</small></span>'
                   f'{_spark(values, dates)}<b>{fmt(last) if last is not None else "—"}</b>'
                   f'{_delta(prev, last, floor)}')
    return _card(id_, title, f'<div class="spark">{"".join(out)}</div>'
                 f'<p class="v" style="margin-top:.9rem">{_e(note)}</p>')


def _markers(t: Timeline) -> str:
    names = list(dict.fromkeys(k for p in t.points for k in p.markers))
    if not names:
        return ""
    dates = [p.collected for p in t.points]
    rows = []
    for n in names:
        genes = next((p.markers[n]["genes"] for p in t.points if n in p.markers), "")
        rows.append((_label(n), genes, [p.markers.get(n, {}).get("value") for p in t.points]))
    return _series_card("markers", "Marker genes", rows, dates, _num, MIN_CPM,
                        "Copies per million of all gene-family abundance (HUMAnN, UniRef90). "
                        "The arrow compares the last two samples.")


def _key_species(t: Timeline) -> list[str]:
    """Prevotella copri is Segatella copri's older name: follow whichever the profile uses."""
    names = list(KEY_SPECIES)
    seen = lambda s: any(p.species.get(s, 0.0) > 0 for p in t.points)
    if seen("Prevotella_copri"):
        i = names.index("Segatella_copri")
        names[i:i + 1] = (["Segatella_copri", "Prevotella_copri"] if seen("Segatella_copri")
                          else ["Prevotella_copri"])
    return names


def _taxa(t: Timeline) -> str:
    dates = [p.collected for p in t.points]
    names = _key_species(t)
    rows = [(_label(s), "", [p.species.get(s, 0.0) for p in t.points]) for s in names
            if any(p.species.get(s, 0.0) > 0 for p in t.points)]
    rows += [(_label(s), "not detected", [0.0] * len(t.points)) for s in names
             if not any(p.species.get(s, 0.0) > 0 for p in t.points)]
    return _series_card("taxa", "Key species", rows, dates, _pct, MIN_PCT,
                        "Relative abundance from MetaPhlAn. No reference ranges are applied.")


def _samples_table(t: Timeline, today: date) -> str:
    rows = []
    for p in reversed(t.points):
        h = shannon(p.species)
        ident = {"match": '<span class="c-acc">match</span>',
                 "mismatch": '<span class="c-hom">mismatch</span>'}.get(
                     p.identity, _e(p.identity or "not checked"))
        rows.append(f"<tr><td><code>{p.collected}</code></td><td>{(today - p.collected).days} d</td>"
                    f"<td>{f'{p.reads / 1e6:.1f} M' if p.reads else '—'}</td>"
                    f"<td>{f'{p.human:.2%}' if p.human is not None else '—'}</td>"
                    f"<td>{ident}</td><td>{sum(1 for v in p.species.values() if v > 0)}</td>"
                    f"<td>{f'{h:.2f}' if h is not None else '—'}</td></tr>")
    table = ('<div class="tablewrap" style="margin-bottom:0"><table><thead><tr><th>Collected</th>'
             '<th>Age</th><th>Reads</th><th>Removed by host filter</th><th>Identity</th><th>Species</th>'
             f'<th>Shannon</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div>')
    return _card("samples", "Samples", table)


def render_html(t: Timeline, today: date | None = None) -> str:
    today = today or date.today()
    notice = ""
    if t.demo:
        notice = ('<div class="disclaimer"><strong>Demo only — synthetic person.</strong> These '
                  'samples do not exist: every number was generated to exercise the page. '
                  'Nothing here is a finding about a real person.</div>')
    body = [notice,
            '<div class="disclaimer"><strong>Research use, not a diagnosis.</strong> Gut '
            'composition varies from day to day; read single changes with care.</div>',
            f'<p class="meta">{len(t.points)} sample(s) · MetaPhlAn 4.1.1 vJun23 · HUMAnN 3.9 · '
            f'generated {today}</p>',
            f'<h1>{_e(t.person)}</h1>',
            _axis(t, today), _tiles(t, today), _changes(t), _composition(t), _markers(t),
            _taxa(t), _samples_table(t, today),
            '<p class="foot">Changes under 2×, or below 0.1 % (1 CPM for marker genes) in both '
            'samples, are within ordinary day-to-day variation and are not listed. A gut sample '
            'is a snapshot: after six months, or after antibiotics, read it as history.</p>']
    return (_head(t, today) + '<body class="shell">\n' + _nav(t) + '\n<main class="content">\n'
            + "\n".join(b for b in body if b) + "\n</main>\n</body>\n</html>\n")


def write(t: Timeline, out: Path | None = None, today: date | None = None) -> Path:
    out = out or config.REPORTS_DIR / t.person / f"{t.person}_gut_timeline.html"
    write_private(out, render_html(t, today))
    log.info("wrote %s", out)
    return out


def build(person: str, out: Path | None = None) -> Path:
    samples.make_id(person, "2000-01-01")
    return write(collect(person), out)


# --- synthetic demo -------------------------------------------------------------------------

_DEMO_SPECIES = {
    "Bacteroides": ("uniformis", "vulgatus", "ovatus", "fragilis"),
    "Faecalibacterium": ("prausnitzii",), "Roseburia": ("intestinalis", "inulinivorans"),
    "Bifidobacterium": ("longum", "adolescentis"), "Alistipes": ("putredinis", "finegoldii"),
    "Ruminococcus": ("bromii",), "Blautia": ("obeum", "wexlerae"),
    "Akkermansia": ("muciniphila",), "Eubacterium": ("rectale", "eligens"),
    "Parabacteroides": ("distasonis", "merdae"), "Coprococcus": ("comes", "eutactus"),
    "Dorea": ("longicatena",), "Escherichia": ("coli",), "Enterobacter": ("hormaechei",),
    "Methanobrevibacter": ("smithii",), "Collinsella": ("aerofaciens",),
    "Anaerostipes": ("hadrus",), "Lachnospira": ("pectinoschiza",),
}
_DEMO_MARKERS = {"butyrate_kinase": ("buk", 55), "butyrate_cotransferase": ("but", 18),
                 "bile_salt_hydrolase": ("bsh", 80), "gaba": ("gadA,gadB", 28),
                 "beta_glucuronidase": ("uidA", 16), "indole": ("tnaA", 11),
                 "methanogenesis": ("mcrA", 3.5), "urease": ("ureC", 12),
                 "lps_lipidA": ("lpxC", 22), "sulfite_reduction": ("dsrA,dsrB", 2.2),
                 "tma_choline": ("cutC", 0.4), "tma_carnitine": ("cntA,cntB", 0.25),
                 "oxalate_degradation": ("oxc,frc", 1.6), "bile_7a_dehydroxylation": ("baiB-baiI", 0.6),
                 "histamine": ("hdc", 0.9)}


def demo_timeline() -> Timeline:
    """A made-up person: baseline, a fibre-rich diet, a course of antibiotics, recovery."""
    rng = random.Random(20260101)
    base = {}
    for g, sps in _DEMO_SPECIES.items():
        for s in sps:
            base[f"{g}_{s}"] = rng.lognormvariate(0, 1.2)
    base["Bifidobacterium_longum"] *= .05
    base["Bifidobacterium_adolescentis"] *= .05
    base["Enterobacter_hormaechei"] *= .02
    base["Escherichia_coli"] *= .1
    stages = [  # date, genus multipliers, marker multipliers, reads, human fraction
        (date(2026, 1, 12), {}, {}, 41.2e6, .006),
        (date(2026, 4, 27), {"Bifidobacterium": 9, "Faecalibacterium": 1.7, "Roseburia": 1.8,
                             "Anaerostipes": 1.6, "Bacteroides": .75},
         {"butyrate_kinase": 1.5, "butyrate_cotransferase": 2.3, "beta_glucuronidase": .8}, 38.9e6, .004),
        (date(2026, 5, 26), {"Bifidobacterium": 1.5, "Faecalibacterium": .25, "Roseburia": .2,
                             "Anaerostipes": .3, "Coprococcus": .2, "Akkermansia": .3,
                             "Enterobacter": 70, "Escherichia": 12, "Bacteroides": 1.4},
         {"butyrate_kinase": .45, "butyrate_cotransferase": .5, "urease": 4.5, "lps_lipidA": 2.6,
          "indole": 2.1}, 43.5e6, .011),
        (date(2026, 9, 8), {"Bifidobacterium": 6, "Faecalibacterium": 1.4, "Roseburia": 1.4,
                            "Anaerostipes": 1.3, "Enterobacter": 1.5, "Escherichia": 1.5},
         {"butyrate_kinase": 1.3, "butyrate_cotransferase": 1.9, "urease": 1.2}, 40.1e6, .005),
    ]
    points = []
    for i, (when, gmul, mmul, reads, human) in enumerate(stages):
        sp = {}
        for name, v in base.items():
            genus = name.split("_")[0]
            v = v * gmul.get(genus, 1.0) * rng.lognormvariate(0, .25)
            if i == 2 and genus in ("Coprococcus", "Dorea", "Lachnospira") and rng.random() < .7:
                v = 0.0
            sp[name] = v
        total = sum(sp.values())
        sp = {k: 100 * v / total for k, v in sp.items()}
        genera = {}
        for k, v in sp.items():
            genera[k.split("_")[0]] = genera.get(k.split("_")[0], 0.0) + v
        markers = {m: {"value": b * mmul.get(m, 1.0) * rng.lognormvariate(0, .12), "unit": "CPM",
                       "genes": genes} for m, (genes, b) in _DEMO_MARKERS.items()}
        points.append(Point(f"Demo_gut_{when}", when, f"DEMO{i + 1:03d}", sp, genera, markers,
                            int(reads), human, "match"))
    events = [Event(date(2026, 2, 2), "Started fibre-rich diet", "diet"),
              Event(date(2026, 5, 11), "Antibiotics, 7 days", "antibiotics")]
    return Timeline("Demo person", points, events, demo=True)
