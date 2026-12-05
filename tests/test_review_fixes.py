"""Regressions for verified code-review findings. Invented data only."""

import gzip
import hashlib
import json
import subprocess
import sys
from datetime import date
from pathlib import Path
from types import SimpleNamespace

import pytest

from gut import config, host, identity, ingest, preprocess, profile, report, samples, setup, timeline, util
from gut.util import fingerprint, mark_completed, sha256
from test_regressions import _timeline_fixture

LINK = {"link": "lactase", "gene": "LCT", "rsid": "rs1", "ref": "G", "alt": "A", "note": ""}


def _sample(tmp_path, r2=None):
    raw = tmp_path / "raw.fq"
    raw.write_text("@a\nA\n+\nI\n")
    return samples.Sample("Person1_gut_2026-01-01", "Person1", "2026-01-01", "vendor", "", raw, r2,
                          sha256(raw), sha256(r2) if r2 else "")


def _identity_result(tmp_path, monkeypatch, rate=.01):
    monkeypatch.setattr(config, "DEHOST_DIR", tmp_path / "dehost")
    s = _sample(tmp_path)
    p = identity.identity_paths(s)
    p["dir"].mkdir(parents=True)
    sites = tmp_path / "sites.tsv.gz"
    sites.write_text("genotypes")
    p["json"].write_text(json.dumps({
        "verdict": "match", "detail": "", "sites": 10, "error_baseline": .005,
        "people": [{"person": "Person1", "mismatch_rate": rate, "hom_observations": 100},
                   {"person": "Kin", "mismatch_rate": None, "hom_observations": 0}]}))
    mark_completed(p["stamp"], fingerprint([sites], {}), [p["json"]])
    return s, sites


def test_deleting_the_site_table_does_not_stop_the_report(tmp_path, monkeypatch):
    s, sites = _identity_result(tmp_path, monkeypatch)
    assert "human reads match Person1" in report._identity_lines(s)[0]
    sites.unlink()
    assert "not shown" in report._identity_lines(s)[0]


def test_report_renders_a_missing_mismatch_rate(tmp_path, monkeypatch):
    s, _ = _identity_result(tmp_path, monkeypatch, rate=None)
    line = report._identity_lines(s)[0]
    assert "n/a of 100" in line and "Kin n/a" in line


def test_failed_host_export_keeps_the_good_table(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "REPORTS_DIR", tmp_path / "reports")
    out = tmp_path / "reports" / "Person1" / "Person1_host.md"
    out.parent.mkdir(parents=True)
    out.write_text("GOOD TABLE")
    monkeypatch.setattr(host, "genotypes", lambda p: (_ for _ in ()).throw(SystemExit("no host VCF")))
    with pytest.raises(SystemExit, match="unavailable"):
        report.render(person="Person1")
    assert out.read_text() == "GOOD TABLE"


def test_import_refuses_a_skipped_host_section(tmp_path, monkeypatch):
    s = _sample(tmp_path)
    monkeypatch.setattr(samples, "get", lambda _: s)
    for name in ("QC_DIR", "DEHOST_DIR", "MARKERS_DIR", "REPORTS_DIR"):
        monkeypatch.setattr(config, name, tmp_path / name.lower())
    skipped = tmp_path / "host.md"
    skipped.write_text("# Gut-relevant host genotypes — Person1\n\n## Host genotypes\n\n_Skipped: no VCF._\n")
    with pytest.raises(SystemExit, match="no genotypes"):
        report.render(s.sample_id, host_section=skipped, partial=True)


def test_bcftools_failure_skips_only_the_host_section(monkeypatch):
    def fail(person):
        raise subprocess.CalledProcessError(1, "bcftools")
    monkeypatch.setattr(host, "genotypes", fail)
    assert "bcftools query failed" in "".join(report._host_section("Person1"))


def test_filtered_genotype_is_not_called():
    g = host.genotype_row(LINK, ["G\tA\t1/1\t0,20\tLowQual"])
    assert (g.gt, g.alt_count, g.source) == ("A/A", None, "filtered (LowQual)")
    assert host.genotype_row(LINK, ["G\tA\t1/1\t0,20\tPASS"]).source == "called"


def _points(*species):
    return [timeline.Point(f"P_gut_2026-0{i + 1}-01", date(2026, i + 1, 1), species=s, genera={"A": 100.0})
            for i, s in enumerate(species)]


def test_vanished_species_is_not_detected_again():
    t = timeline.Timeline("P", _points({"A_a": 5.0, "B_b": 95.0}, {"A_a": 4.0, "B_b": 96.0}, {"B_b": 100.0}), [])
    page = timeline._changes(t)
    assert "No longer detected" in page and "Detected again" not in page


def test_unmeasured_marker_is_not_reported_as_gone():
    pts = _points({"A_a": 100.0}, {"A_a": 100.0})
    pts[0].markers = {"butyrate": {"value": 55.0, "unit": "CPM", "genes": "buk"}}
    page = timeline._changes(timeline.Timeline("P", pts, []))
    assert "No longer detected" not in page and "not measured in both samples" in page
    pts[1].markers = {"butyrate": {"value": 0.0, "unit": "CPM", "genes": "buk"}}
    assert "No longer detected" in timeline._changes(timeline.Timeline("P", pts, []))


def test_stale_stages_are_left_out_of_the_dashboard(tmp_path, monkeypatch):
    _timeline_fixture(tmp_path, monkeypatch)
    sid = "Person1_gut_2026-01-05"
    (config.MARKERS_DIR / sid / ".markers.done.json").unlink()
    d = config.DEHOST_DIR / sid
    d.mkdir(parents=True)
    (d / "dehost.json").write_text('{"removed_fraction": 0.9}')
    (d / "host_identity.json").write_text('{"verdict": "match"}')
    t = timeline.collect("Person1")
    assert len(t.points) == 2
    assert t.points[0].markers == {} and t.points[0].human is None and t.points[0].identity == "unverified"
    assert t.points[1].markers


def test_failed_render_keeps_the_previous_page(tmp_path, monkeypatch):
    out = tmp_path / "page.html"
    out.write_text("GOOD PAGE")
    monkeypatch.setattr(timeline, "render_html", lambda *a: (_ for _ in ()).throw(RuntimeError("failed")))
    with pytest.raises(RuntimeError):
        timeline.write(timeline.Timeline("P", _points({"A_a": 100.0}), []), out)
    assert out.read_text() == "GOOD PAGE" and [p.name for p in tmp_path.iterdir()] == ["page.html"]


def test_events_in_an_empty_file_are_kept(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "MANIFEST_DIR", tmp_path)
    timeline.events_path().write_text("")
    timeline.add_event("Person1", "2026-01-01", "Started diet", "diet")
    assert [e.label for e in timeline.read_events("Person1")] == ["Started diet"]
    with pytest.raises(SystemExit, match="one line"):
        timeline.add_event("Person1", "2026-01-02", "a\rb")


def test_dashboard_display_edge_cases():
    today = date(2026, 11, 23)
    t = timeline.Timeline("P", _points({"A_a": 100.0}), [timeline.Event(date(2027, 6, 1), "later")])
    axis = timeline._axis(t, today)
    assert "left:98.0%" in axis and "2027-06-01</span></div>" in axis
    assert "↓" not in timeline._delta(10.0, 10.0, 1.0)
    assert 'class="ch het"' in timeline._delta(1.0, 4.0, 1.0)
    assert 'href="#markers"' not in timeline._nav(t)
    bars = timeline.Timeline("P", [timeline.Point("a", today, genera={"A": 100.0}),
                                   timeline.Point("b", today, genera={"B": 100.0})], [])
    assert "width:0.000%" not in timeline._composition(bars)
    empty = timeline.Timeline("P", _points({}, {}), [])
    assert "needs species results" in timeline._tiles(empty, today)


def test_older_copri_name_is_followed():
    t = timeline.Timeline("P", _points({"Prevotella_copri": 15.0}), [])
    names = timeline._key_species(t)
    assert "Prevotella_copri" in names and "Segatella_copri" not in names


def test_ingest_rejects_multiline_fields_and_the_stats_name(tmp_path):
    fq = tmp_path / "r1.fq"
    fq.write_text("@a\nA\n+\nI\n")
    with pytest.raises(SystemExit, match="--note"):
        ingest.ingest(fq, None, "Person1", "2026-01-01", note="first\n#second")
    reserved = tmp_path / ingest.STATS_NAME
    reserved.write_text("@a\nA\n+\nI\n")
    with pytest.raises(SystemExit, match="reserved"):
        ingest.ingest(reserved, None, "Person1", "2026-01-02")


def test_qc_mounts_a_mate_in_another_folder(tmp_path, monkeypatch):
    other = tmp_path / "elsewhere"
    other.mkdir()
    r2 = other / "r2.fq"
    r2.write_text("@a\nA\n+\nI\n")
    s = _sample(tmp_path, r2)
    monkeypatch.setattr(samples, "get", lambda _: s)
    monkeypatch.setattr(config, "QC_DIR", tmp_path / "qc")
    seen = []

    def docker(tool, args, mounts, **kw):
        seen.extend(mounts)
        raise RuntimeError("stop")
    monkeypatch.setattr(preprocess, "docker", docker)
    with pytest.raises(RuntimeError):
        preprocess.qc(s.sample_id)
    assert other in seen


def test_docker_binds_a_symlinked_path_where_arguments_point(tmp_path, monkeypatch):
    real = tmp_path / "real"
    real.mkdir()
    link = tmp_path / "link"
    link.symlink_to(real)
    calls = []
    monkeypatch.setattr(util, "run", lambda cmd, **kw: calls.append(cmd))
    util.docker("fastp", ["fastp", str(link / "a.fq")], [link])
    binds = [calls[0][i + 1] for i, v in enumerate(calls[0]) if v == "-v"]
    assert f"{real.resolve()}:{link}" in binds and f"{real.resolve()}:{real.resolve()}" in binds


@pytest.mark.parametrize("value", ["abc", "0", "-1"])
def test_bad_thread_setting_is_a_clean_error(value, monkeypatch):
    monkeypatch.setenv("GUT_THREADS", value)
    with pytest.raises(SystemExit, match="GUT_THREADS"):
        config._threads()


def test_relative_roots_become_absolute():
    code = "from gut import config; print(config.GUT_ROOT.is_absolute(), config.GENOMES_ROOT.is_absolute())"
    env = {"GUT_ROOT": "data", "GENOMES_ROOT": "genomes", "PYTHONPATH": str(Path(__file__).parents[1]),
           "PYTHONDONTWRITEBYTECODE": "1"}
    assert subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True).stdout.strip() == "True True"


def test_bad_sample_date_is_a_clean_error():
    with pytest.raises(SystemExit, match="invalid collection date"):
        samples.parse_id("Person1_gut_2026-02-30")


def test_interrupted_metaphlan_install_can_be_finished(tmp_path, monkeypatch):
    idx = config.METAPHLAN_INDEX
    db = tmp_path / "verified"
    monkeypatch.setattr(config, "METAPHLAN_DB_DIR", db)
    names = [f"{idx}.{part}.bt2l" for part in ("1", "2", "3", "4", "rev.1", "rev.2")] + [f"{idx}.pkl"]
    digest = hashlib.sha256(b"trusted").hexdigest()
    manifest = tmp_path / "trusted.sha256"
    manifest.write_text("".join(f"{digest}  {n}\n" for n in names))
    monkeypatch.setenv("GUT_METAPHLAN_SHA256_FILE", str(manifest))

    def fake_docker(tool, args, **kwargs):
        stage = Path(args[args.index("--bowtie2db") + 1])
        for n in names:
            (stage / n).write_bytes(b"trusted")
    monkeypatch.setattr(setup, "docker", fake_docker)
    real_mark = setup.mark_completed
    monkeypatch.setattr(setup, "mark_completed", lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
    with pytest.raises(KeyboardInterrupt):
        setup.metaphlan_db()
    monkeypatch.setattr(setup, "mark_completed", real_mark)
    setup.metaphlan_db()
    assert (db / ".metaphlan.done.json").exists()
    setup.metaphlan_db()


def test_empty_dehosted_reads_are_a_clean_error(tmp_path):
    a, b = tmp_path / "a.gz", tmp_path / "b.gz"
    for p in (a, b):
        with gzip.open(p, "wt"):
            pass
    with pytest.raises(SystemExit, match="no reads left"):
        profile.check_mate_names([a, b])
