import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import pytest

from gut import config, ingest, markers, report, samples, setup
from gut.util import fingerprint, mark_completed, completed, require_completed, sha256


def sample(n):
    return samples.Sample(f"Person{n}_gut_2026-01-01", f"Person{n}", "2026-01-01",
                          "vendor", "", Path("/input"), None)


def test_concurrent_manifest_adds_keep_every_sample(tmp_path):
    path = tmp_path / "samples.tsv"
    with ThreadPoolExecutor(max_workers=8) as pool:
        assert all(pool.map(lambda n: samples.add(sample(n), path), range(30)))
    assert len(samples.load(path)) == 30


def test_ingest_checks_same_size_content_and_colliding_names(tmp_path, monkeypatch):
    source = tmp_path / "source"
    source.write_bytes(b"abcd")
    dest = tmp_path / "dest"
    dest.mkdir()
    (dest / source.name).write_bytes(b"wxyz")
    with pytest.raises(SystemExit, match="differs"):
        ingest._place(source, dest)
    another = tmp_path / "other" / source.name
    another.parent.mkdir()
    another.write_bytes(b"wxyz")
    monkeypatch.setattr(config, "SAMPLES_TSV", tmp_path / "samples.tsv")
    with pytest.raises(SystemExit, match="different filenames"):
        ingest.ingest(source, another, "Person", "2026-01-01")


def test_stamps_reject_changed_or_incomplete_files(tmp_path):
    src, out, stamp = (tmp_path / name for name in ("in", "out", "done"))
    src.write_text("input")
    out.write_text("output")
    provenance = fingerprint([src], {"tool": "v1"})
    assert not completed(stamp, provenance, [out])
    mark_completed(stamp, provenance, [out])
    require_completed(stamp)
    out.write_text("partial")
    with pytest.raises(SystemExit, match="stale"):
        require_completed(stamp)
    out.unlink()
    with pytest.raises(RuntimeError):
        mark_completed(stamp, provenance, [out])


def test_index_requires_every_component(tmp_path):
    prefix = tmp_path / "idx"
    for part in ("1", "2", "3", "4", "rev.1"):
        Path(f"{prefix}.{part}.bt2").write_text("x")
    assert not setup.index_files(prefix)
    Path(f"{prefix}.rev.2.bt2").write_text("x")
    assert len(setup.index_files(prefix)) == 6


def test_database_requires_independent_checksums(monkeypatch):
    monkeypatch.delenv("GUT_HUMANN_SHA256_FILE", raising=False)
    with pytest.raises(SystemExit, match="trusted"):
        setup.humann_db()


CARNITINE_PANEL = ("marker\tgenes\tkos\tmethod\tuniref_include\tuniref_exclude\twhy\n"
                   "tma_carnitine\tcntA,cntB\tK22443,K22444\tko\t"
                   "^carnitine monooxygenase (oxygenase|reductase) subunit$\tunrelated\tcarnitine → TMA\n")


def marker_fixture(tmp_path, monkeypatch):
    panel = tmp_path / "panel.tsv"
    panel.write_text(CARNITINE_PANEL)
    monkeypatch.setattr(config, "MARKER_GENES_TSV", panel)
    mapping = {markers.KO_MAP: "a" * 64, markers.NAME_MAP: "b" * 64}
    monkeypatch.setattr(markers, "recorded_digests", lambda _: mapping)
    listing = tmp_path / "uniref.tsv"
    meta = {"panel": markers.panel_key(markers.load_panel(panel)), **mapping}
    listing.write_text("# generated\n" + markers.BUILT_FROM + json.dumps(meta) + "\n"
                       "marker\tuniref90\tsource\tname\n"
                       "tma_carnitine\tUniRef90_A\tK22443\tCarnitine monooxygenase oxygenase subunit\n"
                       "tma_carnitine\tUniRef90_B\tname\tCarnitine monooxygenase reductase subunit\n")
    monkeypatch.setattr(config, "MARKER_UNIREF_TSV", listing)


def test_uniref_list_adds_name_matches_the_ko_map_misses(tmp_path, monkeypatch):
    import bz2
    import gzip
    from gut import reference
    mapping = tmp_path / "utility_mapping"
    mapping.mkdir()
    with gzip.open(mapping / markers.KO_MAP, "wt") as fh:
        fh.write("K22443\tUniRef90_A\tUniRef90_C\tUniRef90_F\nK99999\tUniRef90_Z\n")
    with bz2.open(mapping / markers.NAME_MAP, "wt") as fh:
        fh.write("UniRef90_A\tCarnitine monooxygenase oxygenase subunit\n"
                 "UniRef90_B\tCarnitine monooxygenase reductase subunit (Fragment)\n"
                 "UniRef90_C\tSomething else\n"
                 "UniRef90_D\tCarnitine monooxygenase-like family protein\n"
                 "UniRef90_E\tunrelated carnitine monooxygenase reductase subunit\n"
                 "UniRef90_F\tAn unrelated enzyme the KO map files here\n"
                 "UniRef90_Z\tCarnitine monooxygenase oxygenase subunit-like\n")
    reference.write_record(mapping, reference.content_hashes(mapping), "0" * 64)
    panel = tmp_path / "panel.tsv"
    panel.write_text(CARNITINE_PANEL)
    out = markers.build_uniref_list(mapping, tmp_path / "list.tsv", panel)
    meta, lists = markers.load_uniref_list(out)
    assert lists["tma_carnitine"] == {"UniRef90_A": "K22443,name", "UniRef90_B": "name",
                                      "UniRef90_C": "K22443"}
    markers.check_uniref_list(meta, markers.load_panel(panel), reference.recorded_digests(mapping))
    panel.write_text(CARNITINE_PANEL.replace("K22443,K22444", "K22443"))
    with pytest.raises(SystemExit, match="marker-panel"):
        markers.check_uniref_list(meta, markers.load_panel(panel), reference.recorded_digests(mapping))
    with pytest.raises(SystemExit, match="marker-panel"):
        markers.check_uniref_list(meta, markers.load_panel(), {markers.KO_MAP: "c" * 64})


def test_panel_rows_have_every_column():
    header = None
    for line in (config.PANELS_DIR / "marker_genes.tsv").read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        header = header or len(fields)
        assert len(fields) == header, line[:60]


def test_mates_with_identical_names_are_rejected(tmp_path):
    import gzip
    from gut import profile
    r1, r2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    for path, name in ((r1, "@read7"), (r2, "@read7")):
        with gzip.open(path, "wt") as fh:
            fh.write(f"{name}\nACGT\n+\nIIII\n")
    with pytest.raises(SystemExit, match="share read names"):
        profile.check_mate_names([r1, r2])
    with gzip.open(r2, "wt") as fh:
        fh.write("@read7/2\nACGT\n+\nIIII\n")
    with gzip.open(r1, "wt") as fh:
        fh.write("@read7/1\nACGT\n+\nIIII\n")
    profile.check_mate_names([r1, r2])


def test_strata_are_reported_at_genus_level():
    assert markers.taxon_label("g__Alistipes.s__Alistipes_finegoldii") == "Alistipes"
    assert markers.taxon_label("unclassified") == "unclassified"


def test_committed_uniref_list_matches_the_marker_panel():
    meta, lists = markers.load_uniref_list(config.MARKER_UNIREF_TSV)
    panel = markers.load_panel()
    assert meta["panel"] == markers.panel_key(panel), "rebuild with `run.py marker-panel`"
    for m in panel:
        if markers.name_matcher(m) or markers.panel_kos(m):
            assert lists[m["marker"]], m["marker"]


def test_marker_components_and_report_handoff(tmp_path, monkeypatch):
    base = sample(1)
    raw = tmp_path / "raw"
    raw.write_text("reads")
    s = samples.Sample(base.sample_id, base.person, base.collected, base.vendor, "", raw, None,
                       sha256(raw))
    monkeypatch.setattr(samples, "get", lambda _: s)
    monkeypatch.setattr(config, "MARKERS_DIR", tmp_path / "markers")
    monkeypatch.setattr(config, "FUNCTION_DIR", tmp_path / "function")
    monkeypatch.setattr(config, "TAXA_DIR", tmp_path / "taxa")
    monkeypatch.setattr(config, "QC_DIR", tmp_path / "qc")
    monkeypatch.setattr(config, "DEHOST_DIR", tmp_path / "dehost")
    monkeypatch.setattr(config, "REPORTS_DIR", tmp_path / "reports")
    marker_fixture(tmp_path, monkeypatch)
    ko = tmp_path / "function" / s.sample_id / f"{s.sample_id}_ko_cpm.tsv"
    ko.parent.mkdir(parents=True)
    # The KO table also holds members the panel excludes, so it can exceed what is counted.
    ko.write_text("# Gene Family\tS\nK22443\t5\nK22444\t3\n")
    # Denominator 1e6 RPK, so CPM == RPK: A (KO member) 4, B (name match only) 6.
    (ko.parent / f"{s.sample_id}_genefamilies.tsv").write_text(
        "# Gene Family\tS\nUNMAPPED\t999990\nUniRef90_A\t4\nUniRef90_A|g__Ex.s__Example_one\t3\n"
        "UniRef90_A|unclassified\t1\nUniRef90_B\t6\nUniRef90_B|g__Ex.s__Example_one\t6\n")
    mark_completed(ko.parent / ".function.done.json", fingerprint([], {}), [ko])
    mpa = tmp_path / "taxa" / s.sample_id / "metaphlan.tsv"
    mpa.parent.mkdir(parents=True)
    mpa.write_text("#clade_name\n")
    mark_completed(mpa.parent / ".taxa.done.json", fingerprint([], {}), [mpa])
    monkeypatch.setattr(markers, "validate_profile_references", lambda _: None)
    monkeypatch.setattr(report, "validate_profile_references", lambda _: None)
    result = markers.call(s.sample_id).read_text()
    assert "K22443=4.00 (KO table 5.00), K22444=0.00 (KO table 3.00)" in result
    assert "\t10.00\tCPM (UniRef90 sum)\t" in result
    assert "name-only clusters=6.00; 2/2 clusters detected" in result
    assert "Ex 90%; unclassified 10%" in result
    assert "gene abundances; not pathway activity" in result
    host = tmp_path / "host.md"
    host.write_text(f"# Gut-relevant host genotypes — {s.person}\n\n## Host genotypes\n\nTest genotype\n")
    output = report.render(s.sample_id, host_section=host, partial=True).read_text()
    assert "Test genotype" in output
    assert "K22443=4.00 (KO table 5.00)" in output
    host.write_text("# Gut-relevant host genotypes — SomeoneElse\n\n## Host genotypes\n")
    with pytest.raises(SystemExit, match="does not match"):
        report.render(s.sample_id, host_section=host, partial=True)


def test_failed_qc_is_not_reused(tmp_path, monkeypatch):
    from gut import preprocess
    s = sample(1)
    raw = tmp_path / "raw.fq.gz"
    raw.write_bytes(b"reads")
    s = samples.Sample(s.sample_id, s.person, s.collected, s.vendor, "", raw, None, sha256(raw))
    monkeypatch.setattr(samples, "get", lambda _: s)
    monkeypatch.setattr(config, "QC_DIR", tmp_path / "qc")
    calls = []

    def docker(tool, args, **kwargs):
        calls.append(tool)
        p = preprocess.qc_paths(s)
        p["json"].write_text('{}')
        if len(calls) == 1:
            raise RuntimeError("interrupted")
        p["r1"].write_bytes(b"reads")
        p["html"].write_text("report")
        return SimpleNamespace()

    monkeypatch.setattr(preprocess, "docker", docker)
    with pytest.raises(RuntimeError, match="interrupted"):
        preprocess.qc(s.sample_id)
    preprocess.qc(s.sample_id)
    preprocess.qc(s.sample_id)
    assert calls == ["fastp", "fastp"]


def test_dehost_filters_both_mates_and_reports_counts(tmp_path, monkeypatch):
    from gut import preprocess
    base = sample(1)
    r1, r2 = tmp_path / "r1", tmp_path / "r2"
    r1.write_text("r1")
    r2.write_text("r2")
    s = samples.Sample(base.sample_id, base.person, base.collected, base.vendor, "", r1, r2,
                       sha256(r1), sha256(r2))
    monkeypatch.setattr(samples, "get", lambda _: s)
    monkeypatch.setattr(config, "QC_DIR", tmp_path / "qc")
    monkeypatch.setattr(config, "DEHOST_DIR", tmp_path / "dehost")
    idx = tmp_path / "idx"
    monkeypatch.setattr(config, "HOST_BT2_INDEX", idx)
    for part in ("1", "2", "3", "4", "rev.1", "rev.2"):
        Path(f"{idx}.{part}.bt2").write_text("index")
    mark_completed(idx.parent / ".host-index.done.json", fingerprint([], {}), setup.index_files(idx))
    q = preprocess.qc_paths(s)
    q["dir"].mkdir(parents=True)
    for path in (q["r1"], q["r2"]):
        path.write_text("reads")
    q["json"].write_text(json.dumps({"summary": {"after_filtering": {"total_reads": 10}}}))
    mark_completed(q["dir"] / ".qc.done.json", fingerprint([], {}), [q["r1"], q["r2"], q["json"]])
    commands = []

    def docker(tool, args, **kwargs):
        commands.append((tool, args))
        if tool == "bowtie2":
            Path(args[args.index("-S") + 1]).write_text("sam")
            return SimpleNamespace(stderr="40.00% overall alignment rate\n")
        if "view" in args:
            return SimpleNamespace(stdout="6\n")
        for flag in ("-1", "-2"):
            Path(args[args.index(flag) + 1]).write_text("output")
        return SimpleNamespace()

    monkeypatch.setattr(preprocess, "docker", docker)
    result = preprocess.dehost(s.sample_id)
    assert json.loads(result["summary"].read_text())["removed_fraction"] == .4
    assert all("12" in args and "2304" in args for tool, args in commands if tool == "samtools")
    assert not list(result["dir"].glob(".dehost-private-*"))
    preprocess.dehost(s.sample_id)
    assert len(commands) == 3


def test_registered_read_must_match_even_with_restored_mtime(tmp_path, monkeypatch):
    import os
    from gut import preprocess
    base = sample(1)
    raw = tmp_path / "reads"
    raw.write_bytes(b"AAAA")
    s = samples.Sample(base.sample_id, base.person, base.collected, base.vendor, "", raw, None, sha256(raw))
    monkeypatch.setattr(samples, "get", lambda _: s)
    before = raw.stat()
    raw.write_bytes(b"BBBB")
    os.utime(raw, ns=(before.st_atime_ns, before.st_mtime_ns))
    with pytest.raises(SystemExit, match="checksum mismatch"):
        preprocess.qc(s.sample_id)


def test_private_root_and_incoming_file_permissions(tmp_path):
    import stat
    from gut.util import private_root
    config.GUT_ROOT.mkdir(mode=0o755)
    config.GUT_ROOT.chmod(0o755)
    private_root()
    assert stat.S_IMODE(config.GUT_ROOT.stat().st_mode) == 0o700
    source = tmp_path / "source"
    source.write_text("sensitive")
    source.chmod(0o644)
    target = config.GUT_ROOT / "incoming"
    target.mkdir()
    copied = ingest._place(source, target)
    assert stat.S_IMODE(copied.stat().st_mode) == 0o400


def test_reference_integrity_detects_changed_and_deleted_nested_files(tmp_path):
    from gut.reference import content_hashes, write_record, verify_record
    ref = tmp_path / "reference"
    (ref / "nested").mkdir(parents=True)
    file = ref / "nested" / "data"
    file.write_text("original")
    identity = write_record(ref, content_hashes(ref), "a" * 64)
    assert verify_record(ref, "a" * 64) == identity
    file.write_text("changed!")
    with pytest.raises(SystemExit, match="do not match"):
        verify_record(ref)
    file.unlink()
    with pytest.raises(SystemExit):
        verify_record(ref)


def test_reference_records_stay_outside_the_database_folder(tmp_path):
    # HUMAnN 3.9 exits when chocophlan/ or uniref/ holds a file without its version tag.
    from gut.reference import content_hashes, write_record, verify_record
    ref = tmp_path / "chocophlan"
    ref.mkdir()
    (ref / "g__Genus.s__species.centroids.v201901_v31.ffn.gz").write_text("genes")
    before = sorted(p.name for p in ref.iterdir())
    identity = write_record(ref, content_hashes(ref), "a" * 64)
    assert sorted(p.name for p in ref.iterdir()) == before
    assert verify_record(ref, "a" * 64) == identity


def test_record_left_inside_a_reference_fails_verification(tmp_path):
    from gut.reference import MANIFEST, content_hashes, record_dir, write_record, verify_record
    ref = tmp_path / "uniref"
    ref.mkdir()
    (ref / "uniref90_201901b_full.dmnd").write_text("proteins")
    write_record(ref, content_hashes(ref), "a" * 64)
    (ref / MANIFEST).write_text((record_dir(ref) / MANIFEST).read_text())
    with pytest.raises(SystemExit, match="do not match"):
        verify_record(ref)


def test_metaphlan_rejects_wrong_trusted_digests(tmp_path, monkeypatch):
    from gut import setup
    idx = config.METAPHLAN_INDEX
    db = tmp_path / "verified"
    monkeypatch.setattr(config, "METAPHLAN_DB_DIR", db)
    manifest = tmp_path / "trusted.sha256"
    filenames = [f"{idx}.{part}.bt2l" for part in ("1", "2", "3", "4", "rev.1", "rev.2")] + [f"{idx}.pkl"]
    manifest.write_text("".join(f"{'0' * 64}  {name}\n" for name in filenames))
    monkeypatch.setenv("GUT_METAPHLAN_SHA256_FILE", str(manifest))

    def fake_docker(tool, args, **kwargs):
        staging = Path(args[args.index("--bowtie2db") + 1])
        for name in filenames:
            (staging / name).write_text("not trusted")
    monkeypatch.setattr(setup, "docker", fake_docker)
    with pytest.raises(SystemExit, match="differs from trusted"):
        setup.metaphlan_db()
    assert not db.exists()


def test_overlapping_same_sample_is_serialized(tmp_path):
    import threading
    import time
    from gut.util import data_lock
    active = 0
    max_active = 0
    mutex = threading.Lock()
    barrier = threading.Barrier(2)

    def worker():
        nonlocal active, max_active
        barrier.wait()
        with data_lock("sample-Test_gut_2026-01-01"):
            with mutex:
                active += 1
                max_active = max(max_active, active)
            time.sleep(.03)
            with mutex:
                active -= 1
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(lambda _: worker(), range(2)))
    assert max_active == 1


def test_full_report_rejects_missing_qc_and_partial_reports_are_labelled(tmp_path, monkeypatch):
    base = sample(1)
    raw = tmp_path / "reads"
    raw.write_bytes(b"reads")
    s = samples.Sample(base.sample_id, base.person, base.collected, base.vendor, "", raw, None, sha256(raw))
    monkeypatch.setattr(samples, "get", lambda _: s)
    monkeypatch.setattr(config, "QC_DIR", tmp_path / "qc")
    monkeypatch.setattr(config, "DEHOST_DIR", tmp_path / "dehost")
    monkeypatch.setattr(config, "MARKERS_DIR", tmp_path / "markers")
    monkeypatch.setattr(config, "REPORTS_DIR", tmp_path / "reports")
    monkeypatch.setattr(report, "_host_section", lambda _: ["## Host genotypes", ""])
    with pytest.raises(SystemExit):
        report.render(s.sample_id)
    result = report.render(s.sample_id, partial=True)
    assert "Partial report" in result.read_text()
    assert result.stat().st_mode & 0o077 == 0


def test_metaphlan_install_is_verified_and_detects_later_change(tmp_path, monkeypatch):
    import hashlib
    from gut import setup
    idx = config.METAPHLAN_INDEX
    db = tmp_path / "verified"
    monkeypatch.setattr(config, "METAPHLAN_DB_DIR", db)
    names = [f"{idx}.{part}.bt2l" for part in ("1", "2", "3", "4", "rev.1", "rev.2")] + [f"{idx}.pkl"]
    content = b"trusted reference"
    digest = hashlib.sha256(content).hexdigest()
    manifest = tmp_path / "trusted.sha256"
    manifest.write_text("".join(f"{digest}  {name}\n" for name in names))
    monkeypatch.setenv("GUT_METAPHLAN_SHA256_FILE", str(manifest))
    calls = []
    def fake_docker(tool, args, **kwargs):
        calls.append(tool)
        stage = Path(args[args.index("--bowtie2db") + 1])
        for name in names:
            (stage / name).write_bytes(content)
    monkeypatch.setattr(setup, "docker", fake_docker)
    setup.metaphlan_db()
    setup.metaphlan_db()
    assert calls == ["metaphlan"]
    (db / names[0]).write_bytes(b"changed reference")
    with pytest.raises(SystemExit, match="do not match"):
        setup.metaphlan_db()


def test_humann_existing_marker_does_not_hide_corruption(tmp_path, monkeypatch):
    from gut.reference import content_hashes, write_record
    db = tmp_path / "humann"
    monkeypatch.setattr(config, "HUMANN_DB_DIR", db)
    checks = tmp_path / "trusted.sha256"
    checks.write_text("".join(f"{'a' * 64}  {url.rsplit('/', 1)[1]}\n" for url in setup.HUMANN_DBS.values()))
    monkeypatch.setenv("GUT_HUMANN_SHA256_FILE", str(checks))
    for name in setup.HUMANN_DBS:
        root = db / name
        root.mkdir(parents=True)
        (root / "reference").write_text("valid")
        write_record(root, content_hashes(root), "a" * 64)
    setup.humann_db()
    (db / "chocophlan" / "reference").write_text("wrong")
    with pytest.raises(SystemExit, match="do not match"):
        setup.humann_db()


def test_partial_report_rejects_unstamped_qc(tmp_path, monkeypatch):
    base = sample(1)
    raw = tmp_path / "reads"
    raw.write_bytes(b"reads")
    s = samples.Sample(base.sample_id, base.person, base.collected, base.vendor, "", raw, None, sha256(raw))
    monkeypatch.setattr(samples, "get", lambda _: s)
    monkeypatch.setattr(config, "QC_DIR", tmp_path / "qc")
    monkeypatch.setattr(config, "DEHOST_DIR", tmp_path / "dehost")
    monkeypatch.setattr(config, "MARKERS_DIR", tmp_path / "markers")
    monkeypatch.setattr(config, "REPORTS_DIR", tmp_path / "reports")
    monkeypatch.setattr(report, "_host_section", lambda _: ["## Host genotypes", ""])
    q = tmp_path / "qc" / s.sample_id / "fastp.json"
    q.parent.mkdir(parents=True)
    q.write_text("{}")
    with pytest.raises(SystemExit, match="incomplete or stale"):
        report.render(s.sample_id, partial=True)


def test_sample_lock_blocks_another_process():
    import os
    import select
    import subprocess
    import sys
    from gut.util import data_lock
    env = dict(os.environ, GUT_ROOT=str(config.GUT_ROOT))
    code = ('from gut.util import data_lock; '
            'lock=data_lock("sample-Test_gut_2026-01-01"); '
            'lock.__enter__(); print("acquired", flush=True); lock.__exit__(None,None,None)')
    with data_lock("sample-Test_gut_2026-01-01"):
        child = subprocess.Popen([sys.executable, "-c", code], env=env, stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE, text=True)
        try:
            assert not select.select([child.stdout], [], [], .3)[0]
        finally:
            pass
    out, err = child.communicate(timeout=5)
    assert child.returncode == 0, err
    assert out.strip() == "acquired"


def test_identity_sites_drop_sites_someone_cannot_be_scored():
    from gut import identity
    people = ["Donor", "Kin"]
    donor = iter([(0, 100, "A", "G", "PASS", "1/1", "Donor"),
                  (0, 200, "C", "T", "PASS", "0/1", "Donor"),
                  (0, 300, "G", "A", "PASS", "0/1", "Donor"),
                  (1, 50, "T", "C", "PASS", "0/1", "Donor")])
    kin = iter([(0, 100, "A", "G", "PASS", "0/1", "Kin"),
                (0, 200, "C", "T", "LowQual", "0/1", "Kin"),   # filtered: not a 0/0
                (0, 300, "G", "C", "PASS", "0/1", "Kin"),      # different ALT
                (0, 400, "T", "TA", "PASS", "0/1", "Kin"),     # indel
                (0, 500, "C", "A", "PASS", "0/1", "Kin")])
    got = list(identity.merge_sites([donor, kin], people))
    assert got == [(0, 100, "A", "G", "21"), (0, 500, "C", "A", "01"), (1, 50, "T", "C", "10")]


def test_pileup_bases_skip_read_marks_and_indels():
    from gut import identity
    assert identity.pileup_bases("^]A,c+2AG.$-1Tg*") == ["A", "C", "G"]


def _identity_case(reads_from):
    """Three genomes; reads carry `reads_from`'s alleles, one read per site."""
    from gut import identity
    people = ["Donor", "Kin", "Other"]
    rows, pile = [], []
    pattern = [("2", "1", "0"), ("0", "1", "2"), ("0", "0", "2"), ("2", "2", "0"), ("2", "2", "2")]
    for i in range(2000):
        doses = pattern[i % len(pattern)]
        rows.append(f"1\t{i + 1}\tA\tG\t{''.join(doses)}\n")
        d = doses[people.index(reads_from)]
        base = "G" if d == "2" or (d == "1" and i % 2) else "A"
        pile.append(f"1\t{i + 1}\tN\t1\t{base}\tI")
    result = identity.score(pile, rows, people)
    result.update(identity.verdict(result, "Donor"))
    return result


def test_identity_check_matches_the_donor_and_flags_a_swap():
    ok = _identity_case("Donor")
    assert ok["verdict"] == "match" and ok["people"][0]["person"] == "Donor"
    assert ok["people"][0]["mismatch_rate"] == 0 and ok["foreign_dna_upper_bound"] == 0
    swapped = _identity_case("Other")
    assert swapped["verdict"] == "mismatch" and "Other" in swapped["detail"]


def test_report_shows_the_identity_result(tmp_path, monkeypatch):
    from gut import identity
    monkeypatch.setattr(config, "DEHOST_DIR", tmp_path)
    s = sample(1)
    p = identity.identity_paths(s)
    assert "not checked" in report._identity_lines(s)[0]
    p["dir"].mkdir(parents=True)
    result = _identity_case("Donor")
    result["people"][0]["person"] = "Person1"
    p["json"].write_text(json.dumps(result))
    mark_completed(p["stamp"], fingerprint([], {}), [p["json"]])
    line = report._identity_lines(s)[0]
    assert "human reads match Person1" in line and "Kin" in line and "someone else's" in line


def _timeline_fixture(tmp_path, monkeypatch):
    """Two invented samples for one invented person, written as the pipeline writes them."""
    from gut.util import mark_completed as done
    for name in ("MANIFEST_DIR", "TAXA_DIR", "MARKERS_DIR", "QC_DIR", "DEHOST_DIR"):
        monkeypatch.setattr(config, name, tmp_path / name.lower())
    rows = []
    profiles = {"2026-01-05": {"Alpha_one": 60.0, "Beta_two": 39.95, "Gamma_three": 0.05},
                "2026-03-09": {"Alpha_one": 30.0, "Beta_two": 45.0, "Gamma_three": 25.0}}
    for when, species in profiles.items():
        sid = f"Person1_gut_{when}"
        rows.append(samples.Sample(sid, "Person1", when, "vendor", "", Path("/input"), None))
        d = config.TAXA_DIR / sid
        d.mkdir(parents=True)
        lines = ["#mpa_vJun23", "#clade_name\tNCBI_tax_id\trelative_abundance\tadditional_species"]
        for name, v in species.items():
            genus = name.split("_")[0]
            lines.append(f"k__Bacteria|g__{genus}\t1\t{v}\t")
            lines.append(f"k__Bacteria|g__{genus}|s__{name}\t1\t{v}\t")
        (d / "metaphlan.tsv").write_text("\n".join(lines) + "\n")
        done(d / ".taxa.done.json", fingerprint([], {}), [d / "metaphlan.tsv"])
        m = config.MARKERS_DIR / sid
        m.mkdir(parents=True)
        value = 10.0 if when < "2026-02" else 45.0
        (m / "markers.tsv").write_text("marker\tgenes\tmethod\tvalue\tunit\n"
                                       f"butyrate_kinase\tbuk\tko\t{value}\tCPM\n"
                                       "f_nucleatum\t-\ttaxon\t0.0\t%\n")
        done(m / ".markers.done.json", fingerprint([], {}), [m / "markers.tsv"])
    monkeypatch.setattr(samples, "load", lambda path=None: {r.sample_id: r for r in rows})


def test_timeline_reads_samples_and_lists_real_changes(tmp_path, monkeypatch):
    from datetime import date
    from gut import timeline
    _timeline_fixture(tmp_path, monkeypatch)
    timeline.add_event("Person1", "2026-02-01", "Changed diet", "diet")
    t = timeline.collect("Person1")
    assert [p.collected.isoformat() for p in t.points] == ["2026-01-05", "2026-03-09"]
    assert t.points[0].markers == {"butyrate_kinase": {"value": 10.0, "unit": "CPM", "genes": "buk"}}
    assert t.events[0].label == "Changed diet"
    found = {c["name"]: c for c in timeline.changes(t.points[0].species, t.points[1].species, 0.1)}
    assert found["Gamma_three"]["kind"] == "up" and found["Gamma_three"]["strong"]
    assert "Beta_two" not in found          # 1.1-fold: day-to-day noise
    assert found["Alpha_one"]["kind"] == "down" and not found["Alpha_one"]["strong"]
    page = timeline.render_html(t, today=date(2026, 11, 17))
    assert "What changed since 2026-01-05" in page and "Changed diet" in page
    assert "Gamma three" in page and "butyrate kinase" in page and "↑4.5×" in page


def test_timeline_with_one_sample_asks_for_another(tmp_path, monkeypatch):
    from datetime import date
    from gut import timeline
    _timeline_fixture(tmp_path, monkeypatch)
    t = timeline.collect("Person1")
    t.points = t.points[:1]
    page = timeline.render_html(t, today=date(2026, 11, 17))
    assert "One sample so far" in page and "needs a second sample" in page
    assert "older than six months" in page


def test_species_missing_for_one_sample_are_detected_again():
    from datetime import date
    from gut import timeline
    pts = [timeline.Point(f"P_gut_{d}", date.fromisoformat(d), species=s, genera={})
           for d, s in (("2026-01-01", {"A_a": 5.0, "B_b": 95.0}), ("2026-02-01", {"B_b": 100.0}),
                        ("2026-03-01", {"A_a": 4.0, "B_b": 96.0}))]
    page = timeline.render_html(timeline.Timeline("P", pts, []), today=date(2026, 3, 2))
    assert "Detected again after a sample without it" in page


def test_demo_timeline_renders_and_is_marked_synthetic():
    from gut import timeline
    page = timeline.render_html(timeline.demo_timeline())
    assert "Demo only" in page and page.count('class="pin"') == 4


def test_theme_matches_genome_ledger():
    """The two projects share one visual layer; keep gut/theme.py identical to Genome Ledger's."""
    other = Path(__file__).resolve().parents[2] / "genome-ledger" / "pipeline" / "theme.py"
    if not other.exists():
        pytest.skip("genome-ledger checkout not found next to this repo")
    assert (Path(__file__).resolve().parents[1] / "gut" / "theme.py").read_text() == other.read_text()


def test_demo_runs_end_to_end_through_real_checks(tmp_path, monkeypatch):
    """`run.py demo` writes stage outputs with real completion records, then renders them."""
    from gut import demo
    for name in [n for n in vars(config) if n.isupper()]:
        monkeypatch.setattr(config, name, getattr(config, name))   # restored after the test
    out = tmp_path / "demo"
    written = demo.run(out)
    assert config.GUT_ROOT == out and config.GENOMES_ROOT == out / "genomes"
    reports = [p for k, p in written.items() if k != "timeline"]
    assert len(reports) == 4
    for page in reports:
        text = page.read_text()
        assert "Demo only" in text and "Host identity: human reads match Demo" in text
        assert "| butyrate_kinase |" in text and "called (demo)" in text
    html_page = written["timeline"].read_text()
    assert "Demo only" in html_page and html_page.count('class="pin"') == 4
    assert "Antibiotics, 7 days" in html_page
    assert demo.run(out) == written                                  # rerun in place


def test_demo_refuses_a_root_with_real_samples(tmp_path, monkeypatch):
    from gut import demo
    for name in [n for n in vars(config) if n.isupper()]:
        monkeypatch.setattr(config, name, getattr(config, name))
    (tmp_path / "manifest").mkdir()
    (tmp_path / "manifest" / "samples.tsv").write_text("sample_id\n")
    with pytest.raises(SystemExit, match="did not write"):
        demo.run(tmp_path)
