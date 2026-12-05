from pathlib import Path

import pytest

from gut import host, markers, samples
from gut.util import read_tsv

PANELS = Path(__file__).resolve().parent.parent / "panels"


def test_sample_id_roundtrip():
    sid = samples.make_id("alex", "2025-03-14")
    assert sid == "alex_gut_2025-03-14"
    assert samples.parse_id(sid) == ("alex", "2025-03-14")


def test_sample_id_rejects_bad_date():
    with pytest.raises(SystemExit):
        samples.make_id("alex", "20-09-2026")


def test_manifest_add_is_append_only(tmp_path):
    s = samples.Sample("alex_gut_2025-03-14", "alex", "2025-03-14", "Example Lab", "",
                       Path("/x/r1.fq.gz"), None)
    tsv = tmp_path / "samples.tsv"
    assert samples.add(s, tsv) is True
    assert samples.add(s, tsv) is False
    loaded = samples.load(tsv)["alex_gut_2025-03-14"]
    assert loaded.r2 is None and not loaded.paired


LINK = {"link": "lactase", "gene": "LCT", "rsid": "rs4988235", "ref": "G", "alt": "A", "note": ""}


def test_genotype_het_called():
    g = host.genotype_row(LINK, ["G\tA\t0/1\t20,20"])
    assert (g.gt, g.alt_count, g.source) == ("G/A", 1, "called")


def test_genotype_absent_is_unknown():
    g = host.genotype_row(LINK, [])
    assert (g.gt, g.alt_count, g.source) == ("?", None, "unknown (no matching record)")


def test_genotype_preserves_other_allele_at_same_pos():
    g = host.genotype_row(LINK, ["G\tT\t1/1\t0,30"])
    assert (g.gt, g.alt_count, g.source) == ("T/T", 0, "called")


def test_genotype_multiallelic_picks_right_index():
    g = host.genotype_row(LINK, ["G\tT,A\t1/2\t0,10,12"])
    assert (g.gt, g.alt_count) == ("T/A", 1)


def test_missing_genotype_is_unknown():
    g = host.genotype_row(LINK, ["G\tA\t0/.\t20,0"])
    assert (g.gt, g.alt_count, g.source) == ("G/?", None, "no call")


def test_target_alt_preferred_over_another_record():
    g = host.genotype_row(LINK, ["G\tT\t0/1\t20,10", "G\tA\t0/1\t20,10"])
    assert (g.gt, g.alt_count) == ("G/A", 1)


def test_calendar_dates_checked():
    for value in ("2026-99-99", "2026-02-29"):
        with pytest.raises(SystemExit):
            samples.make_id("alex", value)
    assert samples.make_id("alex", "2024-02-29")


def test_ko_table_skips_stratified_rows(tmp_path):
    p = tmp_path / "ko.tsv"
    p.write_text("# Gene Family\tS\n"
                 "K20038: cutC\t12.5\n"
                 "K20038: cutC|g__Escherichia.s__Escherichia_coli\t12.5\n"
                 "UNGROUPED\t1000\n")
    assert markers.read_ko_cpm(p) == {"K20038": 12.5, "UNGROUPED": 1000.0}


def test_metaphlan_species_only(tmp_path):
    p = tmp_path / "mpa.tsv"
    p.write_text("#mpa_vJun23\n#clade_name\tNCBI_tax_id\trelative_abundance\n"
                 "k__Bacteria\t2\t100.0\n"
                 "k__Bacteria|p__Firmicutes|...|s__Faecalibacterium_prausnitzii\t2|1|853\t3.7\n")
    assert markers.read_metaphlan(p) == {"s__Faecalibacterium_prausnitzii": 3.7}


def test_panels_parse_and_kos_well_formed():
    for r in read_tsv(PANELS / "marker_genes.tsv"):
        if r["method"] == "ko" and r["kos"] not in ("", "-"):
            assert all(k.startswith("K") and len(k) == 6 for k in r["kos"].split(",")), r
    links = read_tsv(PANELS / "host_links.tsv")
    assert links and all(not l["chrom"].startswith("chr") for l in links)
