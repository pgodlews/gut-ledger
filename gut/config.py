"""Central configuration: filesystem layout, pinned tool images, reference databases.

Everything is rooted at GUT_ROOT (default ~/microbiome, override with the GUT_ROOT env
var). Code lives in git; data lives under this root and is never committed.

Host genotypes are READ from Genome Ledger's data root (GENOMES_ROOT, default
~/genomes) and never written there.
"""

from __future__ import annotations

import os
from pathlib import Path

# --- Working root (data, never in git) ---------------------------------------
GUT_ROOT = Path(os.environ.get("GUT_ROOT", Path.home() / "microbiome")).expanduser().absolute()

INCOMING_DIR = GUT_ROOT / "incoming"   # lab FASTQ as delivered, read-only
MANIFEST_DIR = GUT_ROOT / "manifest"
QC_DIR = GUT_ROOT / "qc"               # fastp-trimmed reads + json/html
DEHOST_DIR = GUT_ROOT / "dehost"       # reads with human (GRCh38) removed
TAXA_DIR = GUT_ROOT / "taxa"           # MetaPhlAn profiles
FUNCTION_DIR = GUT_ROOT / "function"   # HUMAnN gene families / pathways / KO regroup
MARKERS_DIR = GUT_ROOT / "markers"     # curated marker-gene calls
REPORTS_DIR = GUT_ROOT / "reports"
REFS_DIR = GUT_ROOT / "refs"
LOGS_DIR = GUT_ROOT / "logs"

SAMPLES_TSV = MANIFEST_DIR / "samples.tsv"

ALL_DIRS = [INCOMING_DIR, MANIFEST_DIR, QC_DIR, DEHOST_DIR, TAXA_DIR, FUNCTION_DIR,
            MARKERS_DIR, REPORTS_DIR, REFS_DIR, LOGS_DIR]

# --- Host genome (Genome Ledger's data, read-only) ----------------------------
GENOMES_ROOT = Path(os.environ.get("GENOMES_ROOT", Path.home() / "genomes")).expanduser().absolute()
# Native bwa+GATK calls. Variant-only VCF with Ensembl contig names (`1`, not `chr1`):
# a `chr`-prefixed region query silently returns nothing.
HOST_VCF = GENOMES_ROOT / "called" / "{person}.GRCh38.vcf.gz"
HOST_PGX_TSV = GENOMES_ROOT / "pgx" / "{person}" / "{person}.tsv"
HOST_PRS_MD = GENOMES_ROOT / "prs" / "{person}" / "prs_{person}.md"
# GRCh38 FASTA from Genome Ledger's refs; the bowtie2 index is built from it.
HOST_FASTA = GENOMES_ROOT / "refs" / "Homo_sapiens.GRCh38.dna.primary_assembly.fa"

# --- Tools: pinned biocontainers images ---------------------------------------
# Every heavy tool runs in Docker so the compute host needs nothing but docker + python3.
#
# MetaPhlAn is pinned to 4.1.x on purpose. HUMAnN 3.9 understands the vJun23 database
# but not 4.2's newer vJan25, so taxa are profiled once with 4.1.1/vJun23 and the profile
# is handed to HUMAnN via --taxonomic-profile rather than letting HUMAnN run whatever
# MetaPhlAn its own image bundles.
IMAGES = {
    "seqkit": "quay.io/biocontainers/seqkit:2.13.0--he881be0_0",
    "fastp": "quay.io/biocontainers/fastp:1.3.6--h43da1c4_0",
    "bowtie2": "quay.io/biocontainers/bowtie2:2.5.5--h63e9258_1",
    "samtools": "quay.io/biocontainers/samtools:1.24--h9dcdb79_1",
    "metaphlan": "quay.io/biocontainers/metaphlan:4.1.1--pyhdfd78af_0",
    "humann": "quay.io/biocontainers/humann:3.9--py312hdfd78af_0",
}

# --- Reference databases (under REFS_DIR) -------------------------------------
METAPHLAN_INDEX = "mpa_vJun23_CHOCOPhlAnSGB_202403"
METAPHLAN_DB_DIR = REFS_DIR / "metaphlan" / "verified-vJun23"
HUMANN_DB_DIR = REFS_DIR / "humann"          # chocophlan/, uniref/, utility_mapping/
HOST_BT2_INDEX = REFS_DIR / "bowtie2" / "GRCh38"
PKS_FASTA = REFS_DIR / "pks" / "pks_island.fa"   # colibactin island, see panels/marker_genes.tsv


def _threads() -> int:
    raw = os.environ.get("GUT_THREADS")
    if raw is None:
        return os.cpu_count() or 4
    try:
        n = int(raw)
    except ValueError:
        n = 0
    if n < 1:
        raise SystemExit(f"GUT_THREADS must be a positive integer, got {raw!r}")
    return n


THREADS = _threads()

PANELS_DIR = Path(__file__).resolve().parent.parent / "panels"
MARKER_GENES_TSV = PANELS_DIR / "marker_genes.tsv"
MARKER_UNIREF_TSV = PANELS_DIR / "marker_uniref90.tsv"   # built from the panel by `run.py marker-panel`
HOST_LINKS_TSV = PANELS_DIR / "host_links.tsv"


def use_root(gut_root: Path, genomes_root: Path) -> None:
    """Point every data path at other roots. The demo uses this so it never reads or writes
    real data; nothing else should need it."""
    global GUT_ROOT, INCOMING_DIR, MANIFEST_DIR, QC_DIR, DEHOST_DIR, TAXA_DIR, FUNCTION_DIR
    global MARKERS_DIR, REPORTS_DIR, REFS_DIR, LOGS_DIR, SAMPLES_TSV, ALL_DIRS
    global GENOMES_ROOT, HOST_VCF, HOST_PGX_TSV, HOST_PRS_MD, HOST_FASTA
    global METAPHLAN_DB_DIR, HUMANN_DB_DIR, HOST_BT2_INDEX, PKS_FASTA
    GUT_ROOT = gut_root.expanduser().absolute()
    INCOMING_DIR, MANIFEST_DIR, QC_DIR = GUT_ROOT / "incoming", GUT_ROOT / "manifest", GUT_ROOT / "qc"
    DEHOST_DIR, TAXA_DIR, FUNCTION_DIR = GUT_ROOT / "dehost", GUT_ROOT / "taxa", GUT_ROOT / "function"
    MARKERS_DIR, REPORTS_DIR = GUT_ROOT / "markers", GUT_ROOT / "reports"
    REFS_DIR, LOGS_DIR = GUT_ROOT / "refs", GUT_ROOT / "logs"
    SAMPLES_TSV = MANIFEST_DIR / "samples.tsv"
    ALL_DIRS = [INCOMING_DIR, MANIFEST_DIR, QC_DIR, DEHOST_DIR, TAXA_DIR, FUNCTION_DIR,
                MARKERS_DIR, REPORTS_DIR, REFS_DIR, LOGS_DIR]
    GENOMES_ROOT = genomes_root.expanduser().absolute()
    HOST_VCF = GENOMES_ROOT / "called" / "{person}.GRCh38.vcf.gz"
    HOST_PGX_TSV = GENOMES_ROOT / "pgx" / "{person}" / "{person}.tsv"
    HOST_PRS_MD = GENOMES_ROOT / "prs" / "{person}" / "prs_{person}.md"
    HOST_FASTA = GENOMES_ROOT / "refs" / "Homo_sapiens.GRCh38.dna.primary_assembly.fa"
    METAPHLAN_DB_DIR = REFS_DIR / "metaphlan" / "verified-vJun23"
    HUMANN_DB_DIR = REFS_DIR / "humann"
    HOST_BT2_INDEX = REFS_DIR / "bowtie2" / "GRCh38"
    PKS_FASTA = REFS_DIR / "pks" / "pks_island.fa"
