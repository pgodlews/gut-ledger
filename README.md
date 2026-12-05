# Gut Ledger

Shotgun stool metagenome → species + gene functions → **joined to host genotypes** from
[Genome Ledger](https://github.com/pgodlews/genome-ledger). It takes the raw FASTQ from any
lab that sequences stool by shotgun metagenomics, re-derives everything itself with standard
open tools, and follows one person's samples over time. It is Genome Ledger's companion and
shares its look.

> ⚕️ Research use. Not a diagnosis.

![Samples-over-time page from the built-in demo](docs/demo-timeline.png)

*The screenshot is from the built-in demo: a synthetic person, not real data.*

## Try it: zero-data demo

```bash
uv run python run.py demo      # or: python3 run.py demo
```

No reads, reference databases, Docker or genomes are needed; it takes about a second.
The demo writes a self-contained data root under `demo_output/` for a made-up person with four
samples (baseline, a fibre-rich diet, a course of antibiotics, recovery): a sample manifest
with tiny synthetic FASTQ files, fastp and host-filter summaries, MetaPhlAn profiles, marker
tables, host identity results and events. Every output carries a real completion record, so
the reports and the timeline read them through the same integrity checks as real data. Open:

- `demo_output/reports/Demo/Demo_gut_timeline.html`: the samples-over-time page
- `demo_output/reports/Demo/Demo_gut_<date>.md`: one report per sample

Every page is marked **Demo only**. The upstream tools (fastp, bowtie2, MetaPhlAn, HUMAnN) are
not run by the demo; what it exercises is everything after them.

With Docker instead (Linux x86-64): `docker compose up demo`, then open http://127.0.0.1:8766/.
[docs/docker.md](docs/docker.md) covers running the whole pipeline through Docker Compose.

## What you need for real data

- **Raw shotgun reads.** Paired or single-end FASTQ, from any lab. Ask the lab for the raw
  files, not only their report. 16S amplicon data will not work: this is whole-metagenome
  profiling.
- **A compute host** (Linux x86-64) with Docker, Python 3.11 or newer and about 90 GB free:
  ~80 GB of reference databases and ~10 GB of pinned tool images. Every tool runs in a pinned
  biocontainer, so nothing else needs installing. Alternatively run everything through
  Docker Compose: [docs/docker.md](docs/docker.md).
- **Optionally, the person's genome** processed by [Genome Ledger](https://github.com/pgodlews/genome-ledger)
  (a variant-only GRCh38 VCF under its `GENOMES_ROOT`), for the host-genotype section and the
  identity check. A **genome host** with `bcftools` reads it. The compute host and the genome
  host can be the same machine; the commands below show where each step runs in case they are not.

## Why it's built this way

- **Raw reads are immutable.** `incoming/<sample>/` is a read-only, checksummed copy.
  A stool sample can't be re-collected for the same date, so back it up.
- **Host filtering runs first.** Bowtie2 vs GRCh38 filters mapped reads before profiling.
  Paired reads are retained only when both mates are unmapped. Reference-based filtering
  can miss human reads; treat all outputs as potentially sensitive.
- **One sample = one date.** Ids are `<person>_gut_<collection-date>`; `person` is a
  Genome Ledger person id. Repeat samples are added, never replaced: the point is
  baseline → intervention → retest.
- **No invented thresholds.** Markers are reported as CPM / % abundance with no
  low/normal/high label until there is a reference to compare against.
- **Stages are stdlib-only, tools run in Docker** (pinned biocontainers in
  `gut/config.py`), so the compute host needs just `docker` + `python3`.

## Layout

Code here (git). Data under `~/microbiome` (`GUT_ROOT`, never in git). Host genotypes are
read from Genome Ledger's `~/genomes` (`GENOMES_ROOT`) and never written there.

```
incoming/<sample>/   lab FASTQ (read-only) + seqkit_stats.tsv
qc/  dehost/  taxa/  function/  markers/  reports/<person>/  refs/  manifest/samples.tsv
```

| Stage | Tool | Output |
|---|---|---|
| `ingest` | seqkit | checksummed copy, manifest row |
| `qc` | fastp 1.3.6 | trimmed reads, fastp.json |
| `dehost` | bowtie2 2.5.5 vs GRCh38 | clean reads, human fraction |
| `identity` | bowtie2 + samtools mpileup vs Genome Ledger genotypes | whose DNA the human reads are |
| `taxa` | MetaPhlAn 4.1.1 (vJun23) | species profile |
| `function` | HUMAnN 3.9 (reuses the MetaPhlAn profile) | gene families, pathways, KO CPM |
| `markers` | `panels/marker_genes.tsv` + `panels/marker_uniref90.tsv` | cutC/cntA, dsrAB, bai, oxc/frc, bsh, uidA, … + key taxa |
| `report` | `panels/host_links.tsv` + bcftools | Markdown page per sample |

MetaPhlAn is pinned to 4.1.x because HUMAnN 3.9 reads the vJun23 database but not 4.2's.

### Marker genes

Gene markers are summed from HUMAnN's UniRef90 gene families, not from the KO table alone.
The 2019 `map_ko_uniref90` leaves many real clusters unmapped; *M. smithii* mcrA, for
example, has no K00399, so a KO-only methanogenesis marker reads 0 in a sample with
methanogens. Each marker therefore has two sources:

- the UniRef90 clusters the KO map assigns to its KOs, and
- clusters whose UniProt name matches its `uniref_include` pattern and not its
  `uniref_exclude` pattern. The patterns were chosen from the names actually present in
  the 2019 name map. Family-level names that would overcount are left out, such as
  "Formyl-CoA transferase" (the CaiB/BaiF family) and "Bile acid 7-dehydroxylase 1/3".

`run.py marker-panel` builds the cluster list into `panels/marker_uniref90.tsv` on the
compute host. The file is committed so it can be reviewed. It records which panel and
mapping files it was built from, and `markers` refuses a list that no longer matches them.
Rebuild it after changing the `kos` or `uniref_*` columns. `uniref_exclude` also drops KO
members: the 2019 KO map files β-galactosidase under β-glucuronidase and penicillin V
acylases under bile salt hydrolase. It is not used for tryptophanase: the K01667 cluster
TrEMBL names "tyrosine phenol-lyase" belongs to *Alistipes*, which make indole, so the
name is the likelier error and the indole value is an upper bound. The marker table shows
the KO part (with HUMAnN's KO-table value in brackets where exclusions make it differ), the
name-only part, and the genera the reads came from. Genus is as far as it goes: HUMAnN's
strata are 2019 ChocoPhlAn pangenome labels assigned to vJun23 SGBs, not species calls. Name
matches can still include misannotated clusters, so check the taxa column before trusting a value.

Two input details matter for HUMAnN. Mates keep their `/1` `/2` suffixes, because HUMAnN
keys reads by name and identical mate names make it count a pair as one read; `function`
refuses mates that share names. MetaPhlAn writes the default `rel_ab` profile, because
HUMAnN 3.9 reads the second-to-last column as abundance, and in `rel_ab_w_read_stats`
that column is coverage. HUMAnN's log is kept as `<sample>_humann.log`.

## Setup (compute host, once)

```bash
cd gut-ledger
GUT_HUMANN_SHA256_FILE=/path/to/humann.sha256 \
GUT_METAPHLAN_SHA256_FILE=/path/to/metaphlan.sha256 \
GENOMES_ROOT=~/genomes python3 run.py setup
```

`drivers/compute_host_setup.sh` runs the same detached, so a dropped ssh session does not
stop the host-index build. The GRCh38 FASTA for the host index is read from
`$GENOMES_ROOT/refs/`, where Genome Ledger keeps it.

Both files must contain independently trusted SHA256 values in `sha256sum` format.
The HUMAnN file lists each of the three archive filenames in `gut/setup.py`. The
MetaPhlAn file lists relative filenames and digests for every file the pinned installer
places in its reference directory, including all six index components and the `.pkl`.
Obtain and verify these values through an independent trusted source; this project does
not supply or assert trusted values. Missing or mismatched digests stop installation.

Verified archives are extracted into staging directories; installed files are recorded
in a local SHA256 manifest and checked again before use. The manifest and its digest
live in `.records/<name>/` beside each database folder, never inside it: HUMAnN 3.9
exits if `chocophlan/` or `uniref/` holds any file without its version tag. The record detects subsequent
changes but is not a signature and must be protected along with the data root. Existing
HUMAnN installations without the integrity record are not accepted, deleted or
silently adopted: move them aside before a verified reinstall. MetaPhlAn installs into
`refs/metaphlan/verified-vJun23`, leaving older directories untouched. Host indexes
without completion records are rebuilt. Reinstallation requires substantial extra disk
space and download/build time. `--no-dbs` skips installation but does not make old
databases valid for profiling.

## Per sample

```bash
python3 run.py ingest R1.fq.gz R2.fq.gz --person alex --collected 2025-03-14 --lab "Example Lab"  # compute host
python3 run.py all alex_gut_2025-03-14                     # compute host
uv run python run.py report --person alex                  # genome host: ~/microbiome/reports/alex/alex_host.md
python3 run.py report alex_gut_2025-03-14 --host-section alex_host.md   # compute host
```

`--lab` and `--lab-id` are optional free text recorded in the manifest. If the two hosts are
different machines, copy `alex_host.md` across between the last two steps. When the compute
host can read the VCFs itself, `all` already includes the host section and the last two steps
are not needed.

### Samples over time

```bash
python3 run.py event --person alex --date 2025-02-01 --kind diet --label "Started diet"
python3 run.py dashboard --person alex   # writes ~/microbiome/reports/alex/alex_gut_timeline.html
```

One page per person: when each sample was taken and what happened in between (events from
`manifest/events.tsv`), how far the community moved (Bray–Curtis) and its diversity
(Shannon), what changed most between the last two samples, genus composition per sample,
marker genes and key species as sparklines, and a sample table with read depth, human DNA
and the identity result. Changes under 2×, or below 0.1 % (1 CPM for markers) in both
samples, count as day-to-day variation and are not listed. A sample older than six months
is flagged as history. The page is one self-contained file (mode 0600, fonts embedded, no
network requests).

The visual layer is Genome Ledger's: `gut/theme.py` is an unmodified copy of its
`pipeline/theme.py`, and `gut/fonts/` holds the same bundled fonts (SIL Open Font License,
licence files alongside). A test compares the two theme files whenever a `genome-ledger`
checkout sits next to this repo; change the theme there and copy it here.

### Host identity check (optional)

```bash
uv run python run.py identity-sites --person alex   # genome host: ~/microbiome/reports/alex/alex_identity_sites.tsv.gz
python3 run.py identity alex_gut_2025-03-14 --sites alex_identity_sites.tsv.gz   # compute host
```

The ~1 % of stool reads the host filter removes should be the donor's own DNA. `identity`
realigns them into a private temporary directory, looks up their alleles at autosomal SNPs
where the donor or anyone in Genome Ledger's `family/family.tsv` has a variant, and
deletes them again. The donor's homozygous genotypes should be contradicted only at the
sequencing-error rate; a parent or child at roughly half the rate of an unrelated person.
That catches a swapped sample, including a swap with a relative, and gives a rough upper
bound on human DNA from someone else (using the most distant genome as the unrelated
reference). Only summary numbers are kept, in `dehost/<sample>/host_identity.json`, and the
report's QC section shows them. The site table holds the family's genotypes: it is written
mode 0600, and a copy on the compute host should be deleted after use. Reports and the
dashboard keep working after that, but they cannot revalidate the saved result, so they mark
it as not current until `identity` is rerun. `--compare` picks other genomes.

## Protecting the data

The host-only report and transfer contain sensitive genotype information. The import
checks the person name and combines it with the compute host's sample report; running `all`
again renders without the imported section, so repeat the final report command after
rerunning the pipeline. A missing record in a variant-only VCF is reported as unknown.

`GUT_ROOT` is made private (mode 0700), incoming reads are owner-read-only, and reports
are owner-readable and writable. Existing shared data roots will therefore stop being
accessible to other users. The owner must also protect copies and transfers outside this
root. Registered FASTQ checksums are verified before each sample operation; profile
references are hashed again before use. These checks can take substantial time for large
datasets. Missing read digests or altered inputs stop processing.

Operations use per-sample and shared/exclusive reference advisory locks. Use a local
filesystem with working `flock`; concurrent access across hosts or network filesystems
is unsupported unless their lock semantics have been verified. `report --partial`
allows missing stages and labels the output; a full report requires valid stages.

Stage completion records include input and output file metadata and tool settings. Outputs
without these records are not trusted: rerun `all` to regenerate QC, filtering,
profiles, markers, and the report. File size and modification time are not cryptographic
integrity checks. The paired-end filter uses a temporary SAM file containing human reads
in a private temporary directory under the sample's dehost directory; allow sufficient
disk space. It is deleted when the process exits normally or raises an exception, but
may remain after a hard kill. Delete any `.dehost-private-*` directory securely
according to your storage practices.

## Tests

```bash
uv run pytest
```

Every test uses invented data.

## Open items

- `colibactin_pks`: align reads to the pks island (GenBank AM229678); reference not fetched yet.
- `urate_degradation`: gene set not pinned from primary literature; deliberately left empty.
- Reference ranges for markers (public cohort, e.g. curatedMetagenomicData), needed before any labels.
- Strain-level tracking across samples (StrainPhlAn) for the timeline.
- Link the page from Genome Ledger's per-person dashboard.

## Licence

MIT, see [LICENSE](LICENSE). The bundled fonts keep their own licences (SIL Open Font
License, files in `gut/fonts/`).
