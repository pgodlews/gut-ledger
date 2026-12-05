# Running with Docker Compose

A container image with Python, bcftools and the Docker CLI, and a compose file that keeps
your data in two host directories. **Supported on Linux x86-64 only**: the pinned tool images
the stages start (fastp, bowtie2, MetaPhlAn, HUMAnN, …) are x86-64 images. On a Mac, use the
native install in the README.

## Try the demo

```bash
docker compose up demo
```

Open http://127.0.0.1:8766/ and click `Demo_gut_timeline.html`; the per-sample reports are
the `.md` files beside it. This builds the synthetic person's reports inside the container
and serves them; nothing is written to your disk and nothing else needs installing. Stop it
with Ctrl-C.

## How the pipeline uses Docker

Every stage runs its tool in a pinned image of its own (`gut/config.py`). From the
`pipeline` service those containers are started through the host's Docker socket, so they
are siblings of the pipeline container, not children. Two things follow:

- **The socket is root-equivalent on the host.** Anything that can use it can start a
  container that mounts `/`. The native install has the same property (your user is in the
  `docker` group), so the container adds no new exposure, but do not run it on a host where
  that matters.
- **Paths must be the same inside and outside.** The host's Docker resolves the tools' bind
  mounts on the host, so `GUT_DIR` and `GENOMES_DIR` are mounted at the same absolute path
  in the container as on the host, and must be absolute.

## The two directories

| Variable | Default | Holds | Treat it as |
|---|---|---|---|
| `GUT_DIR` | `$PWD/data/gut` | `incoming/` reads, stage outputs, `reports/`, `refs/` (~80 GB of databases and the host index) | The reads are irreplaceable: back them up. Never expose it. |
| `GENOMES_DIR` | `$PWD/data/genomes` | Genome Ledger's data root: `called/` VCFs, `family/family.tsv`, `refs/` with the GRCh38 FASTA | Read-only here. Sensitive. |

Both appear inside the container at the same paths, so every `run.py` command works
unchanged as long as its file arguments are under one of them.

## First-time setup

Create the directories yourself and tell Compose who you are. Docker creates a missing mount
directory as root, and the pipeline, which runs as your user, then cannot write to it:

```bash
mkdir -p data/gut data/genomes
cat > .env <<EOF
PUID=$(id -u)
PGID=$(id -g)
DOCKER_GID=$(stat -c %g /var/run/docker.sock)
GUT_DIR=$PWD/data/gut
GENOMES_DIR=$PWD/data/genomes
EOF
docker compose build pipeline
```

To keep the data elsewhere, put other absolute paths in `.env` and create those instead.
To use Genome Ledger's data, set `GENOMES_DIR` to its `GENOMES_ROOT`.

Then download the databases and build the host index (see the README's Setup section for the
two trusted SHA256 files, which must be under `GUT_DIR` so the container can read them):

```bash
docker compose run --rm \
  -e GUT_HUMANN_SHA256_FILE=$PWD/data/gut/humann.sha256 \
  -e GUT_METAPHLAN_SHA256_FILE=$PWD/data/gut/metaphlan.sha256 \
  pipeline setup
```

## Everyday use

Put the reads under `GUT_DIR` and refer to them by their full path:

```bash
docker compose run --rm pipeline ingest $PWD/data/gut/uploads/R1.fq.gz $PWD/data/gut/uploads/R2.fq.gz \
  --person alex --collected 2025-03-14
docker compose run --rm pipeline all alex_gut_2025-03-14
docker compose run --rm pipeline dashboard --person alex
```

Reports land in `GUT_DIR/reports/<person>/`. `ingest` keeps its own read-only copy in
`incoming/`, so the upload can be deleted afterwards.

## What does not work in a container

- **Apple Silicon and other non-x86-64 hosts.**
- **Rootless Docker or Podman** are untested: the socket path and the path-mapping rule
  above may differ.

## How the image is built

`Dockerfile` starts from Astral's `uv` image (Python 3.12), adds the Docker CLI and
bcftools, then the locked Python environment (the stages use only the standard library).
The tool images and databases are not baked in: the stages pull the pinned images on first
use (`setup` pulls them all) and `setup` downloads the databases into `GUT_DIR/refs`, exactly
as on a native install.
