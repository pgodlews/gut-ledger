# Gut Ledger in a container. Supported platform: Linux x86-64 only: the pinned biocontainers
# images the stages start (seqkit, fastp, bowtie2, samtools, MetaPhlAn, HUMAnN) are x86-64 only.
#
# The image holds Python, bcftools and the Docker CLI. It does not hold the tools or the
# reference databases: each stage starts its own pinned tool image through the host's Docker
# (compose.yaml mounts the socket), and `setup` downloads the databases into the mounted data
# directory, exactly as on a normal install.
FROM ghcr.io/astral-sh/uv:python3.12-bookworm

COPY --from=docker:27-cli /usr/local/bin/docker /usr/local/bin/docker
RUN apt-get update && apt-get install -y --no-install-recommends bcftools tabix ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
# The environment is built here, as root, and only read at run time: the container runs as
# your own user id (see compose.yaml), which could not write it and does not need to.
ENV UV_PROJECT_ENVIRONMENT=/opt/venv \
    UV_LINK_MODE=copy \
    UV_COMPILE_BYTECODE=1 \
    UV_NO_SYNC=1 \
    PATH=/opt/venv/bin:$PATH \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    HOME=/home/app
COPY pyproject.toml uv.lock ./
RUN UV_NO_SYNC=0 uv sync --frozen --no-dev
COPY . .
# A home directory any user id can use (the Docker CLI keeps its config there).
RUN mkdir -p /home/app && chmod 1777 /home/app

ENTRYPOINT ["python", "run.py"]
CMD ["--help"]
