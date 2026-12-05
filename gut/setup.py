"""One-time setup on the compute host: directories, images, databases, host index.

Sizes (approximate): MetaPhlAn vJun23 ~20 GB, HUMAnN ChocoPhlAn ~16 GB + UniRef90 DIAMOND
~20 GB + utility mapping ~2.5 GB, bowtie2 GRCh38 index ~4 GB (built in 24 min with 16 threads).
Each step is skipped when its output already exists.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

from gut import config
from gut.util import docker, log, sha256, fingerprint, completed, mark_completed, reference_locked, private_root
from gut.reference import read_trusted_sums, content_hashes, write_record, verify_record


def dirs() -> None:
    private_root()
    for d in config.ALL_DIRS:
        d.mkdir(parents=True, exist_ok=True)


def pull_images() -> None:
    from gut.util import run
    for image in config.IMAGES.values():
        run(["docker", "pull", image])


def index_files(prefix: Path) -> list[Path]:
    """Accept only a complete, non-empty small or large Bowtie2 index."""
    for ext in ("bt2", "bt2l"):
        files = [Path(f"{prefix}.{part}.{ext}") for part in ("1", "2", "3", "4", "rev.1", "rev.2")]
        if all(p.is_file() and p.stat().st_size for p in files):
            return files
    return []


@reference_locked()
def metaphlan_db() -> None:
    import tempfile

    manifest_name = os.environ.get("GUT_METAPHLAN_SHA256_FILE")
    if not manifest_name:
        raise SystemExit("set GUT_METAPHLAN_SHA256_FILE to a trusted per-file SHA256 manifest")
    manifest = Path(manifest_name)
    trusted = read_trusted_sums(manifest)
    d = config.METAPHLAN_DB_DIR
    source_digest = sha256(manifest)
    if d.exists():
        identity = verify_record(d, source_digest)
        prefix = d / config.METAPHLAN_INDEX
        outputs = index_files(prefix) + [Path(str(prefix) + ".pkl")]
        stamp = d / ".metaphlan.done.json"
        provenance = fingerprint([], {"index": config.METAPHLAN_INDEX, "image": config.IMAGES["metaphlan"],
                                      "reference": identity})
        if not index_files(prefix) or not outputs[-1].is_file() or not outputs[-1].stat().st_size:
            raise SystemExit(f"incomplete MetaPhlAn installation: {d}")
        # An interruption between the rename and the stamp leaves verified content and no
        # stamp. verify_record has just checked every file, so finish the install.
        if not stamp.exists():
            log.info("MetaPhlAn content verified; writing its missing completion record")
            mark_completed(stamp, provenance, outputs)
        elif not completed(stamp, provenance, outputs):
            raise SystemExit(f"incomplete MetaPhlAn installation: {d}")
        return
    d.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".metaphlan-", dir=d.parent) as temp:
        staging = Path(temp)
        docker("metaphlan", ["metaphlan", "--install", "--index", config.METAPHLAN_INDEX,
                             "--bowtie2db", str(staging)], mounts=[staging])
        built = index_files(staging / config.METAPHLAN_INDEX)
        meta = staging / (config.METAPHLAN_INDEX + ".pkl")
        if not built or not meta.is_file() or not meta.stat().st_size:
            raise SystemExit("MetaPhlAn installation is incomplete")
        actual = content_hashes(staging)
        # Every installer-produced file must be covered; permit extra manifest entries
        # for reference distributions that contain files not required by this installer.
        if any(trusted.get(name) != digest for name, digest in actual.items()):
            raise SystemExit("MetaPhlAn reference differs from trusted SHA256 manifest")
        # Records go in first: a crash before the rename leaves no installation to trust.
        identity = write_record(d, actual, source_digest)
        staging.rename(d)
    outputs = index_files(d / config.METAPHLAN_INDEX) + [d / meta.name]
    mark_completed(d / ".metaphlan.done.json", fingerprint([], {
        "index": config.METAPHLAN_INDEX, "image": config.IMAGES["metaphlan"],
        "reference": identity}), outputs)


_HUMANN_BASE = "https://huttenhower.sph.harvard.edu/humann_data"
# The URLs `humann_databases` itself uses in the 3.9 image (tools/humann_databases.py).
HUMANN_DBS = {
    "chocophlan": f"{_HUMANN_BASE}/chocophlan/full_chocophlan.v201901_v31.tar.gz",
    "uniref": f"{_HUMANN_BASE}/uniprot/uniref_annotated/uniref90_annotated_v201901b_full.tar.gz",
    "utility_mapping": f"{_HUMANN_BASE}/full_mapping_v201901b.tar.gz",
}


@reference_locked()
def humann_db() -> None:
    """Verify archive digests, and maintain a recursive integrity record after extraction."""
    from gut.util import run
    manifest_name = os.environ.get("GUT_HUMANN_SHA256_FILE")
    if not manifest_name:
        raise SystemExit("set GUT_HUMANN_SHA256_FILE to a trusted sha256sum-format manifest; see README")
    checksums = read_trusted_sums(Path(manifest_name))
    d = config.HUMANN_DB_DIR
    d.mkdir(parents=True, exist_ok=True)
    for sub, url in HUMANN_DBS.items():
        filename = url.rsplit("/", 1)[1]
        expected = checksums.get(filename)
        if not expected:
            raise SystemExit(f"missing trusted SHA256 for {filename}")
        dest = d / sub
        if dest.exists():
            verify_record(dest, expected)
            log.info("HUMAnN %s verified", sub)
            continue
        tarball = d / filename
        for attempt in range(1, 21):
            try:
                run(["curl", "--proto", "=https", "--proto-redir", "=https", "-fL", "-C", "-",
                     "--retry", "5", "--speed-limit", "10000", "--speed-time", "120", "-o", str(tarball), url])
                break
            except Exception as e:
                log.warning("%s download attempt %d failed: %s", sub, attempt, e)
        else:
            raise SystemExit(f"could not download {url}")
        if sha256(tarball) != expected:
            raise SystemExit(f"SHA256 mismatch for {tarball}; remove it before retrying")
        import tempfile
        import shutil
        staging = Path(tempfile.mkdtemp(prefix=f".{sub}-", dir=d))
        try:
            run(["tar", "-xzf", str(tarball), "-C", str(staging)])
            write_record(dest, content_hashes(staging), expected)
            staging.rename(dest)
        finally:
            if staging.exists():
                shutil.rmtree(staging)
        tarball.unlink()


@reference_locked()
def host_index() -> None:
    import tempfile

    idx = config.HOST_BT2_INDEX
    if not config.HOST_FASTA.exists():
        raise SystemExit(f"missing {config.HOST_FASTA} — set GENOMES_ROOT to where the GRCh38 FASTA lives")
    inputs = fingerprint([config.HOST_FASTA], {"image": config.IMAGES["bowtie2"]})
    stamp = idx.parent / ".host-index.done.json"
    existing = index_files(idx)
    if existing and completed(stamp, inputs, existing):
        log.info("host bowtie2 index present")
        return
    idx.parent.mkdir(parents=True, exist_ok=True)
    stamp.unlink(missing_ok=True)
    with tempfile.TemporaryDirectory(prefix=".host-index-", dir=idx.parent) as temp:
        staging = Path(temp)
        built_prefix = staging / idx.name
        docker("bowtie2", ["bowtie2-build", "--threads", str(config.THREADS),
                           str(config.HOST_FASTA), str(built_prefix)],
               mounts=[config.HOST_FASTA.parent, staging])
        built = index_files(built_prefix)
        if not built:
            raise SystemExit("host bowtie2 index build incomplete")
        built_ext = built[0].suffix
        other_ext = ".bt2l" if built_ext == ".bt2" else ".bt2"
        for part in ("1", "2", "3", "4", "rev.1", "rev.2"):
            Path(f"{idx}.{part}{other_ext}").unlink(missing_ok=True)
        for file in built:
            file.replace(idx.parent / file.name)
        mark_completed(stamp, inputs, index_files(idx))


def setup(images: bool = True, dbs: bool = True, index: bool = True) -> None:
    if dbs and not os.environ.get("GUT_METAPHLAN_SHA256_FILE"):
        raise SystemExit("set GUT_METAPHLAN_SHA256_FILE to a trusted per-file SHA256 manifest; see README")
    if dbs and not os.environ.get("GUT_HUMANN_SHA256_FILE"):
        raise SystemExit("set GUT_HUMANN_SHA256_FILE to a trusted sha256sum-format manifest; see README")
    dirs()
    if images:
        pull_images()
    if dbs:
        metaphlan_db()
        humann_db()
    if index:
        host_index()
