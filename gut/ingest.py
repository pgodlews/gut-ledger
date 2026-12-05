"""Register a lab's FASTQ delivery (any shotgun metagenome, single or paired): copy into incoming/<sample>/, checksum, read-only, stats.

The copy is the source of truth for everything downstream and is never modified. A stool
sample can't be re-collected for the same date, so back incoming/ up before deleting the
lab's download.
"""

from __future__ import annotations

import shutil
import stat
import tempfile
import os
from pathlib import Path

from gut import config, samples
from gut.util import docker, log, sha256, data_lock

STATS_NAME = "seqkit_stats.tsv"


def _place(src: Path, dest_dir: Path) -> Path:
    dest = dest_dir / src.name
    if dest.exists():
        if dest.stat().st_size != src.stat().st_size or sha256(dest) != sha256(src):
            raise SystemExit(f"{dest} differs from source — refusing to overwrite")
        log.info("already present: %s", dest)
    else:
        log.info("copying %s → %s", src, dest)
        with tempfile.NamedTemporaryFile(dir=dest_dir, prefix=".ingest-", delete=False) as fh:
            tmp = Path(fh.name)
        try:
            shutil.copy2(src, tmp)
            if sha256(src) != sha256(tmp):
                raise SystemExit(f"checksum mismatch copying {src}")
            # A concurrent copy must not be silently replaced.
            try:
                os.link(tmp, dest)
            except FileExistsError:
                if sha256(dest) != sha256(src):
                    raise SystemExit(f"{dest} differs from source — refusing to overwrite")
        finally:
            tmp.unlink(missing_ok=True)
    dest.chmod(stat.S_IRUSR)
    return dest


def ingest(r1: Path, r2: Path | None, person: str, collected: str, vendor: str = "",
           vendor_id: str = "", note: str = "") -> samples.Sample:
    sid = samples.make_id(person, collected)
    with data_lock("sample-" + sid):
        return _ingest(r1, r2, person, collected, vendor, vendor_id, note)


def _ingest(r1: Path, r2: Path | None, person: str, collected: str, vendor: str,
            vendor_id: str, note: str) -> samples.Sample:
    sid = samples.make_id(person, collected)
    if sid in samples.load():
        raise SystemExit(f"{sid} already ingested — samples are added, never replaced")
    for p in (r1, r2):
        if p and not p.is_file():
            raise SystemExit(f"missing FASTQ: {p}")
    if r2 and r1.name == r2.name:
        raise SystemExit("R1 and R2 must have different filenames")
    if STATS_NAME in (r1.name, r2.name if r2 else None):
        raise SystemExit(f"{STATS_NAME} is reserved for ingest's own statistics; rename the FASTQ")
    # The manifest is read line by line, so these fields must stay on one line.
    for flag, value in (("vendor", vendor), ("vendor-id", vendor_id), ("note", note)):
        if any(c in value for c in "\t\r\n"):
            raise SystemExit(f"--{flag} must be one line without tabs")

    dest_dir = config.INCOMING_DIR / sid
    dest_dir.mkdir(parents=True, exist_ok=True)
    d1 = _place(r1, dest_dir)
    d2 = _place(r2, dest_dir) if r2 else None

    s = samples.Sample(sample_id=sid, person=person, collected=collected, vendor=vendor,
                       vendor_id=vendor_id, r1=d1, r2=d2, r1_sha256=sha256(d1),
                       r2_sha256=sha256(d2) if d2 else "", note=note)
    stats(s)
    if not samples.add(s):
        raise SystemExit(f"{sid} was registered concurrently")
    log.info("ingested %s", sid)
    return s


def stats(s: samples.Sample) -> Path:
    """seqkit stats → incoming/<sample>/seqkit_stats.tsv. Compare with what the lab states."""
    out = config.INCOMING_DIR / s.sample_id / STATS_NAME
    reads = [str(s.r1)] + ([str(s.r2)] if s.r2 else [])
    res = docker("seqkit", ["seqkit", "stats", "-a", "-T", *reads],
                 mounts=[s.r1.parent] + ([s.r2.parent] if s.r2 else []), capture=True)
    out.write_text(res.stdout)
    return out
