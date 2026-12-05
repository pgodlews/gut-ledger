"""The sample manifest: one row per stool sample, never per person.

Sample id is `<person>_gut_<YYYY-MM-DD>` using the COLLECTION date — the same person is
sampled repeatedly (baseline → intervention → retest), and the date is what makes two
samples comparable or not. `person` must be a Genome Ledger person id (`alex`), which
is how the host join finds the right genome. Add samples, never replace them.
"""

from __future__ import annotations

import re
import fcntl
from datetime import date
from dataclasses import dataclass
from pathlib import Path

from gut import config
from gut.util import read_tsv, write_tsv, sha256

FIELDS = ["sample_id", "person", "collected", "vendor", "vendor_id", "r1", "r2",
          "r1_sha256", "r2_sha256", "note"]

_ID_RE = re.compile(r"^(?P<person>[A-Za-z][A-Za-z0-9]*)_gut_(?P<date>\d{4}-\d{2}-\d{2})$")


@dataclass(frozen=True)
class Sample:
    sample_id: str
    person: str
    collected: str
    vendor: str
    vendor_id: str
    r1: Path
    r2: Path | None
    r1_sha256: str = ""
    r2_sha256: str = ""
    note: str = ""

    @property
    def paired(self) -> bool:
        return self.r2 is not None


def make_id(person: str, collected: str) -> str:
    sid = f"{person}_gut_{collected}"
    if not _ID_RE.match(sid):
        raise SystemExit(f"bad sample id {sid!r}: person must be alphanumeric, date YYYY-MM-DD")
    try:
        date.fromisoformat(collected)
    except ValueError:
        raise SystemExit(f"invalid collection date: {collected!r}") from None
    return sid


def parse_id(sample_id: str) -> tuple[str, str]:
    m = _ID_RE.match(sample_id)
    if not m:
        raise SystemExit(f"not a gut sample id: {sample_id!r}")
    try:
        date.fromisoformat(m["date"])
    except ValueError:
        raise SystemExit(f"invalid collection date in {sample_id!r}") from None
    return m["person"], m["date"]


def _from_row(r: dict[str, str]) -> Sample:
    return Sample(sample_id=r["sample_id"], person=r["person"], collected=r["collected"],
                  vendor=r.get("vendor", ""), vendor_id=r.get("vendor_id", ""),
                  r1=Path(r["r1"]), r2=Path(r["r2"]) if r.get("r2") else None,
                  r1_sha256=r.get("r1_sha256", ""), r2_sha256=r.get("r2_sha256", ""),
                  note=r.get("note", ""))


def load(path: Path | None = None) -> dict[str, Sample]:
    return {r["sample_id"]: _from_row(r) for r in read_tsv(path or config.SAMPLES_TSV)}


def get(sample_id: str) -> Sample:
    s = load().get(sample_id)
    if s is None:
        raise SystemExit(f"{sample_id}: not in {config.SAMPLES_TSV} — run `ingest` first")
    return s


def verify_reads(s: Sample) -> None:
    """Fail closed if registered input is absent, lacks a digest, or has changed."""
    for path, expected in ((s.r1, s.r1_sha256), (s.r2, s.r2_sha256)):
        if path is None:
            continue
        if not re.fullmatch(r"[0-9a-fA-F]{64}", expected or ""):
            raise SystemExit(f"missing or invalid registered SHA256 for {path}")
        if not path.is_file() or sha256(path) != expected.lower():
            raise SystemExit(f"registered FASTQ checksum mismatch: {path}")


def add(sample: Sample, path: Path | None = None) -> bool:
    """Append; returns False (and changes nothing) if the id already exists."""
    path = path or config.SAMPLES_TSV
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.with_suffix(path.suffix + ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        rows = read_tsv(path)
        if any(r["sample_id"] == sample.sample_id for r in rows):
            return False
        rows.append({f: str(getattr(sample, f) or "") for f in FIELDS})
        write_tsv(path, rows, FIELDS)
        return True
