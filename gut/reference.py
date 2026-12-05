"""Integrity records for verified, extracted reference files.

Records are local integrity baselines, not signatures; protect the data root itself.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from gut.util import sha256

MANIFEST = ".content-manifest.json"
MARKER = ".integrity-sha256"


def record_dir(root: Path) -> Path:
    """Records live beside a reference, never inside it.

    HUMAnN refuses a database folder holding any file without its version tag in the name,
    so a record inside chocophlan/ or uniref/ stops every run.
    """
    return root.parent / ".records" / root.name


def read_trusted_sums(path: Path) -> dict[str, str]:
    result = {}
    for line in path.read_text().splitlines():
        parts = line.split(maxsplit=1)
        if len(parts) != 2 or not re.fullmatch(r"[0-9a-fA-F]{64}", parts[0]):
            raise SystemExit(f"invalid SHA256 manifest line in {path}")
        name = parts[1].lstrip("*")
        rel = Path(name)
        if rel.is_absolute() or ".." in rel.parts or not rel.parts or name in result:
            raise SystemExit(f"invalid or duplicate SHA256 manifest path: {name}")
        result[name] = parts[0].lower()
    return result


def content_hashes(root: Path, excluded: set[str] | None = None) -> dict[str, str]:
    excluded = excluded or set()
    result = {}
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        if rel in excluded:
            continue
        if p.is_symlink():
            raise SystemExit(f"reference contains symlink: {p}")
        if p.is_file():
            result[rel] = sha256(p)
    if not result:
        raise SystemExit(f"empty reference directory: {root}")
    return result


def write_record(root: Path, files: dict[str, str], source_digest: str) -> str:
    """Write the manifest and its digest marker for the reference installed at `root`."""
    records = record_dir(root)
    records.mkdir(parents=True, exist_ok=True)
    record = {"source_sha256": source_digest, "files": files}
    path = records / MANIFEST
    path.write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")
    identity = sha256(path)
    (records / MARKER).write_text(identity + "\n")
    return identity


def recorded_digests(root: Path) -> dict[str, str]:
    """Per-file SHA256 values from the integrity record. Trust them only after verify_record."""
    try:
        return dict(json.loads((record_dir(root) / MANIFEST).read_text())["files"])
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise SystemExit(f"unreadable reference record for {root}: {e}") from e


def verify_record(root: Path, expected_source: str | None = None) -> str:
    try:
        records = record_dir(root)
        record_path = records / MANIFEST
        expected = (records / MARKER).read_text().strip()
        identity = sha256(record_path)
        if expected != identity:
            raise ValueError("reference manifest digest mismatch")
        record = json.loads(record_path.read_text())
        current = content_hashes(root, {".done", ".verified-sha256", ".metaphlan.done.json"})
        if current != record["files"]:
            raise ValueError("reference files do not match recorded digests")
        if not re.fullmatch(r"[0-9a-f]{64}", record["source_sha256"]):
            raise ValueError("invalid source digest")
        if expected_source and record["source_sha256"] != expected_source:
            raise ValueError("reference source digest mismatch")
        return identity
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise SystemExit(f"unverified or altered reference at {root}: {e}") from e
