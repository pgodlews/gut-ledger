"""Small shared helpers: logging, TSV I/O, subprocess, Docker invocation."""

from __future__ import annotations

import csv
import contextlib
import fcntl
import functools
import hashlib
import json
import logging
import os
import shlex
import subprocess
import tempfile
import threading
from pathlib import Path

from gut import config

log = logging.getLogger("gut")
_locks = threading.local()


def private_root() -> None:
    """Protect all data below GUT_ROOT, including files produced by containers."""
    config.GUT_ROOT.mkdir(parents=True, exist_ok=True, mode=0o700)
    config.GUT_ROOT.chmod(0o700)


@contextlib.contextmanager
def data_lock(name: str, shared: bool = False):
    """Process/thread reentrant advisory lock; all callers must use a lock-capable filesystem."""
    private_root()
    directory = config.GUT_ROOT / ".locks"
    directory.mkdir(mode=0o700, exist_ok=True)
    directory.chmod(0o700)
    path = directory / (name + ".lock")
    held = getattr(_locks, "held", None)
    if held is None:
        held = _locks.held = {}
    key = str(path.resolve())
    if key in held:
        if held[key] == "shared" and not shared:
            raise RuntimeError("cannot upgrade a shared data lock")
        yield
        return
    with path.open("a") as fh:
        os.chmod(path, 0o600)
        fcntl.flock(fh, fcntl.LOCK_SH if shared else fcntl.LOCK_EX)
        held[key] = "shared" if shared else "exclusive"
        try:
            yield
        finally:
            del held[key]
            fcntl.flock(fh, fcntl.LOCK_UN)


def sample_locked(fn):
    @functools.wraps(fn)
    def wrapper(sample_id, *args, **kwargs):
        from gut.samples import parse_id
        parse_id(sample_id)
        with data_lock("sample-" + sample_id):
            return fn(sample_id, *args, **kwargs)
    return wrapper


def reference_locked(shared: bool = False):
    def decorate(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            with data_lock("references", shared=shared):
                return fn(*args, **kwargs)
        return wrapper
    return decorate


def setup_logging(verbose: bool = False) -> None:
    logging.basicConfig(level=logging.DEBUG if verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Rows of a header-first TSV; `#`-prefixed lines are comments. Missing file → []."""
    if not path.exists():
        return []
    with path.open() as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", newline="", dir=path.parent, delete=False) as fh:
        tmp = Path(fh.name)
        try:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
            fh.flush()
            os.fsync(fh.fileno())
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)


def write_private(path: Path, text: str) -> None:
    """Replace `path` in one step, owner-only, so a failed write keeps the previous file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    tmp = Path(name)
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def sha256(path: Path, bufsize: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(bufsize):
            h.update(chunk)
    return h.hexdigest()


def fingerprint(paths: list[Path], settings: object) -> dict:
    """Cheap provenance for large files; content hashes for source reads are in the manifest."""
    return {"inputs": [{"path": str(p), "size": p.stat().st_size,
                         "mtime_ns": p.stat().st_mtime_ns} for p in paths], "settings": settings}


def completed(stamp: Path, inputs: dict, outputs: list[Path]) -> bool:
    try:
        return (json.loads(stamp.read_text()) == {"provenance": inputs,
                "outputs": fingerprint(outputs, None)["inputs"]}
                and all(p.is_file() and p.stat().st_size > 0 for p in outputs))
    except (OSError, ValueError):
        return False


def mark_completed(stamp: Path, inputs: dict, outputs: list[Path]) -> None:
    if not all(p.is_file() and p.stat().st_size > 0 for p in outputs):
        raise RuntimeError(f"stage did not produce all required outputs: {outputs}")
    data = {"provenance": inputs, "outputs": fingerprint(outputs, None)["inputs"]}
    with tempfile.NamedTemporaryFile(mode="w", dir=stamp.parent, delete=False) as fh:
        tmp = Path(fh.name)
        try:
            json.dump(data, fh, sort_keys=True)
            fh.flush()
            os.fsync(fh.fileno())
            tmp.replace(stamp)
        finally:
            tmp.unlink(missing_ok=True)


def require_completed(stamp: Path) -> None:
    """Reject missing, partial, or modified stage output before downstream use."""
    try:
        data = json.loads(stamp.read_text())
        provenance = data["provenance"]
        current = fingerprint([Path(i["path"]) for i in provenance["inputs"]], provenance["settings"])
        outputs = [Path(i["path"]) for i in data["outputs"]]
        if not completed(stamp, current, outputs):
            raise ValueError("changed inputs or outputs")
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise SystemExit(f"incomplete or stale stage ({stamp}); rerun it first: {e}") from e


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    log.info("$ %s", shlex.join(cmd))
    return subprocess.run(cmd, check=True, **kw)


def docker(tool: str, args: list[str], mounts: list[Path], workdir: Path | None = None,
           capture: bool = False) -> subprocess.CompletedProcess:
    """Run `args` inside the pinned image for `tool`.

    Each mount is bound at the SAME path inside the container, so every path argument
    works unchanged on both sides. A path through a symlink is bound at both its spelling and
    its real location, because arguments keep the spelling. Runs as the calling uid so outputs
    aren't root-owned."""
    image = config.IMAGES[tool]
    cmd = ["docker", "run", "--rm", "-u", f"{os.getuid()}:{os.getgid()}"]
    binds: dict[tuple[Path, Path], None] = {}
    for p in mounts:
        spelled, real = Path(p).absolute(), Path(p).resolve()
        binds[(real, real)] = None
        binds[(real, spelled)] = None
    for src, dst in binds:
        cmd += ["-v", f"{src}:{dst}"]
    if workdir:
        cmd += ["-w", str(Path(workdir).resolve())]
    cmd += [image, *args]
    return run(cmd, capture_output=capture, text=capture)
