"""Configuration files and data paths."""

import hashlib
import os
import tempfile
from contextlib import contextmanager
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = REPO_ROOT / "config"


def load(name: str) -> dict:
    """Read config/<name>.yaml."""
    with open(CONFIG_DIR / f"{name}.yaml") as f:
        return yaml.safe_load(f)


def file_hash(name: str) -> str:
    """sha256 of config/<name>.yaml, for provenance metadata."""
    return hashlib.sha256((CONFIG_DIR / f"{name}.yaml").read_bytes()).hexdigest()


def data_root() -> Path:
    """DATA_ROOT on the external drive; raises if it is not available.

    Taken from CL61_DATA_ROOT if set, otherwise from config/paths.yaml. If DATA_ROOT
    lies inside `drive_mount`, that folder must be a mounted filesystem: an empty
    mount-point folder left behind after unplugging is refused. Never falls back to
    a local folder.
    """
    paths = load("paths")
    root = Path(os.environ.get("CL61_DATA_ROOT") or paths["data_root"])
    mount = Path(paths.get("drive_mount") or "/nonexistent")
    if root.is_relative_to(mount) and not os.path.ismount(mount):
        raise RuntimeError(
            f"Data drive not available: {mount} is not mounted. "
            "Plug in and mount the CL61 drive, or set CL61_DATA_ROOT."
        )
    if not root.parent.is_dir():
        raise RuntimeError(
            f"Data drive not available: {root.parent} does not exist. "
            "Plug in and mount the CL61 drive, or set CL61_DATA_ROOT."
        )
    root.mkdir(exist_ok=True)
    return root


def site_file(site: str) -> Path:
    return CONFIG_DIR / "sites" / f"{site}.yaml"


def site_hash(site: str) -> str:
    """sha256 of config/sites/<site>.yaml ('none' if the site has no file)."""
    p = site_file(site)
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else "none"


@contextmanager
def atomic_path(final: Path):
    """Yield a temporary path in the same folder; rename it to `final` on success.

    A crash never leaves a file under the final name (exFAT has no other safe way).
    """
    final = Path(final)
    final.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(
        prefix=f".{final.name}.", suffix=".tmp", dir=final.parent
    )
    os.close(fd)
    tmp = Path(tmp)
    try:
        yield tmp
        os.replace(tmp, final)
    finally:
        tmp.unlink(missing_ok=True)
