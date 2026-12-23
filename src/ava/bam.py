"""Dataset-agnostic BAM access helpers for tumor and normal alignments."""

from __future__ import annotations

import os
from pathlib import Path

import pysam


def _find_local_index(bam_path: Path) -> Path | None:
    """Return the path to a sibling `.bai` index for a local BAM, if present."""
    candidates = [Path(f"{bam_path}.bai")]
    if bam_path.suffix == ".bam":
        candidates.append(bam_path.with_suffix(".bai"))
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def open_bam(
    path: str | Path,
    index: str | Path | None = None,
) -> pysam.AlignmentFile:
    """Open an indexed BAM file from a local path or URL and return its handle."""
    path_str = str(path)
    is_remote = "://" in path_str
    index_str: str | None = str(index) if index is not None else None

    if (
        index_str is not None
        and "://" not in index_str
        and not Path(index_str).is_file()
    ):
        raise FileNotFoundError(f"BAM index not found: {index_str}")

    if not is_remote:
        bam_path = Path(path_str)
        if not bam_path.is_file():
            raise FileNotFoundError(f"BAM file not found: {bam_path}")
        if index_str is None:
            found = _find_local_index(bam_path)
            if found is None:
                raise FileNotFoundError(f"No .bai index found next to {bam_path}")
            index_str = str(found)

    return pysam.AlignmentFile(path_str, "rb", index_filename=index_str)


def _open_sample(
    env_bam: str,
    env_bai: str,
    path: str | Path | None,
    index: str | Path | None,
) -> pysam.AlignmentFile:
    """Open and return a sample BAM resolved from arguments or environment."""
    if path is not None:
        resolved_path: str | Path = path
        resolved_index: str | Path | None = index
    else:
        env_path = os.environ.get(env_bam)
        if not env_path:
            raise ValueError(f"Provide a BAM path or set {env_bam}")
        resolved_path = env_path
        resolved_index = index if index is not None else os.environ.get(env_bai) or None
    return open_bam(resolved_path, index=resolved_index)


def open_tumor(
    path: str | Path | None = None,
    index: str | Path | None = None,
) -> pysam.AlignmentFile:
    """Open the tumor BAM from `path` or `$TUMOR_BAM` and return its handle."""
    return _open_sample("TUMOR_BAM", "TUMOR_BAI", path, index)


def open_normal(
    path: str | Path | None = None,
    index: str | Path | None = None,
) -> pysam.AlignmentFile:
    """Open the normal BAM from `path` or `$NORMAL_BAM` and return its handle."""
    return _open_sample("NORMAL_BAM", "NORMAL_BAI", path, index)
