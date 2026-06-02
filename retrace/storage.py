from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np


def save_energy_profile(directory: Path, arrays: dict[str, np.ndarray]) -> str:
    """Save E(z) arrays for both dipole orientations to energy_profile.npz.

    Expected keys: z_scan_nm_pos, energy_eV_pos, z_scan_nm_neg, energy_eV_neg.

    Returns SHA256 of the written file.
    """
    path = directory / "energy_profile.npz"
    np.savez_compressed(path, **arrays)
    return _sha256(path)


def load_energy_profile(directory: Path) -> dict[str, np.ndarray]:
    """Load E(z) arrays from energy_profile.npz."""
    path = directory / "energy_profile.npz"
    return dict(np.load(path, allow_pickle=False))


def verify_artifact(directory: Path, filename: str, expected_sha256: str) -> bool:
    path = directory / filename
    if not path.exists():
        return False
    return _sha256(path) == expected_sha256


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()
