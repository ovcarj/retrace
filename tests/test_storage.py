import numpy as np
import pytest
from pathlib import Path

from retrace.storage import save_energy_profile, load_energy_profile, verify_artifact


def _make_arrays(n=50):
    z = np.linspace(0, 8, n)
    return {
        "z_scan_nm_pos": z,
        "energy_eV_pos": np.sin(z),
        "z_scan_nm_neg": z,
        "energy_eV_neg": -np.sin(z),
    }


def test_save_and_load_round_trip(tmp_path):
    arrays = _make_arrays()
    save_energy_profile(tmp_path, arrays)
    loaded = load_energy_profile(tmp_path)
    np.testing.assert_array_almost_equal(loaded["z_scan_nm_pos"], arrays["z_scan_nm_pos"])
    np.testing.assert_array_almost_equal(loaded["energy_eV_pos"], arrays["energy_eV_pos"])
    np.testing.assert_array_almost_equal(loaded["energy_eV_neg"], arrays["energy_eV_neg"])


def test_file_named_correctly(tmp_path):
    save_energy_profile(tmp_path, _make_arrays())
    assert (tmp_path / "energy_profile.npz").exists()


def test_checksum_returned(tmp_path):
    sha = save_energy_profile(tmp_path, _make_arrays())
    assert len(sha) == 64
    assert verify_artifact(tmp_path, "energy_profile.npz", sha)


def test_checksum_detects_corruption(tmp_path):
    save_energy_profile(tmp_path, _make_arrays())
    assert not verify_artifact(tmp_path, "energy_profile.npz", "wrong" * 16)


def test_missing_file_fails_verify(tmp_path):
    assert not verify_artifact(tmp_path, "energy_profile.npz", "abc")
