from pathlib import Path
import numpy as np
import pytest

from retrace.record import InteractionRecord
from retrace.registry import Registry, DuplicateRecordError, RecordNotFoundError

FIXTURE = Path(__file__).parent / "fixtures" / "example_record" / "metadata.yaml"


def test_init_creates_structure(tmp_path):
    reg = Registry.init(tmp_path / "db")
    assert (tmp_path / "db" / "config.yaml").exists()
    assert (tmp_path / "db" / "records").exists()
    assert (tmp_path / "db" / "index.json").exists()


def test_open_uninitialized_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        Registry.open(tmp_path / "nonexistent")


def test_add_and_get(tmp_path):
    reg = Registry.init(tmp_path / "db")
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)
    retrieved = reg.get(str(rec.id))
    assert retrieved.scientific_hash == rec.scientific_hash


def test_list_records(tmp_path):
    reg = Registry.init(tmp_path / "db")
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)
    assert len(reg.list()) == 1


def test_duplicate_rejected(tmp_path):
    reg = Registry.init(tmp_path / "db")
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)
    rec2 = InteractionRecord.from_yaml(FIXTURE)
    with pytest.raises(DuplicateRecordError):
        reg.add(rec2)


def test_get_nonexistent_raises(tmp_path):
    reg = Registry.init(tmp_path / "db")
    with pytest.raises(RecordNotFoundError):
        reg.get("00000000-0000-0000-0000-000000000099")


def test_record_dir_accessible(tmp_path):
    reg = Registry.init(tmp_path / "db")
    rec = InteractionRecord.from_yaml(FIXTURE)
    record_dir = reg.add(rec)
    assert record_dir.exists()
    assert (record_dir / "metadata.yaml").exists()


def test_add_with_arrays_writes_npz(tmp_path):
    reg = Registry.init(tmp_path / "db")
    rec = InteractionRecord.from_yaml(FIXTURE)
    z = np.linspace(0, 8, 200)
    arrays = {
        "z_scan_nm_pos": z,
        "energy_eV_pos": np.zeros(200),
        "z_scan_nm_neg": z,
        "energy_eV_neg": np.zeros(200),
    }
    record_dir = reg.add(rec, arrays)
    assert (record_dir / "energy_profile.npz").exists()
    rec2 = InteractionRecord.from_yaml(record_dir / "metadata.yaml")
    assert "energy_profile.npz" in rec2.artifacts


def test_rebuild_index(tmp_path):
    reg = Registry.init(tmp_path / "db")
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)
    reg._index_path.write_text("{}")
    assert reg._load_index() == {}
    new_index = reg.rebuild_index()
    assert str(rec.id) in new_index


def test_rebuild_index_ignores_stray_dirs(tmp_path):
    reg = Registry.init(tmp_path / "db")
    stray = reg._records_dir / "stray-dir"
    stray.mkdir()
    assert len(reg.rebuild_index()) == 0
