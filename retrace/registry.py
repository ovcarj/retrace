from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING
from uuid import UUID

import yaml

if TYPE_CHECKING:
    from retrace.record import InteractionRecord


class DuplicateRecordError(Exception):
    pass


class RecordNotFoundError(Exception):
    pass


class Registry:
    def __init__(self, path: Path):
        self._path = Path(path).expanduser()
        self._records_dir = self._path / "records"
        self._index_path = self._path / "index.json"

    @classmethod
    def open(cls, path: str | Path) -> "Registry":
        p = Path(path).expanduser()
        if not (p / "config.yaml").exists():
            raise FileNotFoundError(
                f"{p} is not an initialized retrace database. Run 'retrace init'."
            )
        return cls(p)

    @classmethod
    def init(cls, path: str | Path) -> "Registry":
        p = Path(path).expanduser()
        p.mkdir(parents=True, exist_ok=True)
        (p / "records").mkdir(exist_ok=True)
        config = {"schema_version": "0.1.0", "backend": "directory"}
        (p / "config.yaml").write_text(yaml.dump(config))
        if not (p / "index.json").exists():
            (p / "index.json").write_text(json.dumps({}))
        return cls(p)

    def add(self, record: "InteractionRecord", arrays: dict | None = None) -> Path:
        """Store a record and its E(z) profile arrays.

        arrays: dict with keys z_scan_nm_pos, energy_eV_pos, z_scan_nm_neg, energy_eV_neg.
        """
        index = self._load_index()
        if record.scientific_hash in index.values():
            existing_id = next(k for k, v in index.items() if v == record.scientific_hash)
            raise DuplicateRecordError(
                f"Record with identical scientific content already exists: {existing_id}"
            )

        record_dir = self._records_dir / str(record.id)
        record_dir.mkdir(parents=True, exist_ok=True)
        record.to_yaml(record_dir / "metadata.yaml")

        if arrays:
            from retrace.storage import save_energy_profile
            import json as _json, yaml as _yaml
            sha = save_energy_profile(record_dir, arrays)
            data = _json.loads(record.model_dump_json())
            data["artifacts"] = {"energy_profile.npz": sha}
            data["id"] = str(record.id)
            data["created_at"] = record.created_at.isoformat()
            (record_dir / "metadata.yaml").write_text(
                _yaml.dump(data, default_flow_style=False, allow_unicode=True)
            )

        index[str(record.id)] = record.scientific_hash
        self._save_index(index)
        return record_dir

    def get(self, record_id: str | UUID) -> "InteractionRecord":
        from retrace.record import InteractionRecord
        record_dir = self._records_dir / str(record_id)
        if not record_dir.exists():
            raise RecordNotFoundError(f"No record with id {record_id}")
        return InteractionRecord.from_yaml(record_dir / "metadata.yaml")

    def record_dir(self, record_id: str | UUID) -> Path:
        return self._records_dir / str(record_id)

    def list(self) -> list["InteractionRecord"]:
        from retrace.record import InteractionRecord
        records = []
        for d in sorted(self._records_dir.iterdir()):
            if d.is_dir() and (d / "metadata.yaml").exists():
                records.append(InteractionRecord.from_yaml(d / "metadata.yaml"))
        return records

    def rebuild_index(self) -> dict:
        from retrace.record import InteractionRecord
        index: dict = {}
        if self._records_dir.exists():
            for d in sorted(self._records_dir.iterdir()):
                meta = d / "metadata.yaml"
                if d.is_dir() and meta.exists():
                    try:
                        rec = InteractionRecord.from_yaml(meta)
                        index[str(rec.id)] = rec.scientific_hash
                    except Exception as exc:
                        import warnings
                        warnings.warn(f"Skipping unreadable record at {meta}: {exc}")
        self._save_index(index)
        return index

    def _load_index(self) -> dict:
        if self._index_path.exists():
            return json.loads(self._index_path.read_text())
        return {}

    def _save_index(self, index: dict) -> None:
        self._index_path.write_text(json.dumps(index, indent=2))

