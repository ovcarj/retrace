from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from uuid import UUID, uuid4

import yaml
from pydantic import BaseModel, Field

SCHEMA_VERSION = "0.1.0"


class MoleculeRefs(BaseModel):
    remolecule_uuid: str | None = None
    remolecule_scientific_hash: str | None = None   # used in hash computation when available
    inchikey: str
    smiles: str
    formula: str
    formal_charge: int
    solvent_key: str                                 # "vacuum" or "water" — charges used
    charges_model: str                              # "resp"


class MembraneRefs(BaseModel):
    remembrane_uuid: str | None = None
    remembrane_scientific_hash: str | None = None   # used in hash computation when available
    composition_label: str                          # e.g. "POPC:128" (human-readable fallback)
    force_field: str | None = None
    potential_axis: str = "z"
    aiida_compute_potential_wc_uuid: str | None = None


class EnergyResult(BaseModel):
    min_z_nm: float
    min_energy_eV: float
    min_energy_kJmol: float
    max_z_nm: float
    max_energy_eV: float
    max_energy_kJmol: float
    dipole_magnitude_D: float
    dipole_direction: list[float]               # unit vector, length 3


class InteractionResults(BaseModel):
    n_atoms: int
    positive_dipole: EnergyResult               # dipole ∥ +axis
    negative_dipole: EnergyResult               # dipole ∥ -axis


class SoftwareVersions(BaseModel):
    retrace_version: str
    tracy_version: str | None = None
    aiida_core_version: str | None = None
    python_version: str | None = None


class AiidaRefs(BaseModel):
    profile: str | None = None
    electrostatic_energy_wc: str | None = None  # UUID of ElectrostaticEnergyWorkChain


class InteractionRecord(BaseModel):
    id: UUID = Field(default_factory=uuid4)
    schema_version: str = SCHEMA_VERSION
    scientific_hash: str = ""
    created_at: datetime = Field(default_factory=lambda: datetime.now(timezone.utc))

    molecule: MoleculeRefs
    membrane: MembraneRefs
    results: InteractionResults
    protocols: dict[str, Any] = Field(default_factory=dict)
    artifacts: dict[str, str] = Field(default_factory=dict)     # filename → sha256
    software: SoftwareVersions
    aiida_refs: AiidaRefs = Field(default_factory=AiidaRefs)
    tags: list[str] = Field(default_factory=list)
    notes: str = ""

    model_config = {"arbitrary_types_allowed": True}

    def model_post_init(self, __context: Any) -> None:
        if not self.scientific_hash:
            object.__setattr__(self, "scientific_hash", self._compute_hash())

    def _compute_hash(self) -> str:
        # Prefer parent-DB hashes (stable across re-runs) over run-specific identifiers.
        mol_id = (
            self.molecule.remolecule_scientific_hash
            or f"{self.molecule.inchikey}/{self.molecule.formal_charge}"
        )
        mem_id = (
            self.membrane.remembrane_scientific_hash
            or self.membrane.aiida_compute_potential_wc_uuid
            or self.membrane.composition_label
        )
        payload = {
            "molecule_id": mol_id,
            "membrane_id": mem_id,
            "solvent_key": self.molecule.solvent_key,
            "charges_model": self.molecule.charges_model,
        }
        canonical = json.dumps(payload, sort_keys=True).encode()
        return hashlib.sha256(canonical).hexdigest()

    @classmethod
    def from_yaml(cls, path: str | Path) -> "InteractionRecord":
        data = yaml.safe_load(Path(path).read_text())
        return cls.model_validate(data)

    def to_yaml(self, path: str | Path) -> None:
        data = json.loads(self.model_dump_json())
        data["id"] = str(self.id)
        data["created_at"] = self.created_at.isoformat()
        Path(path).write_text(yaml.dump(data, default_flow_style=False, allow_unicode=True))
