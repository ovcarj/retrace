from pathlib import Path
import pytest

from retrace.record import (
    InteractionRecord, MoleculeRefs, MembraneRefs,
    EnergyResult, InteractionResults, SoftwareVersions,
)

FIXTURE = Path(__file__).parent / "fixtures" / "example_record" / "metadata.yaml"

_ENERGY_RESULT = EnergyResult(
    min_z_nm=5.64, min_energy_eV=-0.027, min_energy_kJmol=-2.6,
    max_z_nm=2.29, max_energy_eV=0.027, max_energy_kJmol=2.6,
    dipole_magnitude_D=1.6, dipole_direction=[0.0, 0.0, 1.0],
)


def _make_record(**kwargs) -> InteractionRecord:
    defaults = dict(
        molecule=MoleculeRefs(
            inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            smiles="CCO", formula="C2H6O",
            formal_charge=0, solvent_key="vacuum", charges_model="resp",
        ),
        membrane=MembraneRefs(composition_label="POPC:128"),
        results=InteractionResults(
            n_atoms=9,
            positive_dipole=_ENERGY_RESULT,
            negative_dipole=_ENERGY_RESULT,
        ),
        software=SoftwareVersions(retrace_version="0.1.0"),
    )
    defaults.update(kwargs)
    return InteractionRecord(**defaults)


def test_from_yaml_round_trip():
    rec = InteractionRecord.from_yaml(FIXTURE)
    assert rec.molecule.smiles == "CCO"
    assert rec.molecule.solvent_key == "vacuum"
    assert rec.membrane.composition_label == "POPC:128"
    assert rec.results.n_atoms == 9


def test_to_yaml_round_trip(tmp_path):
    rec = InteractionRecord.from_yaml(FIXTURE)
    out = tmp_path / "metadata.yaml"
    rec.to_yaml(out)
    rec2 = InteractionRecord.from_yaml(out)
    assert rec2.scientific_hash == rec.scientific_hash
    assert rec2.molecule.inchikey == rec.molecule.inchikey


def test_scientific_hash_computed_on_creation():
    rec = _make_record()
    assert len(rec.scientific_hash) == 64


def test_scientific_hash_stable():
    rec1 = _make_record()
    rec2 = _make_record()
    assert rec1.scientific_hash == rec2.scientific_hash


def test_scientific_hash_differs_by_solvent():
    vac = _make_record()
    wat = _make_record(
        molecule=MoleculeRefs(
            inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            smiles="CCO", formula="C2H6O",
            formal_charge=0, solvent_key="water", charges_model="resp",
        )
    )
    assert vac.scientific_hash != wat.scientific_hash


def test_scientific_hash_differs_by_molecule():
    ethanol = _make_record()
    methanol = _make_record(
        molecule=MoleculeRefs(
            inchikey="OKKJLVBELUTLKV-UHFFFAOYSA-N",
            smiles="CO", formula="CH4O",
            formal_charge=0, solvent_key="vacuum", charges_model="resp",
        )
    )
    assert ethanol.scientific_hash != methanol.scientific_hash


def test_scientific_hash_differs_by_membrane():
    popc = _make_record()
    pope = _make_record(membrane=MembraneRefs(composition_label="POPE:128"))
    assert popc.scientific_hash != pope.scientific_hash


def test_scientific_hash_uses_parent_db_hashes_when_available():
    with_hashes = _make_record(
        molecule=MoleculeRefs(
            inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            smiles="CCO", formula="C2H6O",
            formal_charge=0, solvent_key="vacuum", charges_model="resp",
            remolecule_scientific_hash="abc123",
        ),
        membrane=MembraneRefs(
            composition_label="POPC:128",
            remembrane_scientific_hash="def456",
        ),
    )
    without_hashes = _make_record()
    # Hash differs because parent-DB hashes are used
    assert with_hashes.scientific_hash != without_hashes.scientific_hash


def test_preset_scientific_hash_not_recomputed():
    rec = InteractionRecord.from_yaml(FIXTURE)
    original = rec.scientific_hash
    # Re-validate should not recompute (hash was loaded from YAML)
    rec2 = InteractionRecord.model_validate(rec.model_dump())
    assert rec2.scientific_hash == original
