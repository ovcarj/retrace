# retrace

Database for electrostatic interaction energies between drug-like molecules and membrane potentials.
Links results from [remolecule](https://github.com/ovcarj/remolecule) (per-molecule RESP charges)
and [remembrane](https://github.com/ovcarj/remembrane) (membrane electrostatic potentials),
computed by [tracy](https://github.com/ovcarj/tracy)'s `ElectrostaticEnergyWorkChain`.

## Overview

`retrace` stores and cross-references E(z) profiles — the electrostatic interaction energy
of a molecule as a function of its position along the membrane normal:

```
E(z) = Σᵢ qᵢ φ(zᵢ)      [eV or kJ/mol]
```

The molecule is oriented so its dipole is parallel (or anti-parallel) to the membrane normal.
Both orientations are computed and stored. One record = one (molecule, membrane, solvent)
combination, linked to remolecule and remembrane records for full traceability.

## Requirements

- Python ≥ 3.11
- Core: no scientific dependencies
- AiiDA import (`[aiida]` extra): `aiida-core`, `rdkit`

## Installation

```bash
pip install -e "git+https://github.com/ovcarj/retrace#egg=retrace"
pip install -e "git+https://github.com/ovcarj/retrace#egg=retrace[aiida]"
```

## Usage

### Initialize a database

```bash
retrace init                          # default: ~/.retrace
retrace init --path /path/to/db
```

### Import from AiiDA

```bash
retrace import aiida --pk <ElectrostaticEnergyWorkChain_pk> \
    --remolecule ~/.remolecule \
    --remembrane ~/.remembrane
```

The `--remolecule` and `--remembrane` flags are optional but recommended — they enrich the
record with cross-references and enable stable scientific deduplication.

### Browse records

```bash
retrace list
retrace show <uuid>
retrace query --inchikey LFQSCWFLJHTTHZ-UHFFFAOYSA-N
retrace query --solvent vacuum
retrace query --membrane-uuid <remembrane_record_uuid>
```

### Verify and maintain

```bash
retrace verify <uuid>
retrace doctor --checksums
retrace rebuild-index
```

### Export

```bash
retrace export json --output records.json
retrace export csv  --output records.csv
```

## Record structure

```
~/.retrace/
  config.yaml
  index.json
  records/
    <uuid>/
      metadata.yaml           ← full InteractionRecord (YAML)
      energy_profile.npz      ← z_scan_nm_pos/neg, energy_eV_pos/neg (N=200 each)
```

`metadata.yaml` contains:
- `molecule`: InChIKey, SMILES, formula, solvent used for charges, link to remolecule
- `membrane`: composition label, force field, potential axis, link to remembrane
- `results`: min/max energy and z position for both ±dipole orientations
- `aiida_refs`: UUID of `ElectrostaticEnergyWorkChain`

## Scientific hash

Records are deduplicated by a hash over:
- Molecule identity: remolecule scientific hash (or InChIKey + formal charge as fallback)
- Membrane identity: remembrane scientific hash (or AiiDA potential WorkChain UUID as fallback)
- Solvent key (`"vacuum"`, `"water"`, …)
- Charges model (`"resp"`)

## Python API

```python
from retrace.aiida.importer import from_electrostatic_energy_workchain
from retrace.registry import Registry

record, arrays = from_electrostatic_energy_workchain(
    pk=5864,
    remolecule_db="~/.remolecule",
    remembrane_db="~/.remembrane",
)

reg = Registry.open("~/.retrace")
reg.add(record, arrays)

# Access results
print(record.molecule.smiles)                               # "CCO"
print(record.results.positive_dipole.min_energy_kJmol)     # -2.627 kJ/mol
print(record.results.positive_dipole.min_z_nm)             # 5.640 nm
```

## Testing

```bash
pytest tests/
```

Tests do not require a live AiiDA installation.

## License

MIT
