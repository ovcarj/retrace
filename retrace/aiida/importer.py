from __future__ import annotations

import platform
from pathlib import Path
from typing import Any


class ImportIncompleteError(Exception):
    def __init__(
        self,
        missing_fields: list[str] | None = None,
        diagnostics: list[str] | None = None,
    ):
        self.missing_fields = missing_fields or []
        self.diagnostics = diagnostics or []

    def __str__(self) -> str:
        lines = []
        if self.missing_fields:
            lines.append("  missing_fields:")
            lines.extend(f"    - {f}" for f in self.missing_fields)
        if self.diagnostics:
            lines.append("  diagnostics:")
            lines.extend(f"    - {d}" for d in self.diagnostics)
        return "\n".join(lines)


def from_electrostatic_energy_workchain(
    pk: int,
    remolecule_db: str | Path | None = None,
    remembrane_db: str | Path | None = None,
    profile: str | None = None,
) -> tuple[Any, dict]:
    """Import an InteractionRecord from a completed ElectrostaticEnergyWorkChain.

    Returns (record, arrays) where arrays is the dict for energy_profile.npz.

    remolecule_db: path to a remolecule Registry — used to enrich molecule refs with
                   remolecule UUID and scientific hash.
    remembrane_db: path to a remembrane Registry — used to enrich membrane refs with
                   remembrane UUID, scientific hash, and composition details.

    Raises ImportIncompleteError if required outputs are missing.
    """
    try:
        import aiida
        from aiida import orm
    except ImportError as exc:
        raise ImportError(
            "aiida-core is required. Install with: pip install retrace[aiida]"
        ) from exc

    try:
        from rdkit import Chem
        from rdkit.Chem import inchi as rdinchi, rdMolDescriptors
        _HAS_RDKIT = True
    except ImportError:
        _HAS_RDKIT = False

    try:
        aiida.load_profile(profile)
    except Exception:
        pass

    import numpy as np
    from retrace.record import (
        AiidaRefs, EnergyResult, InteractionRecord, InteractionResults,
        MembraneRefs, MoleculeRefs, SoftwareVersions,
    )

    EV_TO_KJMOL = 96.48533695  # CODATA 2018, matches tracy
    missing_fields: list[str] = []
    diagnostics: list[str] = []

    wc = orm.load_node(pk)
    if not hasattr(wc.outputs, "electrostatic_energy_report"):
        raise ImportIncompleteError(
            missing_fields=["electrostatic_energy_report"],
            diagnostics=["Is this an ElectrostaticEnergyWorkChain?"],
        )

    report = wc.outputs.electrostatic_energy_report.get_dict()

    # ── Molecule identification ───────────────────────────────────────────────
    params_node = wc.inputs.output_parameters
    mol_wc = _trace_to_workchain(params_node, "MoleculeChargeDistribution")
    smiles_str = None
    formal_charge = 0
    solvent_key = "vacuum"  # sensible fallback; overwritten below when traceable

    if mol_wc is not None:
        if hasattr(mol_wc.inputs, "smiles"):
            smiles_str = mol_wc.inputs.smiles.value
        protocol = mol_wc.inputs.protocol.get_dict() if hasattr(mol_wc.inputs, "protocol") else {}
        formal_charge = protocol.get("tracy", {}).get("charge", 0)

        # Find which solvent's output_parameters matches our input
        found_solvent = False
        if hasattr(mol_wc.outputs, "results"):
            for key in mol_wc.outputs.results:
                try:
                    if mol_wc.outputs.results[key].output_parameters.id == params_node.id:
                        solvent_key = key
                        found_solvent = True
                        break
                except Exception:
                    pass
        if not found_solvent:
            diagnostics.append(
                "Could not match output_parameters to a solvent in "
                "MoleculeChargeDistributionWorkChain.outputs.results; "
                f"defaulting solvent_key to '{solvent_key}'"
            )

    if smiles_str is None:
        missing_fields.append("molecule.smiles")
        diagnostics.append("Could not trace output_parameters back to MoleculeChargeDistributionWorkChain")

    # Compute InChIKey from SMILES
    inchikey = ""
    formula = ""
    if smiles_str and _HAS_RDKIT:
        mol = Chem.MolFromSmiles(smiles_str)
        if mol:
            inchi_str = rdinchi.MolToInchi(mol)
            inchikey = rdinchi.InchiToInchiKey(inchi_str)
            formula = rdMolDescriptors.CalcMolFormula(mol)
        else:
            diagnostics.append(f"RDKit could not parse SMILES: {smiles_str!r}")
    elif smiles_str and not _HAS_RDKIT:
        diagnostics.append("rdkit not installed; inchikey will be empty")

    if missing_fields:
        raise ImportIncompleteError(missing_fields=missing_fields, diagnostics=diagnostics)

    # ── Membrane identification ────────────────────────────────────────────────
    pot_profile_node = wc.inputs.potential_profile
    pot_wc = _trace_to_workchain(pot_profile_node, "ComputeMembranePotential")
    pot_wc_uuid = str(pot_wc.uuid) if pot_wc else None

    # ── Cross-reference with remolecule ───────────────────────────────────────
    remolecule_uuid = None
    remolecule_scientific_hash = None
    if remolecule_db and inchikey:
        try:
            from remolecule.registry import Registry as RemRegistry
            rem_reg = RemRegistry.open(remolecule_db)
            for rec in rem_reg.list():
                if rec.identity.inchikey == inchikey:
                    remolecule_uuid = str(rec.id)
                    remolecule_scientific_hash = rec.scientific_hash
                    break
        except Exception as exc:
            diagnostics.append(f"remolecule lookup failed: {exc}")

    # ── Cross-reference with remembrane ───────────────────────────────────────
    remembrane_uuid = None
    remembrane_scientific_hash = None
    composition_label = "unknown"
    force_field = None
    if remembrane_db and pot_wc_uuid:
        try:
            from remembrane.registry import Registry as RembraneRegistry
            rembrane_reg = RembraneRegistry.open(remembrane_db)
            for rec in rembrane_reg.list():
                if rec.aiida_refs.compute_potential_wc == pot_wc_uuid:
                    remembrane_uuid = str(rec.id)
                    remembrane_scientific_hash = rec.scientific_hash
                    comp = rec.composition
                    force_field = comp.force_field
                    # Build a human-readable label from leaflet composition
                    all_lipids: dict[str, int] = {}
                    for leaflet in (comp.upper_leaflet, comp.lower_leaflet):
                        for lip, lc in leaflet.lipids.items():
                            all_lipids[lip] = all_lipids.get(lip, 0) + lc.count
                    composition_label = " ".join(f"{k}:{v}" for k, v in sorted(all_lipids.items()))
                    break
        except Exception as exc:
            diagnostics.append(f"remembrane lookup failed: {exc}")

    if composition_label == "unknown" and pot_wc_uuid:
        composition_label = f"membrane_wc_{pot_wc.pk if pot_wc else 'unknown'}"

    # ── Assemble results from report ──────────────────────────────────────────
    def _make_energy_result(orient: str) -> EnergyResult:
        return EnergyResult(
            min_z_nm=report[f"min_z_nm_{orient}"],
            min_energy_eV=report[f"min_energy_eV_{orient}"],
            min_energy_kJmol=report[f"min_energy_eV_{orient}"] * EV_TO_KJMOL,
            max_z_nm=report[f"max_z_nm_{orient}"],
            max_energy_eV=report[f"max_energy_eV_{orient}"],
            max_energy_kJmol=report[f"max_energy_eV_{orient}"] * EV_TO_KJMOL,
            dipole_magnitude_D=report["dipole_magnitude_D"],
            dipole_direction=report["dipole_direction"],
        )

    results = InteractionResults(
        n_atoms=report["n_atoms"],
        positive_dipole=_make_energy_result("pos"),
        negative_dipole=_make_energy_result("neg"),
    )

    # ── Build record ──────────────────────────────────────────────────────────
    molecule = MoleculeRefs(
        remolecule_uuid=remolecule_uuid,
        remolecule_scientific_hash=remolecule_scientific_hash,
        inchikey=inchikey,
        smiles=smiles_str or "",
        formula=formula,
        formal_charge=formal_charge,
        solvent_key=solvent_key,
        charges_model=report.get("charges_model", "resp"),
    )

    membrane = MembraneRefs(
        remembrane_uuid=remembrane_uuid,
        remembrane_scientific_hash=remembrane_scientific_hash,
        composition_label=composition_label,
        force_field=force_field,
        potential_axis=report.get("membrane_normal_axis", "z"),
        aiida_compute_potential_wc_uuid=pot_wc_uuid,
    )

    software = _collect_software_versions()
    aiida_refs = AiidaRefs(
        profile=_current_profile_name(),
        electrostatic_energy_wc=str(wc.uuid),
    )

    protocol = wc.inputs.protocol.get_dict() if hasattr(wc.inputs, "protocol") else {}

    record = InteractionRecord(
        molecule=molecule,
        membrane=membrane,
        results=results,
        protocols=protocol,
        software=software,
        aiida_refs=aiida_refs,
    )

    # ── Build arrays ──────────────────────────────────────────────────────────
    arrays = {
        "z_scan_nm_pos": np.array(report["z_scan_nm_pos"]),
        "energy_eV_pos": np.array(report["energy_eV_pos"]),
        "z_scan_nm_neg": np.array(report["z_scan_nm_neg"]),
        "energy_eV_neg": np.array(report["energy_eV_neg"]),
    }

    return record, arrays


# ── Helpers ───────────────────────────────────────────────────────────────────

def _trace_to_workchain(node, label_fragment: str):
    """Walk up creator/caller chain to find a WorkChain whose label contains label_fragment."""
    proc = getattr(node, "creator", None)
    for _ in range(8):
        if proc is None:
            break
        if label_fragment.lower() in proc.process_label.lower():
            return proc
        proc = getattr(proc, "caller", None)
    return None


def _collect_software_versions() -> Any:
    from retrace.record import SoftwareVersions
    import importlib.metadata as meta

    def _ver(pkg: str) -> str | None:
        try:
            return meta.version(pkg)
        except meta.PackageNotFoundError:
            return None

    return SoftwareVersions(
        retrace_version=_ver("retrace") or "unknown",
        tracy_version=_ver("tracy"),
        aiida_core_version=_ver("aiida-core"),
        python_version=platform.python_version(),
    )


def _current_profile_name() -> str | None:
    try:
        from aiida.manage import get_manager
        return get_manager().get_profile().name
    except Exception:
        return None
