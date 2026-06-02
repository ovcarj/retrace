from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from retrace.record import InteractionRecord


def filter_records(
    records: list["InteractionRecord"],
    inchikey: str | None = None,
    smiles: str | None = None,
    membrane_uuid: str | None = None,
    solvent: str | None = None,
    charges_model: str | None = None,
    tags: list[str] | None = None,
) -> list["InteractionRecord"]:
    out = []
    for rec in records:
        if inchikey and rec.molecule.inchikey != inchikey:
            continue
        if smiles and rec.molecule.smiles != smiles:
            continue
        if membrane_uuid and rec.membrane.remembrane_uuid != membrane_uuid:
            continue
        if solvent and rec.molecule.solvent_key != solvent:
            continue
        if charges_model and rec.molecule.charges_model != charges_model:
            continue
        if tags and not all(t in rec.tags for t in tags):
            continue
        out.append(rec)
    return out
