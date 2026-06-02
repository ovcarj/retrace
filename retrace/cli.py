from __future__ import annotations

import sys
from pathlib import Path

import click
import yaml

DEFAULT_DB = Path.home() / ".retrace"


@click.group()
@click.option("--db", default=str(DEFAULT_DB), show_default=True,
              help="Path to retrace database directory.")
@click.pass_context
def cli(ctx: click.Context, db: str) -> None:
    ctx.ensure_object(dict)
    ctx.obj["db"] = db


@cli.command()
@click.option("--path", default=None, help="Database path (overrides --db).")
@click.pass_context
def init(ctx: click.Context, path: str | None) -> None:
    """Initialize a new retrace database."""
    from retrace.registry import Registry
    target = path or ctx.obj["db"]
    Registry.init(target)
    click.echo(f"Initialized retrace database at {target}")


@cli.command(name="list")
@click.pass_context
def list_records(ctx: click.Context) -> None:
    """List all records in the database."""
    from retrace.registry import Registry
    reg = Registry.open(ctx.obj["db"])
    records = reg.list()
    if not records:
        click.echo("No records found.")
        return
    click.echo(f"{'ID':<38}  {'Hash':<16}  Molecule            Solvent   Membrane")
    click.echo("-" * 100)
    for rec in records:
        mol = f"{rec.molecule.formula} ({rec.molecule.smiles})"
        click.echo(f"{str(rec.id):<38}  {rec.scientific_hash[:16]}  "
                   f"{mol:<20}  {rec.molecule.solvent_key:<8}  {rec.membrane.composition_label}")


@cli.command()
@click.argument("record_id")
@click.pass_context
def show(ctx: click.Context, record_id: str) -> None:
    """Show full metadata for a record."""
    from retrace.registry import Registry, RecordNotFoundError
    reg = Registry.open(ctx.obj["db"])
    try:
        rec = reg.get(record_id)
    except RecordNotFoundError as e:
        click.echo(str(e), err=True)
        sys.exit(1)
    click.echo(yaml.dump(rec.model_dump(mode="json"), default_flow_style=False))


@cli.command()
@click.option("--inchikey", default=None)
@click.option("--smiles", default=None)
@click.option("--membrane-uuid", default=None)
@click.option("--solvent", default=None)
@click.option("--tag", multiple=True)
@click.pass_context
def query(ctx: click.Context, inchikey, smiles, membrane_uuid, solvent, tag) -> None:
    """Query records by molecule, membrane, or solvent."""
    from retrace.registry import Registry
    from retrace.query import filter_records
    reg = Registry.open(ctx.obj["db"])
    records = filter_records(
        reg.list(),
        inchikey=inchikey,
        smiles=smiles,
        membrane_uuid=membrane_uuid,
        solvent=solvent,
        tags=list(tag) or None,
    )
    if not records:
        click.echo("No matching records.")
        return
    click.echo(f"{'ID':<38}  {'Hash':<16}  Molecule            Solvent   min E (kJ/mol)")
    click.echo("-" * 100)
    for rec in records:
        mol = f"{rec.molecule.formula} ({rec.molecule.smiles})"
        best_e = min(rec.results.positive_dipole.min_energy_kJmol,
                     rec.results.negative_dipole.min_energy_kJmol)
        click.echo(f"{str(rec.id):<38}  {rec.scientific_hash[:16]}  "
                   f"{mol:<20}  {rec.molecule.solvent_key:<8}  {best_e:+.3f}")


@cli.command()
@click.argument("record_id")
@click.pass_context
def verify(ctx: click.Context, record_id: str) -> None:
    """Verify stored artifacts match recorded checksums."""
    from retrace.registry import Registry, RecordNotFoundError
    from retrace.storage import verify_artifact
    reg = Registry.open(ctx.obj["db"])
    try:
        rec = reg.get(record_id)
    except RecordNotFoundError as e:
        click.echo(str(e), err=True)
        sys.exit(1)
    d = reg.record_dir(record_id)
    errors = []
    for filename, expected_sha in rec.artifacts.items():
        if not verify_artifact(d, filename, expected_sha):
            errors.append(f"{filename}: checksum mismatch or file missing")
    if errors:
        for e in errors:
            click.echo(f"ERROR: {e}", err=True)
        sys.exit(1)
    click.echo(f"OK: {record_id}")


@cli.command(name="import")
@click.argument("source", type=click.Choice(["aiida"]))
@click.option("--pk", type=int, default=None, help="AiiDA ElectrostaticEnergyWorkChain PK.")
@click.option("--remolecule", default=None, help="Path to remolecule database (optional).")
@click.option("--remembrane", default=None, help="Path to remembrane database (optional).")
@click.pass_context
def import_record(ctx: click.Context, source: str, pk: int | None,
                  remolecule: str | None, remembrane: str | None) -> None:
    """Import a record from an AiiDA ElectrostaticEnergyWorkChain."""
    from retrace.registry import Registry, DuplicateRecordError
    reg = Registry.open(ctx.obj["db"])

    if source == "aiida":
        if pk is None:
            click.echo("ERROR: --pk required for 'aiida' source.", err=True)
            sys.exit(1)
        try:
            from retrace.aiida.importer import from_electrostatic_energy_workchain
        except ImportError:
            click.echo(
                "ERROR: AiiDA not available. Install retrace[aiida] to use this command.",
                err=True,
            )
            sys.exit(1)
        from retrace.aiida.importer import ImportIncompleteError
        try:
            rec, arrays = from_electrostatic_energy_workchain(
                pk,
                remolecule_db=remolecule,
                remembrane_db=remembrane,
            )
        except ImportIncompleteError as e:
            click.echo(f"ERROR: Import incomplete:\n{e}", err=True)
            sys.exit(1)
        try:
            record_dir = reg.add(rec, arrays)
        except DuplicateRecordError as e:
            click.echo(f"ERROR: {e}", err=True)
            sys.exit(1)
        click.echo(f"Imported record {rec.id}")
        click.echo(f"  molecule:  {rec.molecule.smiles}  ({rec.molecule.solvent_key})")
        click.echo(f"  membrane:  {rec.membrane.composition_label}")
        click.echo(f"  min E (+): {rec.results.positive_dipole.min_energy_kJmol:+.3f} kJ/mol"
                   f"  at z = {rec.results.positive_dipole.min_z_nm:.3f} nm")
        click.echo(f"  min E (-): {rec.results.negative_dipole.min_energy_kJmol:+.3f} kJ/mol"
                   f"  at z = {rec.results.negative_dipole.min_z_nm:.3f} nm")


@cli.group(name="export")
def export_group() -> None:
    """Export records."""


@export_group.command(name="json")
@click.option("--output", default=None)
@click.pass_context
def export_json(ctx: click.Context, output: str | None) -> None:
    """Export all records as JSON."""
    import json
    from retrace.registry import Registry
    reg = Registry.open(ctx.obj["db"])
    records = reg.list()
    data = [json.loads(r.model_dump_json()) for r in records]
    result = json.dumps(data, indent=2, default=str)
    if output:
        Path(output).write_text(result)
        click.echo(f"Wrote {len(records)} record(s) to {output}")
    else:
        click.echo(result)


@export_group.command(name="csv")
@click.option("--output", default=None)
@click.pass_context
def export_csv(ctx: click.Context, output: str | None) -> None:
    """Export records as CSV (one row per record)."""
    import csv, io
    from retrace.registry import Registry
    reg = Registry.open(ctx.obj["db"])
    records = reg.list()
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(["id", "inchikey", "smiles", "formula", "solvent_key", "charges_model",
                     "membrane", "min_e_pos_kJmol", "min_z_pos_nm",
                     "min_e_neg_kJmol", "min_z_neg_nm"])
    for rec in records:
        writer.writerow([
            str(rec.id),
            rec.molecule.inchikey,
            rec.molecule.smiles,
            rec.molecule.formula,
            rec.molecule.solvent_key,
            rec.molecule.charges_model,
            rec.membrane.composition_label,
            f"{rec.results.positive_dipole.min_energy_kJmol:.4f}",
            f"{rec.results.positive_dipole.min_z_nm:.4f}",
            f"{rec.results.negative_dipole.min_energy_kJmol:.4f}",
            f"{rec.results.negative_dipole.min_z_nm:.4f}",
        ])
    result = buf.getvalue()
    if output:
        Path(output).write_text(result)
        click.echo(f"Wrote {len(records)} record(s) to {output}")
    else:
        click.echo(result, nl=False)


@cli.command(name="rebuild-index")
@click.pass_context
def rebuild_index(ctx: click.Context) -> None:
    """Rebuild index.json by scanning all record directories."""
    from retrace.registry import Registry
    reg = Registry.open(ctx.obj["db"])
    old_index = reg._load_index()
    new_index = reg.rebuild_index()

    added   = {k for k in new_index if k not in old_index}
    removed = {k for k in old_index if k not in new_index}

    for k in sorted(added):
        click.echo(f"  + {k}")
    for k in sorted(removed):
        click.echo(f"  - {k}")
    if not added and not removed:
        click.echo("Index is already consistent — no changes.")
    else:
        click.echo(f"Rebuilt: {len(new_index)} record(s) indexed.")


@cli.command()
@click.option("--checksums", is_flag=True, default=False)
@click.pass_context
def doctor(ctx: click.Context, checksums: bool) -> None:
    """Check database health."""
    from retrace.registry import Registry
    reg = Registry.open(ctx.obj["db"])
    index = reg._load_index()
    issues: list[str] = []

    for rid in index:
        d = reg.record_dir(rid)
        if not d.exists():
            issues.append(f"Index entry {rid}: directory missing")
        elif not (d / "metadata.yaml").exists():
            issues.append(f"Index entry {rid}: metadata.yaml missing")

    if reg._records_dir.exists():
        for d in reg._records_dir.iterdir():
            if d.is_dir() and (d / "metadata.yaml").exists():
                if d.name not in index:
                    issues.append(f"Directory {d.name}: not in index (run rebuild-index)")

    if checksums:
        from retrace.record import InteractionRecord
        from retrace.storage import verify_artifact
        for rid in index:
            d = reg.record_dir(rid)
            if not d.exists():
                continue
            try:
                rec = InteractionRecord.from_yaml(d / "metadata.yaml")
            except Exception as e:
                issues.append(f"{rid}: metadata.yaml unreadable: {e}")
                continue
            for filename, expected_sha in rec.artifacts.items():
                if not verify_artifact(d, filename, expected_sha):
                    issues.append(f"{rid}: {filename}: checksum mismatch or missing")

    if issues:
        for issue in issues:
            click.echo(f"ISSUE: {issue}", err=True)
        click.echo(f"\n{len(issues)} issue(s) found.", err=True)
        sys.exit(1)
    else:
        n = len(index)
        extra = " (checksums verified)" if checksums else ""
        click.echo(f"Healthy: {n} record(s){extra}.")
