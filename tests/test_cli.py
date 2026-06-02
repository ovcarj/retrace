from pathlib import Path
import numpy as np
import pytest
from click.testing import CliRunner

from retrace.cli import cli

FIXTURE = Path(__file__).parent / "fixtures" / "example_record" / "metadata.yaml"


@pytest.fixture
def db(tmp_path):
    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(tmp_path / "db"), "init"])
    assert result.exit_code == 0
    return tmp_path / "db"


def test_init(tmp_path):
    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(tmp_path / "testdb"), "init"])
    assert result.exit_code == 0
    assert (tmp_path / "testdb" / "config.yaml").exists()


def test_list_empty(db):
    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "list"])
    assert result.exit_code == 0
    assert "No records" in result.output


def test_list_with_record(db):
    from retrace.record import InteractionRecord
    from retrace.registry import Registry
    reg = Registry.open(db)
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)

    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "list"])
    assert result.exit_code == 0
    assert "CCO" in result.output
    assert "vacuum" in result.output


def test_show(db):
    from retrace.record import InteractionRecord
    from retrace.registry import Registry
    reg = Registry.open(db)
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)

    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "show", str(rec.id)])
    assert result.exit_code == 0
    assert "CCO" in result.output
    assert "POPC" in result.output


def test_show_nonexistent(db):
    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "show", "00000000-0000-0000-0000-000000000000"])
    assert result.exit_code == 1


def test_query_by_inchikey(db):
    from retrace.record import InteractionRecord
    from retrace.registry import Registry
    reg = Registry.open(db)
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)

    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "query",
                                 "--inchikey", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
    assert result.exit_code == 0
    assert "CCO" in result.output


def test_query_no_match(db):
    from retrace.record import InteractionRecord
    from retrace.registry import Registry
    reg = Registry.open(db)
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)

    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "query", "--inchikey", "UNKNOWN"])
    assert result.exit_code == 0
    assert "No matching" in result.output


def test_verify_passes(db):
    from retrace.record import InteractionRecord
    from retrace.registry import Registry
    reg = Registry.open(db)
    rec = InteractionRecord.from_yaml(FIXTURE)
    z = np.linspace(0, 8, 200)
    arrays = {
        "z_scan_nm_pos": z, "energy_eV_pos": np.zeros(200),
        "z_scan_nm_neg": z, "energy_eV_neg": np.zeros(200),
    }
    reg.add(rec, arrays)

    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "verify", str(rec.id)])
    assert result.exit_code == 0
    assert "OK" in result.output


def test_rebuild_index(db):
    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "rebuild-index"])
    assert result.exit_code == 0


def test_doctor_healthy(db):
    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "doctor"])
    assert result.exit_code == 0
    assert "Healthy" in result.output


def test_export_json(db):
    import json
    from retrace.record import InteractionRecord
    from retrace.registry import Registry
    reg = Registry.open(db)
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)

    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "export", "json"])
    assert result.exit_code == 0
    data = json.loads(result.output)
    assert len(data) == 1
    assert data[0]["molecule"]["smiles"] == "CCO"


def test_export_csv(db):
    from retrace.record import InteractionRecord
    from retrace.registry import Registry
    reg = Registry.open(db)
    rec = InteractionRecord.from_yaml(FIXTURE)
    reg.add(rec)

    runner = CliRunner()
    result = runner.invoke(cli, ["--db", str(db), "export", "csv"])
    assert result.exit_code == 0
    assert "inchikey" in result.output
    assert "LFQSCWFLJHTTHZ" in result.output
