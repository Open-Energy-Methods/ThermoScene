import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from export_building_samples import export, FIELDS


def test_export_matches_archived_samples(tmp_path):
    source = ROOT / "results/building_day.json"
    out = tmp_path / "samples.csv"
    export(source, out)
    rows = list(csv.DictReader(out.open()))
    original = json.loads(source.read_text())["surface_C"]
    assert [float(row["Hour"]) for row in rows] == [9., 13., 18.]
    for row in rows:
        for field, key in FIELDS.items():
            assert float(row[field]) == original[row["Hour"]][key]
    assert out.read_bytes() == (ROOT / "unreal/Data/BuildingSamples.csv").read_bytes()


def test_export_sorts_samples(tmp_path):
    source = tmp_path / "samples.json"
    values = {key: 20 for key in FIELDS.values()}
    source.write_text(json.dumps({"surface_C": {"18": values, "9": values}}))
    out = tmp_path / "samples.csv"
    export(source, out)
    rows = list(csv.DictReader(out.open()))
    assert [float(row["Hour"]) for row in rows] == [9., 18.]
