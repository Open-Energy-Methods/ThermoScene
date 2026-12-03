"""Export existing, synthetic building surface means as an Unreal DataTable CSV.
No radiance, image simulation, or extrapolated samples are produced.
"""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIELDS = {"EastC": "east wall", "SouthC": "south wall", "WestC": "west wall",
          "NorthC": "north wall", "RoofC": "roof", "GroundC": "open ground", "AirC": "air"}


def export(source, destination):
    data = json.loads(Path(source).read_text(encoding="utf-8"))["surface_C"]
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["Name", "Hour", *FIELDS], lineterminator="\n")
        writer.writeheader()
        for index, (hour, values) in enumerate(sorted(data.items(), key=lambda row: float(row[0]))):
            writer.writerow({"Name": f"Sample{index:03d}", "Hour": float(hour),
                             **{field: values[key] for field, key in FIELDS.items()}})


if __name__ == "__main__":
    export(ROOT / "results/building_day.json", ROOT / "unreal/Data/BuildingSamples.csv")
