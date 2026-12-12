"""Analysis of timestamped, rectangular Celsius ROIs from stationary specimens."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from statistics import mean, median, stdev

PIXELS = ("run_id", "timestamp", "x", "y", "temperature_C")
REFERENCES = ("run_id", "timestamp", "reference_timestamp", "contact_C", "predicted_surface_C")


def finite(value):
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("values must be finite")
    return number


def temperature(value):
    number = finite(value)
    if number < -273.15:
        raise ValueError("temperature below absolute zero")
    return number


def timestamp(text):
    value = datetime.fromisoformat(text.replace("Z", "+00:00"))
    if value.utcoffset() is None:
        raise ValueError("timestamp needs a UTC offset")
    return value.astimezone(timezone.utc)


def local_artifact(root, spec):
    rel = Path(spec["file"])
    path = (root / rel).resolve()
    if rel.is_absolute() or not path.is_relative_to(root):
        raise ValueError("artifact must be under the session directory")
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != spec["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {rel.name}")
    return path


def rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if tuple(reader.fieldnames or ()) != fields:
            raise ValueError(f"unexpected columns in {path.name}")
        for row in reader:
            if None in row or None in row.values() or not row["run_id"].strip():
                raise ValueError(f"malformed row at {path.name}:{reader.line_num}")
            yield (row["run_id"], timestamp(row["timestamp"])), row


def errors(values):
    return {"bias_K": mean(values), "mae_K": mean(map(abs, values)),
            "rmse_K": math.sqrt(mean(x * x for x in values)), "max_abs_K": max(map(abs, values))}


def analyse(manifest_path):
    path = Path(manifest_path).resolve()
    spec = json.loads(path.read_text(encoding="utf-8-sig"))
    if spec["schema_version"] != 1 or spec["kind"] not in {"synthetic", "measured"}:
        raise ValueError("unknown schema or evidence kind")
    if spec["quantity"] != "temperature_C" or spec["representation"] != "numeric_roi_pixels":
        raise ValueError("input must be a numeric Celsius ROI export")
    for field in ("specimen", "protocol", "camera", "software", "reference", "prediction_source",
                  "conversion", "uncertainty_basis"):
        if not isinstance(spec[field], str) or not spec[field].strip():
            raise ValueError(f"missing {field}")
    if not 0 < finite(spec["emissivity_setting"]) <= 1 or finite(spec["distance_m"]) <= 0:
        raise ValueError("invalid optical settings")
    temperature(spec["ambient_C"])
    temperature(spec["reflected_C"])
    skew_limit = finite(spec["max_pair_skew_s"])
    components = [finite(x) for x in spec["standard_uncertainties_K"].values()]
    if set(spec["standard_uncertainties_K"]) != {"camera", "contact", "registration", "surface_setting"}:
        raise ValueError("incomplete uncertainty budget")
    if skew_limit < 0 or min(components) < 0:
        raise ValueError("negative uncertainty or time tolerance")
    geom = [*spec["native_size_xy"], *spec["roi_xywh"]]
    if len(geom) != 6 or any(type(x) is not int for x in geom):
        raise ValueError("integer image dimensions and ROI required")
    nx, ny, x0, y0, w, h = geom
    if min(nx, ny, w, h) <= 0 or min(x0, y0) < 0 or x0 + w > nx or y0 + h > ny:
        raise ValueError("ROI is outside the native image")
    if not spec["originals"]:
        raise ValueError("an archived source artifact is required")
    for original in spec["originals"]:
        local_artifact(path.parent, original)
    pixels = defaultdict(dict)
    for key, row in rows(local_artifact(path.parent, spec["pixels"]), PIXELS):
        xy = int(row["x"]), int(row["y"])
        if not (x0 <= xy[0] < x0 + w and y0 <= xy[1] < y0 + h):
            raise ValueError("pixel outside declared ROI")
        if xy in pixels[key]:
            raise ValueError("duplicate pixel")
        pixels[key][xy] = temperature(row["temperature_C"])
    pairs = {}
    for key, row in rows(local_artifact(path.parent, spec["comparisons"]), REFERENCES):
        if key in pairs:
            raise ValueError("duplicate paired timestamp")
        skew = abs((timestamp(row["reference_timestamp"]) - key[1]).total_seconds())
        if skew > skew_limit:
            raise ValueError("contact timestamp exceeds declared pairing tolerance")
        pairs[key] = temperature(row["contact_C"]), temperature(row["predicted_surface_C"]), skew
    if not pixels or pixels.keys() != pairs.keys():
        raise ValueError("pixel frames and comparison rows must match exactly")
    series, by_run, elapsed_by_run, starts = [], defaultdict(list), defaultdict(list), {}
    for key in sorted(pixels):
        run, time = key
        values = list(pixels[key].values())
        if len(values) != w * h:
            raise ValueError("ROI contains missing pixels")
        ref, model, skew = pairs[key]
        ir = mean(values)
        seconds = (time - starts.setdefault(run, time)).total_seconds()
        by_run[run].append(ir - ref)
        elapsed_by_run[run].append(seconds)
        series.append(dict(run_id=run, timestamp=time.isoformat(), elapsed_s=seconds,
                           pixel_count=len(values), mean_C=ir, median_C=median(values),
                           min_C=min(values), max_C=max(values),
                           spatial_sd_K=stdev(values) if len(values) > 1 else None,
                           contact_C=ref, predicted_surface_C=model, time_skew_s=skew,
                           ir_minus_contact_K=ir-ref, model_minus_contact_K=model-ref))
    run_bias = {k: mean(v) for k, v in by_run.items()}
    equivalent = len({tuple(v) for v in elapsed_by_run.values()}) == 1
    repeat_sd = stdev(run_bias.values()) if len(run_bias) > 1 and equivalent else None
    combined = None if repeat_sd is None else math.sqrt(
        repeat_sd**2 / len(run_bias) + sum(u*u for u in components))
    return dict(schema_version=1, kind=spec["kind"], specimen=spec["specimen"],
                protocol=spec["protocol"], independent_run_count=len(by_run),
                matched_elapsed_times=equivalent, frame_count=len(series),
                ir_minus_contact=errors([r["ir_minus_contact_K"] for r in series]),
                model_minus_contact=errors([r["model_minus_contact_K"] for r in series]),
                run_mean_ir_minus_contact_K=run_bias,
                between_run_sd_of_bias_K=repeat_sd, mean_run_bias_K=mean(run_bias.values()),
                standard_uncertainty_of_mean_bias_K=combined,
                expanded_uncertainty_k2_K=None if combined is None else 2 * combined,
                experimental_validation_established=False, frames=series)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    try:
        result = json.dumps(analyse(args.manifest), allow_nan=False, indent=2) + "\n"
    except (ValueError, KeyError, TypeError, OSError, csv.Error) as exc:
        parser.exit(2, f"Laboratory input rejected: {exc}\n")
    if args.out:
        args.out.write_bytes(result.encode("utf-8"))
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
