"""Fit a can-cooling recording (experiments E1 + E2, docs/EXPERIMENTS.md).

Input: a CSV with '# key = value' metadata lines followed by columns
    t_s, tape_C, metal_C, thermometer_C
(blank cells allowed; thermometer readings only where taken). Required metadata:
    camera_eps_setting, refl_C (reflected apparent temperature from the foil method), room_C,
    water_kg, can_radius_m, can_height_m, tape_fraction (tape band height / can height)
Optional: camera_offset_sd_K (default 1.0), noise_sd_K (0.05), thermometer_sd_K (0.3),
    model_allowance_K (0.15), settle_s (120), e1_time_s (first row after settle_s).

Usage: python scripts/fit_recording.py data/my_recording.csv [--out results/my_fit]
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from thermoscene.calibration import LumpedCan, cooling_posterior, tape_reference_emissivity  # noqa: E402

K0 = 273.15


def read(path):
    meta, rows = {}, []
    with open(path) as f:
        lines = [ln for ln in f if ln.strip()]
    data = [ln for ln in lines if not ln.lstrip().startswith("#")]
    for ln in lines:
        if ln.lstrip().startswith("#") and "=" in ln:
            k, v = ln.lstrip("# ").split("=", 1)
            meta[k.strip()] = float(v.strip())
    for r in csv.DictReader(data):
        rows.append({k: (float(v) if v not in ("", None) else np.nan) for k, v in r.items()})
    cols = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    return meta, cols


def fit(meta, cols):
    t = cols["t_s"]
    tape, metal, thermo = cols["tape_C"] + K0, cols["metal_C"] + K0, cols["thermometer_C"] + K0
    eps_set, T_refl, T_room = meta["camera_eps_setting"], meta["refl_C"] + K0, meta["room_C"] + K0
    R, H, frac = meta["can_radius_m"], meta["can_height_m"], meta["tape_fraction"]
    sd_off = meta.get("camera_offset_sd_K", 1.0)
    sd_n = meta.get("noise_sd_K", 0.05)
    sd_ref = meta.get("thermometer_sd_K", 0.3)
    delta = meta.get("model_allowance_K", 0.15)
    settle = meta.get("settle_s", 120.0)
    ok = np.isfinite(tape) & np.isfinite(metal) & (t >= settle)
    i1 = np.where(ok & (t >= meta.get("e1_time_s", settle)))[0][0]
    e1, eps_samples = tape_reference_emissivity(tape[i1], metal[i1], eps_set, T_refl, sd_offset=sd_off,
                                                sd_noise=sd_n, sd_refl=0.5, return_samples=True)
    e1["time_s"] = float(t[i1])
    ref = np.isfinite(thermo)
    t_ref, y_ref = t[ref], thermo[ref]
    cam = np.isfinite(tape) & (t >= settle)
    model = LumpedCan(C=meta["water_kg"] * 4186.0, A_side=2 * np.pi * R * H, A_top=np.pi * R ** 2, height=H,
                      diameter=2 * R, T_air=T_room, T_env=T_refl)
    a_s, a_t = 2 * np.pi * R * H, np.pi * R ** 2
    T0 = float(y_ref[0])
    t0 = float(t_ref[0])
    joint = cooling_posterior(model, T0, t[cam] - t0, tape[cam], t_ref - t0, y_ref, np.linspace(0.3, 2.5, 111),
                              np.linspace(0, 1, 101), sd_noise=float(np.hypot(sd_n, delta)), sd_offset=sd_off,
                              sd_ref=sd_ref, eps_set=eps_set, T_refl=T_refl)
    mh = np.linspace(0.3, 2.5, 221)
    mix = np.zeros_like(mh)
    for q in (np.arange(40) + 0.5) / 40:
        e_m = float(np.quantile(eps_samples, q))
        e_eff = (a_s * (frac * 0.95 + (1 - frac) * e_m) + a_t * e_m) / (a_s + a_t)
        mix += cooling_posterior(model, T0, t[cam] - t0, tape[cam], t_ref - t0, y_ref, mh, [e_eff],
                                 sd_noise=float(np.hypot(sd_n, delta)), sd_offset=sd_off, sd_ref=sd_ref,
                                 eps_set=eps_set, T_refl=T_refl)["p"][:, 0]
    mix /= mix.sum()
    cdf = np.cumsum(mix)
    m = float(np.sum(mix * mh))
    return dict(E1=e1,
                E2_joint=dict(m_h_mean=float(joint["mean"][0]), eps_mean=float(joint["mean"][1]),
                              m_h_sd=float(joint["sd"][0]), eps_sd=float(joint["sd"][1]), corr=joint["corr"]),
                E2_m_h_given_E1=dict(mean=m, sd=float(np.sqrt(np.sum(mix * (mh - m) ** 2))),
                                     ci95=[float(np.interp(0.025, cdf, mh)), float(np.interp(0.975, cdf, mh))]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    res = fit(*read(a.csv))
    print(json.dumps(res, indent=2))
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        Path(a.out + ".json").write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
