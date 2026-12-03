"""A dark car parked on asphalt through a clear summer day in Helsinki, then driven for 20 minutes.

21 June 2026, 60.17 N 24.94 E, local time EEST (UTC+3). Air temperature follows a stated sine
(15.4 C at 08:00, 23 C at 15:00); wind 2 m/s. From 15:00 to 15:20 the car drives at 25 m/s and an
assumed 400 W/m2 of engine-bay heat reaches the bonnet. All values are illustrative inputs, not
measurements. Writes results/car_day.json and results/figures/car_*.png. Runtime about 5 minutes.
"""
import json
import sys
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from thermoscene.render import Camera, SkyModel, far_field_brightness, render  # noqa: E402
from thermoscene.scene import Scene  # noqa: E402
from thermoscene.scenes import car_on_asphalt  # noqa: E402
from thermoscene.sun import clear_day_weather  # noqa: E402

OUT = ROOT / "results"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
LAT, LON, TZ = 60.17, 24.94, 3
DT = 60.0


def t_air(h_local):
    return 273.15 + 17.0 + 6.0 * np.sin(np.pi * (h_local - 9.0) / 12.0)


def main():
    mesh, zones = car_on_asphalt()
    sc = Scene(mesh, zones, T0=t_air(5.0), n_view_rays=96)
    obj, tags = np.array(mesh.obj), np.array(mesh.tag)
    C, N = sc.C, sc.N
    mats = np.array(mesh.material)
    groups = {
        "roof": tags == "roof",
        "bonnet": (tags == "body_top") & (C[:, 0] > 1.2),
        "side glass": (mats == "glass") & (np.abs(N[:, 1]) > 0.9),
        "asphalt, open": (obj == "ground") & (np.hypot(C[:, 0], C[:, 1]) > 5.0),
        "asphalt, under car": (obj == "ground") & (np.abs(C[:, 0]) < 2.0) & (np.abs(C[:, 1]) < 0.7),
    }
    q_engine = np.where(groups["bonnet"], 400.0, 0.0)
    start = datetime(2026, 6, 21, 5, 0, tzinfo=timezone(timedelta(hours=TZ)))
    end = datetime(2026, 6, 21, 15, 20, tzinfo=timezone(timedelta(hours=TZ)))
    frames_at = {"10:00": None, "13:00": None, "15:00": None, "15:20": None}
    series = {k: [] for k in list(groups) + ["cabin air", "air"]}
    hours = []
    cam = Camera(position=(7.2, -5.6, 3.1), target=(0.0, 0.0, 0.75), width=320, height=240,
                 eps_setting=0.95, T_refl_setting=293.15)
    t, T_far = start, t_air(5.0)
    clock, n_steps, render_s = time.time(), 0, 0.0
    while t <= end:
        h = t.hour + t.minute / 60
        w = clear_day_weather(t, LAT, LON, T_air=t_air(h), wind=2.0, T_ground_far=T_far)
        driving = h >= 15.0
        sc.step(DT, w, vehicle_speed={"car": 25.0} if driving else None,
                q_surface=q_engine if driving else None)
        n_steps += 1
        lit = sc.last["lit"]
        open_ground = groups["asphalt, open"] & (lit > 0.99)
        T_far = float(sc.T[open_ground].mean()) if open_ground.any() else w.T_air
        t += timedelta(seconds=DT)
        key = t.strftime("%H:%M")
        if t.minute % 10 == 0:
            hours.append(t.hour + t.minute / 60)
            for k, sel in groups.items():
                series[k].append(float(sc.T[sel].mean()) - 273.15)
            series["cabin air"].append(float(sc.model.Tz[0]) - 273.15)
            series["air"].append(w.T_air - 273.15)
        if key in frames_at and frames_at[key] is None:
            r0 = time.time()
            sky = SkyModel(eps_zenith=0.30, T_far_ground=T_far)
            sky.T_far_ground = far_field_brightness(sc, open_ground, w.T_air, sky)
            frames_at[key] = render(sc, cam, w.T_air, sky=sky)["T_app"]
            render_s = time.time() - r0
    wall = time.time() - clock
    res = dict(location=[LAT, LON], date="2026-06-21", step_s=DT, facets=len(mesh), steps=n_steps,
               wall_clock_s=wall, mean_step_ms=1e3 * wall / n_steps, render_s_320x240=render_s,
               speed_up_vs_real_time=DT * n_steps / wall,
               at_15_00={k: v[hours.index(15.0)] for k, v in series.items()},
               at_15_20={k: v[-1] for k, v in series.items()})
    (OUT / "car_day.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))
    figures(frames_at, hours, series)


def figures(frames, hours, series):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 4, figsize=(13, 2.9))
    for a, (k, img) in zip(axs, frames.items()):
        im = a.imshow(img - 273.15, cmap="inferno", vmin=5, vmax=70, interpolation="nearest")
        a.set_title(f"{k} {'(after 20 min at 25 m/s)' if k == '15:20' else '(parked)'}", fontsize=8)
        a.set_axis_off()
    cb = fig.colorbar(im, ax=axs, fraction=0.012, pad=0.01)
    cb.set_label("apparent temperature (°C), camera ε 0.95", fontsize=7)
    fig.savefig(FIG / "car_frames.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    C = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#888888"]
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    for i, (k, v) in enumerate(series.items()):
        ax.plot(hours, v, color=C[i % len(C)], label=k, lw=1.6 if k != "air" else 1.0,
                ls="--" if k == "air" else "-")
    ax.axvspan(15.0, 15.34, color="#eeeeee", zorder=0)
    ax.text(15.02, 5, "driving", fontsize=7, rotation=90, color="#555555")
    ax.set(xlabel="local time (h)", ylabel="surface temperature (°C)",
           title="Parked dark car, Helsinki, 21 June (clear sky, illustrative inputs)")
    ax.legend(frameon=False, fontsize=7, ncol=2)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "car_timeseries.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
