"""An insulated concrete building warming through a clear summer day in Helsinki.

Same site, date and air-temperature profile as the car demo, wind 3 m/s, interior held at 21 C.
Writes results/building_day.json and results/figures/building_*.png. Runtime about 3 minutes.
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
from thermoscene.scenes import building  # noqa: E402
from thermoscene.sun import clear_day_weather  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from demo_car_day import t_air, LAT, LON, TZ  # noqa: E402

OUT = ROOT / "results"
FIG = OUT / "figures"
DT = 120.0


def main():
    mesh, zones = building()
    sc = Scene(mesh, zones, T0=t_air(4.0), n_view_rays=96)
    obj = np.array(mesh.obj)
    N = sc.N
    b = obj == "building"
    groups = {"east wall": b & (N[:, 0] > 0.9), "south wall": b & (N[:, 1] < -0.9),
              "west wall": b & (N[:, 0] < -0.9), "north wall": b & (N[:, 1] > 0.9), "roof": b & (N[:, 2] > 0.9),
              "open ground": (obj == "ground") & (np.hypot(sc.C[:, 0], sc.C[:, 1]) > 14.0)}
    # spin-up: three identical days so the walls' thermal mass is not still at its initial state
    tz = timezone(timedelta(hours=TZ))
    cams = {"from south-east": Camera(position=(22, -24, 4.0), target=(0, 0, 3.0), width=320, height=240),
            "from south-west": Camera(position=(-22, -24, 4.0), target=(0, 0, 3.0), width=320, height=240)}
    shots = ["09:00", "13:00", "18:00"]
    frames = {}
    hours, series = [], {k: [] for k in list(groups) + ["air"]}
    clock, steps, T_far = time.time(), 0, t_air(4.0)
    for day in range(3):
        t = day_start = datetime(2026, 6, 19 + day, 0, 0, tzinfo=tz)
        while t < datetime(2026, 6, 20 + day, 0, 0, tzinfo=tz):
            h = t.hour + t.minute / 60
            w = clear_day_weather(t, LAT, LON, T_air=t_air(h), wind=3.0, T_ground_far=T_far)
            sc.step(DT, w)
            steps += 1
            og = groups["open ground"] & (sc.last["lit"] > 0.99)
            T_far = float(sc.T[og].mean()) if og.any() else w.T_air
            t += timedelta(seconds=DT)
            if day == 2:
                key = t.strftime("%H:%M")
                if t.minute % 20 == 0:
                    hours.append((t - day_start).total_seconds() / 3600)    # 24.0 at the closing midnight
                    for k, sel in groups.items():
                        series[k].append(float(sc.T[sel].mean()) - 273.15)
                    series["air"].append(w.T_air - 273.15)
                if key in shots:
                    sky = SkyModel(0.30, T_far)
                    sky.T_far_ground = far_field_brightness(sc, og, w.T_air, sky)
                    for cn, cam in cams.items():
                        frames[(cn, key)] = render(sc, cam, w.T_air, sky=sky)["T_app"]
    wall = time.time() - clock
    i = lambda hh: hours.index(hh)
    res = dict(facets=len(mesh), steps=steps, step_s=DT, wall_clock_s=wall, mean_step_ms=1e3 * wall / steps,
               speed_up_vs_real_time=DT * steps / wall,
               surface_C={hh: {k: round(v[i(hh)], 2) for k, v in series.items()} for hh in (9.0, 13.0, 18.0)},
               peak_C={k: [round(max(v), 2), hours[int(np.argmax(v))]] for k, v in series.items()})
    (OUT / "building_day.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))
    figures(frames, shots, hours, series)


def figures(frames, shots, hours, series):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 3, figsize=(11, 5.6))
    for r, cn in enumerate(("from south-east", "from south-west")):
        for c, key in enumerate(shots):
            im = axs[r, c].imshow(frames[(cn, key)] - 273.15, cmap="inferno", vmin=0, vmax=55,
                                  interpolation="nearest")
            axs[r, c].set_title(f"{key}, {cn}", fontsize=8)
            axs[r, c].set_axis_off()
    cb = fig.colorbar(im, ax=axs, fraction=0.015, pad=0.01)
    cb.set_label("apparent temperature (°C), camera ε 0.95", fontsize=7)
    fig.savefig(FIG / "building_frames.png", dpi=140, bbox_inches="tight")
    plt.close(fig)
    C = ["#E69F00", "#D55E00", "#CC79A7", "#0072B2", "#009E73", "#56B4E9", "#888888"]
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    for k, col in zip(series, C):
        ax.plot(hours, series[k], color=col, label=k, ls="--" if k == "air" else "-", lw=1.0 if k == "air" else 1.6)
    ax.set(xlabel="local time (h)", ylabel="surface temperature (°C)", xlim=(0, 24),
           title="Building surfaces, Helsinki, 21 June (third simulated day)")
    ax.legend(frameon=False, fontsize=7, ncol=2)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "building_timeseries.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
