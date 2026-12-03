"""Simulate the car scene from 05:00 to 15:20 (120 s steps) and export it for Unreal playback, with
reference renders from one camera pose at each exported hour. Writes exports/car/. Runtime ~2 minutes."""
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from thermoscene.export import export, facet_brightness, read_atlas  # noqa: E402
from thermoscene.render import Camera, SkyModel, far_field_brightness, render, save_thermal_png  # noqa: E402
from thermoscene.scene import Scene  # noqa: E402
from thermoscene.scenes import car_on_asphalt  # noqa: E402
from thermoscene.sun import clear_day_weather  # noqa: E402
from demo_car_day import t_air, LAT, LON, TZ  # noqa: E402


def main():
    out = ROOT / "exports" / "car"
    mesh, zones = car_on_asphalt()
    sc = Scene(mesh, zones, T0=t_air(5.0), n_view_rays=64)
    obj = np.array(mesh.obj)
    tz = timezone(timedelta(hours=TZ))
    t, end, T_far = datetime(2026, 6, 21, 5, 0, tzinfo=tz), datetime(2026, 6, 21, 15, 0, tzinfo=tz), t_air(5.0)
    cam = dict(position=(7.2, -5.6, 3.1), target=(0.0, 0.0, 0.75), hfov_deg=52.0)
    frames, times = [], []
    while t <= end:
        h = t.hour + t.minute / 60
        w = clear_day_weather(t, LAT, LON, T_air=t_air(h), wind=2.0, T_ground_far=T_far)
        sc.step(120.0, w)
        og = (obj == "ground") & (np.hypot(sc.C[:, 0], sc.C[:, 1]) > 5) & (sc.last["lit"] > 0.99)
        T_far = float(sc.T[og].mean())
        t += timedelta(seconds=120)
        if t.minute == 0 and t.hour >= 7:
            sky = SkyModel(0.30, T_far)
            sky.T_far_ground = far_field_brightness(sc, og, w.T_air, sky)
            frames.append(facet_brightness(sc, w.T_air, sky))
            times.append(t.strftime("%H:%M"))
            ref = render(sc, Camera(**cam, width=320, height=240, eps_setting=1.0), w.T_air, sky=sky, depth=0)
            out.mkdir(parents=True, exist_ok=True)
            save_thermal_png(out / f"reference_{t.strftime('%H%M')}.png", ref["T_app"],
                             f"Python reference, {t.strftime('%H:%M')}, eps setting 1, no mirror bounces",
                             vmin=0, vmax=70)
    export(out, mesh, np.array(frames), times, cameras={"reference": cam})
    back = read_atlas(out / "brightness.png")
    err = float(np.max(np.abs(back - np.array(frames))))
    print(f"exported {len(mesh)} facets x {len(times)} frames to {out}; atlas round-trip max error {err * 1e3:.2f} mK")


if __name__ == "__main__":
    main()
