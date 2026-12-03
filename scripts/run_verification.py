"""Record the verification numbers quoted in the README. Writes results/verification.json (~1-2 min)."""
import json
import sys
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
from thermoscene.radiometry import Band, DEFAULT_BAND, SIGMA, blackbody_fraction  # noqa: E402
from thermoscene.render import Camera, render  # noqa: E402
from thermoscene.scene import Scene  # noqa: E402
from thermoscene.scenes import car_on_asphalt  # noqa: E402
from thermoscene.sun import clear_day_weather, solar_position, sun_vector  # noqa: E402
from test_thermal import run_wall  # noqa: E402
from test_geometry_render import aligned_rectangles  # noqa: E402


def radiometry():
    T = np.arange(200.0, 1001.0, 25.0)
    ser = (blackbody_fraction(14e-6 * T) - blackbody_fraction(8e-6 * T)) * SIGMA * T ** 4 / np.pi
    wide = Band(0.2e-6, 1000e-6, n=3000)
    tails = blackbody_fraction(0.2e-6 * 300) + 1 - blackbody_fraction(1000e-6 * 300)
    return dict(band_vs_exact_series_max_rel=float(np.max(np.abs(DEFAULT_BAND.radiance(T) / ser - 1))),
                whole_spectrum_vs_stefan_boltzmann_rel=float(wide.radiance(300.0) / ((1 - tails) * SIGMA * 300 ** 4 / np.pi) - 1),
                inversion_max_error_K=float(np.max(np.abs(DEFAULT_BAND.temperature(DEFAULT_BAND.radiance(T)) - T))),
                lookup_table_max_rel=float(np.max(np.abs(DEFAULT_BAND.radiance_fast(T[T <= 1000]) / DEFAULT_BAND.radiance(T[T <= 1000]) - 1))))


def sun():
    try:
        import pandas as pd
        import pvlib
    except ImportError:
        return dict(skipped="pvlib not installed")
    worst, n = 0.0, 0
    for lat, lon in [(60.17, 24.94), (59.33, 18.07), (8.5, 76.95), (-33.9, 18.4), (69.6, 18.9)]:
        times = pd.date_range("2026-01-01", "2026-12-31 23:00", freq="7h", tz="UTC")
        ref = pvlib.solarposition.get_solarposition(times, lat, lon, method="nrel_numpy")
        for t, (_, r) in zip(times, ref.iterrows()):
            if r["elevation"] <= 0:
                continue
            z, a = solar_position(t.to_pydatetime(), lat, lon)
            worst = max(worst, np.degrees(np.arccos(min(1.0, sun_vector(z, a) @ sun_vector(r["zenith"], r["azimuth"])))))
            n += 1
    return dict(max_angle_vs_nrel_spa_deg=worst, samples=n, sites=5)


def wall():
    errs = [float(np.abs(run_wall(s, d)).max()) for s, d in ((10, 60.0), (20, 30.0), (40, 15.0), (80, 7.5))]
    return dict(cases="(segments, dt) = (10, 60 s), (20, 30 s), (40, 15 s), (80, 7.5 s)", max_error_K=errs,
                observed_order=np.log2(np.array(errs[:-1]) / np.array(errs[1:])).tolist())


def view_factors():
    from thermoscene.geometry import Mesh, quad
    from thermoscene.raycast import Tracer, cosine_hemisphere
    rng = np.random.default_rng(3)
    out = []
    for X, Y, L in [(1.0, 1.0, 1.0), (2.0, 1.0, 0.5), (1.0, 3.0, 2.0)]:
        m = Mesh()
        V, F = quad((0, 0, L), (X, 0, 0), (0, Y, 0), 4, 4)
        m.add(V, F, "x", "t")
        n_pts, n_dir = 20000, 64
        pts = np.c_[rng.uniform(0, X, n_pts), rng.uniform(0, Y, n_pts), np.zeros(n_pts)]
        d = cosine_hemisphere(n_dir)
        ang = rng.uniform(0, 2 * np.pi, n_pts)
        c, s = np.cos(ang), np.sin(ang)
        dirs = np.stack([c[:, None] * d[None, :, 0] - s[:, None] * d[None, :, 1],
                         s[:, None] * d[None, :, 0] + c[:, None] * d[None, :, 1],
                         np.broadcast_to(d[:, 2], (n_pts, n_dir))], -1).reshape(-1, 3)
        _, hit = Tracer(m).closest(np.repeat(pts, n_dir, axis=0), dirs)
        ex = aligned_rectangles(X, Y, L)
        out.append(dict(X=X, Y=Y, L=L, analytic=float(ex), ray_traced=float(np.mean(hit >= 0)),
                        rel_diff=float(np.mean(hit >= 0) / ex - 1)))
    return out


def cavity():
    from thermoscene.geometry import Mesh, box
    from thermoscene.materials import Layer, Material
    lib = {"wall": Material("wall", (Layer(0.01, 1.0, 1000, 1000, 2),), 0.5, 0.3, 0.3, 1.0)}
    m = Mesh()
    box(m, (0, 0, 0), (4, 3, 2.5), "wall", "cavity", h=1.0)
    m.F = m.F[:, [0, 2, 1]]
    sc = Scene(m, T0=321.3, n_view_rays=32, library=lib)
    cam = Camera(position=(0, 0, 0), target=(1, 0.1, 0.05), hfov_deg=60, width=24, height=18, eps_setting=1.0)
    Lb, La = DEFAULT_BAND.radiance(321.3), DEFAULT_BAND.radiance(290.0)
    rows = []
    for depth in (0, 1, 2, 4, 8):
        L = render(sc, cam, T_air=290.0, depth=depth)["L"]
        rows.append(dict(depth=depth, deficit_rel=float(np.mean(L) / Lb - 1),
                         predicted_rel=float((0.7 ** (depth + 2)) * (La - Lb) / Lb),
                         max_abs_rel_error_vs_prediction=float(np.max(np.abs(L - (Lb + 0.7 ** (depth + 2) * (La - Lb))) / Lb))))
    return dict(eps=0.3, specular=1.0, rows=rows)


def scene_costs():
    mesh, zones = car_on_asphalt()
    t0 = time.time()
    sc = Scene(mesh, zones, T0=290.0, n_view_rays=96)
    build = time.time() - t0
    t = datetime(2026, 6, 21, 12, 0, tzinfo=timezone(timedelta(hours=3)))
    w = clear_day_weather(t, 60.17, 24.94, T_air=296.0)
    sc.step(60.0, w)                                   # compile
    reps = 10
    a = time.time()
    for _ in range(reps):
        lit = sc.sunlit_fraction(w.sun_dir)
    shadows = (time.time() - a) / reps
    a = time.time()
    for _ in range(reps):
        G = sc.longwave_irradiation(w)
        q, _ = sc.absorbed_solar(w, lit)
    inputs = (time.time() - a) / reps
    U = np.full(len(mesh), 2.0)
    worst = 0.0
    a = time.time()
    for _ in range(reps):
        E0 = sc.model.stored_energy()
        sc.model.step(60.0, w.T_air, q, G, U)
        dE = sc.model.stored_energy() - E0
        worst = max(worst, abs(dE - 60.0 * sc.model.last["external_power"]) / abs(dE))
    solve = (time.time() - a) / reps
    r = {}
    for wd, ht in ((160, 120), (320, 240)):
        cam = Camera(position=(7.2, -5.6, 3.1), target=(0, 0, 0.75), width=wd, height=ht)
        render(sc, cam, w.T_air)
        a = time.time()
        render(sc, cam, w.T_air)
        r[f"{wd}x{ht}"] = time.time() - a
    return dict(facets=len(mesh), view_rays_per_facet=96, scene_build_s=build, shadow_rays_ms=1e3 * shadows,
                longwave_and_solar_inputs_ms=1e3 * inputs, thermal_solve_ms=1e3 * solve,
                energy_residual_rel_max=worst, render_s=r)


def main():
    res = dict(radiometry=radiometry(), sun=sun(), wall=wall(), view_factors=view_factors(), cavity=cavity(),
               car_scene_costs=scene_costs())
    (ROOT / "results" / "verification.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
