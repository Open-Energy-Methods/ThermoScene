"""Write cpp/tests/golden_case.txt: a random multi-material case (convective, adiabatic and zone-backed
walls, two zones) stepped by the Python model, for the C++ port to reproduce."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from thermoscene.materials import Layer, Material, Zone  # noqa: E402
from thermoscene.radiometry import DEFAULT_BAND  # noqa: E402
from thermoscene.thermal import FacetThermalModel  # noqa: E402

BACK = {"adiabatic": 0, "convective": 1, "zone": 2}


def main():
    rng = np.random.default_rng(42)
    mats = [
        Material("steel", (Layer(0.0008, 45.0, 7850, 470, 2),), 0.9, 0.9, 0.9, back="zone", h_back=4.0),
        Material("asphalt", (Layer(0.05, 0.75, 2300, 920, 5), Layer(0.95, 1.0, 1800, 1000, 10)), 0.9, 0.93, 0.93,
                 back="convective", h_back=1e3, T_back=283.15),
        Material("wall", (Layer(0.15, 1.4, 2300, 880, 6), Layer(0.10, 0.04, 30, 1400, 4)), 0.65, 0.92, 0.92,
                 back="adiabatic"),
        Material("glass", (Layer(0.004, 1.0, 2500, 840, 2),), 0.15, 0.84, 0.84, back="zone", h_back=4.0),
    ]
    F = 24
    mat_index = rng.integers(0, len(mats), F)
    area = rng.uniform(0.1, 2.0, F)
    zones = [Zone("a", 6e4, 288.15, q_internal=50.0, loss_UA=10.0), Zone("b", 2e4, 300.0, loss_UA=2.0)]
    zone_index = np.where(np.isin(mat_index, [0, 3]), rng.integers(0, 2, F), -1)
    T0 = 290.0
    m = FacetThermalModel(mats, mat_index, area, np.tile([0, 0, 1.0], (F, 1)), np.ones(F), zone_index, zones, T0)
    steps, dt = 60, 60.0
    lines = [str(len(mats))]
    for mt in mats:
        lines.append(f"{mt.eps_lw!r} {BACK[mt.back]} {mt.h_back!r} {mt.T_back!r} {len(mt.layers)}")
        for L in mt.layers:
            lines.append(f"{L.thickness!r} {L.k!r} {L.rho!r} {L.cp!r} {L.segments}")
    lines.append(str(F))
    lines.append(" ".join(map(str, mat_index)))
    lines.append(" ".join(repr(float(a)) for a in area))
    lines.append(" ".join(map(str, zone_index)))
    lines.append(str(len(zones)))
    for z in zones:
        lines.append(f"{z.capacity!r} {z.T0!r} {z.q_internal!r} {z.loss_UA!r}")
    lines.append(repr(T0))
    lines.append(f"{steps} {dt!r}")
    f = lambda a: " ".join(repr(float(x)) for x in a)
    for k in range(steps):
        T_air = 285.0 + 10.0 * np.sin(k / 10)
        qs = rng.uniform(0, 800, F)
        G = rng.uniform(250, 420, F)
        h = rng.uniform(2, 40, F)
        qx = rng.uniform(-50, 200, F) * (k % 3 == 0)
        m.step(dt, T_air, qs, G, np.zeros(F), q_surface=qx, h_override=h, newton_tol=1e-12, newton_max=30)
        lines += [repr(float(T_air)), f(qs), f(G), f(h), f(qx), f(m.surface_T), f(m.Tz)]
    Ts = np.array([200.0, 255.5, 300.0, 333.15, 600.0])
    lines += [str(len(Ts)), f(Ts), f(DEFAULT_BAND.radiance(Ts))]
    out = ROOT / "cpp" / "tests" / "golden_case.txt"
    out.write_text("\n".join(lines) + "\n")
    print("wrote", out, "final surface range", m.surface_T.min(), m.surface_T.max(), "zones", m.Tz)


if __name__ == "__main__":
    main()
