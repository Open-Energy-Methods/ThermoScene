import sys
from pathlib import Path

import numpy as np
import pytest

from thermoscene.calibration import LumpedCan, cooling_posterior, tape_reference_emissivity
from thermoscene.radiometry import apparent_temperature, sensor_radiance

ROOT = Path(__file__).resolve().parents[1]


def test_tape_reference_recovers_emissivity_without_noise():
    T_true, T_refl, eps = 330.0, 295.0, 0.3
    tape = apparent_temperature(sensor_radiance(T_true, 0.95, T_refl), 0.95, T_refl)
    metal = apparent_temperature(sensor_radiance(T_true, eps, T_refl), 0.95, T_refl)
    r = tape_reference_emissivity(tape, metal, 0.95, T_refl, sd_eps_tape=0.0, sd_offset=0.0, sd_noise=0.0,
                                  sd_refl=0.0, n=10)
    assert r["eps_median"] == pytest.approx(eps, abs=1e-9)
    assert r["T_surface_median"] == pytest.approx(T_true, abs=1e-6)


def test_camera_offset_partly_cancels_in_the_tape_method():
    T_true, T_refl, eps = 330.0, 295.0, 0.3
    tape = apparent_temperature(sensor_radiance(T_true, 0.95, T_refl), 0.95, T_refl) + 2.0
    metal = apparent_temperature(sensor_radiance(T_true, eps, T_refl), 0.95, T_refl) + 2.0
    r = tape_reference_emissivity(tape, metal, 0.95, T_refl, sd_offset=1.0, sd_noise=0.05, sd_refl=0.5)
    assert r["eps_ci95"][0] < eps < r["eps_ci95"][1]


def lumped():
    R, H = 0.033, 0.115
    return LumpedCan(C=0.33 * 4186, A_side=2 * np.pi * R * H, A_top=np.pi * R ** 2, height=H, diameter=2 * R,
                     T_air=295.15, T_env=295.15)


def test_self_consistent_cooling_fit_recovers_convection_when_emissivity_is_known():
    m = lumped()
    t = np.arange(0, 2401, 30.0)
    Tw, Ts = m.simulate(333.15, t, 1.15, 0.35, eps_obs=0.95)
    from thermoscene.radiometry import DEFAULT_BAND as b
    L = 0.95 * b.radiance(Ts) + 0.05 * b.radiance(295.15)
    y_cam = b.temperature((L - 0.05 * b.radiance(295.15)) / 0.95) + 0.7      # constant camera offset
    t_ref = np.array([0, 1200, 2400.0])
    p = cooling_posterior(m, 333.15, t, y_cam, t_ref, Tw[[0, 40, 80]], np.linspace(0.8, 1.5, 141), [0.35],
                          sd_noise=0.05, sd_offset=1.0, sd_ref=0.3)
    assert p["mean"][0] == pytest.approx(1.15, abs=0.01)


def test_convection_and_emissivity_trade_off_in_a_single_cooling_curve():
    m = lumped()
    t = np.arange(0, 2401, 60.0)
    Tw, Ts = m.simulate(333.15, t, 1.0, 0.3, eps_obs=0.95)
    p = cooling_posterior(m, 333.15, t, Ts, np.array([0.0, 2400.0]), Tw[[0, -1]], np.linspace(0.5, 1.6, 45),
                          np.linspace(0.0, 0.8, 41), sd_noise=0.1, sd_offset=1.0, sd_ref=0.3)
    assert p["corr"] < -0.95


def test_fit_recording_script_round_trip(tmp_path):
    sys.path.insert(0, str(ROOT / "scripts"))
    import fit_recording
    m = lumped()
    t = np.arange(0, 2401, 30.0)
    Tw, Ts = m.simulate(333.15, t, 1.0, 0.95 * 0.348 + 0.05 * 0.652, eps_obs=0.95)
    from thermoscene.radiometry import DEFAULT_BAND as b
    to_cam = lambda Tsurf, e: b.temperature((e * b.radiance(Tsurf) + (1 - e) * b.radiance(295.15)
                                             - 0.05 * b.radiance(295.15)) / 0.95)
    lines = ["# camera_eps_setting = 0.95", "# refl_C = 22.0", "# room_C = 22.0", "# water_kg = 0.33",
             "# can_radius_m = 0.033", "# can_height_m = 0.115", "# tape_fraction = 0.348",
             "t_s,tape_C,metal_C,thermometer_C"]
    for k, tk in enumerate(t):
        th = f"{Tw[k] - 273.15:.3f}" if k % 20 == 0 else ""
        lines.append(f"{tk},{to_cam(Ts[k], 0.95) - 273.15:.3f},{to_cam(Ts[k], 0.05) - 273.15:.3f},{th}")
    f = tmp_path / "rec.csv"
    f.write_text("\n".join(lines) + "\n")
    res = fit_recording.fit(*fit_recording.read(f))
    assert res["E1"]["eps_ci95"][0] < 0.05 < res["E1"]["eps_ci95"][1]
    lo, hi = res["E2_m_h_given_E1"]["ci95"]
    assert lo < 1.0 < hi
