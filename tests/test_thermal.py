import numpy as np
import pytest
from scipy.optimize import brentq

from thermoscene.materials import Material, Layer
from thermoscene.radiometry import SIGMA
from thermoscene.thermal import FacetThermalModel


def one_facet(mat, T0):
    return FacetThermalModel([mat], [0], [1.0], [[1.0, 0.0, 0.0]], [1.0], [-1], [], T0)


def wall_series(Bi, Fo, xs, n=80):
    out = np.zeros_like(xs, dtype=float)
    for k in range(n):
        z = brentq(lambda z: z * np.tan(z) - Bi, k * np.pi + 1e-12, k * np.pi + np.pi / 2 - 1e-12)
        out += 4 * np.sin(z) / (2 * z + np.sin(2 * z)) * np.exp(-z * z * Fo) * np.cos(z * xs)
    return out


def run_wall(segs, dt, t_end=3600.0, L=0.05, k=1.4, rho=2300.0, cp=880.0, h=25.0):
    mat = Material("w", (Layer(L, k, rho, cp, segs),), 0.0, 0.0, 0.0, back="adiabatic")
    m = one_facet(mat, 350.0)
    z = np.zeros(1)
    for _ in range(int(round(t_end / dt))):
        m.step(dt, 300.0, z, z, z, h_override=h)
    Fo = k / (rho * cp) * t_end / L ** 2
    exact = 300.0 + 50.0 * wall_series(h * L / k, Fo, np.array([1.0, 0.0]))
    return m.groups[0]["T"][0][[0, -1]] - exact


def test_transient_wall_matches_exact_series_and_converges():
    e1 = np.abs(run_wall(10, 60.0)).max()
    e2 = np.abs(run_wall(20, 30.0)).max()
    e3 = np.abs(run_wall(40, 15.0)).max()
    assert e1 < 0.15
    assert 1.8 < e1 / e2 < 2.2 and 1.8 < e2 / e3 < 2.2      # first order in time (backward Euler)


def test_steady_multilayer_equals_resistance_network():
    layers = (Layer(0.15, 1.4, 2300, 880, 6), Layer(0.10, 0.04, 30, 1400, 5), Layer(0.012, 0.25, 900, 1000, 2))
    hb, Tb, h, Ta = 7.7, 294.15, 20.0, 263.15
    mat = Material("w", layers, 0.0, 0.0, 0.0, back="convective", h_back=hb, T_back=Tb)
    m = one_facet(mat, 280.0)
    z = np.zeros(1)
    for _ in range(400):
        m.step(1e6, Ta, z, z, z, h_override=h)
    R = 1 / h + sum(l.thickness / l.k for l in layers) + 1 / hb
    q = (Tb - Ta) / R
    assert m.surface_T[0] == pytest.approx(Ta + q / h, abs=1e-8)


def test_radiative_equilibrium_plate():
    eps, alpha, G, Tsky = 0.9, 0.7, 800.0, 255.0
    mat = Material("plate", (Layer(0.001, 45.0, 7850, 470, 2),), alpha, eps, eps, back="adiabatic")
    m = one_facet(mat, 300.0)
    for _ in range(300):
        m.step(1e5, 290.0, np.array([alpha * G]), np.array([SIGMA * Tsky ** 4]), np.zeros(1), h_override=0.0)
    exact = ((alpha * G + eps * SIGMA * Tsky ** 4) / (eps * SIGMA)) ** 0.25
    assert m.surface_T[0] == pytest.approx(exact, abs=1e-8)


def test_energy_is_conserved_with_zone_coupling_and_radiation():
    from thermoscene.scenes import can_with_tape
    from thermoscene.scene import Scene
    from thermoscene.sun import Weather
    mesh, zones = can_with_tape()
    sc = Scene(mesh, zones, T0=295.15, n_view_rays=32)
    for g in sc.model.groups:              # start the can wall at the water temperature
        if g["mat"].back == "zone":
            g["T"][:] = zones[0].T0
            sc.model.surface_T[g["idx"]] = zones[0].T0
    w = Weather(T_air=295.15, wind=0.0, T_sky=295.15, T_ground_far=295.15)
    worst = 0.0
    for _ in range(20):
        E0 = sc.model.stored_energy()
        sc.step(10.0, w)
        dE = sc.model.stored_energy() - E0
        worst = max(worst, abs(dE - 10.0 * sc.model.last["external_power"]) / abs(dE))
    assert worst < 1e-8
    assert sc.model.Tz[0] < zones[0].T0                     # the water cools
