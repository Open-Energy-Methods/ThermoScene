import numpy as np
import pytest

from thermoscene.geometry import Mesh, box, cylinder, quad
from thermoscene.materials import Material, Layer
from thermoscene.radiometry import DEFAULT_BAND
from thermoscene.raycast import Tracer, cosine_hemisphere, frame
from thermoscene.render import Camera, SkyModel, render
from thermoscene.scene import Scene


def test_primitives_have_outward_normals():
    m = Mesh()
    box(m, (1, 2, 3), (2, 3, 4), "x", "b", h=0.7)
    cylinder(m, (5, 0, 0), 0.5, 1.0, "x", "c", axis="z")
    cylinder(m, (-5, 0, 0), 0.5, 1.0, "x", "w", axis="y")
    obj = np.array(m.obj)
    centres = {"b": np.array([1, 2, 3]), "c": np.array([5, 0, 0.5]), "w": np.array([-5, 0.5, 0])}
    for name, c in centres.items():
        sel = obj == name
        assert np.all(np.sum((m.centroids[sel] - c) * m.normals[sel], axis=1) > 0)


def aligned_rectangles(X, Y, L):
    a, b = X / L, Y / L
    return 2 / (np.pi * a * b) * (np.log(np.sqrt((1 + a * a) * (1 + b * b) / (1 + a * a + b * b)))
                                   + a * np.sqrt(1 + b * b) * np.arctan(a / np.sqrt(1 + b * b))
                                   + b * np.sqrt(1 + a * a) * np.arctan(b / np.sqrt(1 + a * a))
                                   - a * np.arctan(a) - b * np.arctan(b))


@pytest.mark.parametrize("X,Y,L", [(1.0, 1.0, 1.0), (2.0, 1.0, 0.5), (1.0, 3.0, 2.0)])
def test_monte_carlo_view_factor_matches_analytic(X, Y, L):
    """Ray-traced view factor between aligned parallel rectangles (area-sampled cosine rays)."""
    target = Mesh()
    V, F = quad((0, 0, L), (X, 0, 0), (0, Y, 0), 4, 4)
    target.add(V, F, "x", "t")
    tr = Tracer(target)
    rng = np.random.default_rng(1)
    n_pts, n_dir = 4000, 64
    pts = np.c_[rng.uniform(0, X, n_pts), rng.uniform(0, Y, n_pts), np.zeros(n_pts)]
    d = cosine_hemisphere(n_dir)
    ang = rng.uniform(0, 2 * np.pi, n_pts)
    c, s = np.cos(ang), np.sin(ang)
    dirs = np.stack([c[:, None] * d[None, :, 0] - s[:, None] * d[None, :, 1],
                     s[:, None] * d[None, :, 0] + c[:, None] * d[None, :, 1],
                     np.broadcast_to(d[:, 2], (n_pts, n_dir))], -1).reshape(-1, 3)
    _, hit = tr.closest(np.repeat(pts, n_dir, axis=0), dirs)
    F_mc = np.mean(hit >= 0)
    F_ex = aligned_rectangles(X, Y, L)
    sd = np.sqrt(F_ex * (1 - F_ex) / n_pts)          # points are independent; directions stratified
    assert abs(F_mc - F_ex) < 4 * sd + 2e-3
    if (X, Y, L) == (1.0, 1.0, 1.0):
        assert F_ex == pytest.approx(0.1998, abs=1e-4)


def lib(eps, spec):
    m = Material("wall", (Layer(0.01, 1.0, 1000, 1000, 2),), 0.5, eps, eps, spec, back="adiabatic")
    return {"wall": m}


def test_blackbody_plate_renders_exactly():
    m = Mesh()
    box(m, (5, 0, 0), (0.2, 20, 20), "wall", "plate", h=2.0, faces={"-x"})
    sc = Scene(m, T0=331.0, n_view_rays=16, library=lib(1.0, 0.0))
    cam = Camera(position=(0, 0, 0), target=(1, 0, 0), up=(0, 0, 1), hfov_deg=40, width=32, height=24,
                 eps_setting=1.0)
    out = render(sc, cam, T_air=290.0)
    assert np.all(out["facet"] >= 0)
    assert np.max(np.abs(out["T_app"] - 331.0)) < 1e-3


@pytest.mark.parametrize("depth", [0, 1, 3, 6])
def test_isothermal_mirror_cavity_converges_to_blackbody(depth):
    """Inside a closed isothermal box with specular walls, every extra bounce removes a factor
    (1 - eps) of the deficit: L - L_b(T) = (1 - eps)^(depth + 2) (L_b(T_air) - L_b(T))."""
    eps, T, Ta = 0.3, 321.3, 290.0   # 321.3 K is not a lookup-table node
    m = Mesh()
    box(m, (0, 0, 0), (4, 3, 2.5), "wall", "cavity", h=1.0)
    m.F = m.F[:, [0, 2, 1]]                         # inward-facing walls
    sc = Scene(m, T0=T, n_view_rays=32, library=lib(eps, 1.0))
    cam = Camera(position=(0, 0, 0), target=(1, 0.1, 0.05), hfov_deg=60, width=24, height=18, eps_setting=1.0)
    out = render(sc, cam, T_air=Ta, depth=depth)
    Lb, La = DEFAULT_BAND.radiance(T), DEFAULT_BAND.radiance(Ta)
    expected = Lb + (1 - eps) ** (depth + 2) * (La - Lb)
    assert np.allclose(out["L"], expected, rtol=3e-5)


def test_low_emissivity_metal_reflects_the_cold_sky():
    m = Mesh()
    box(m, (0, 0, -0.05), (40, 40, 0.1), "wall", "plate", h=4.0, faces={"+z"})
    sc = Scene(m, T0=330.0, n_view_rays=32, library=lib(0.05, 0.95))
    cam = Camera(position=(0, 0, 5), target=(3, 0, 0), hfov_deg=20, width=16, height=12, eps_setting=0.95)
    out = render(sc, cam, T_air=293.15, sky=SkyModel(eps_zenith=0.3))
    assert np.nanmax(out["T_true"]) == pytest.approx(330.0)
    assert np.max(out["T_app"]) < 293.15                   # reads below air temperature
