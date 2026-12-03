"""End-to-end check of the game-engine export: reload scene.obj and brightness.png the way a material
would (texture coordinate u -> facet texel, frame -> row), cast the camera rays against the reloaded
mesh, and compare per pixel with the ray-traced reference (camera emissivity 1, no mirror bounces)."""
import numpy as np

from thermoscene.export import T_MAX, T_MIN, export, facet_brightness, read_atlas
from thermoscene.geometry import Mesh
from thermoscene.raycast import Tracer
from thermoscene.render import Camera, SkyModel, render
from thermoscene.scene import Scene
from thermoscene.scenes import car_on_asphalt
from thermoscene.sun import Weather, sun_vector


def load_obj(path):
    V, VT, F, FT = [], [], [], []
    for line in open(path):
        p = line.split()
        if not p:
            continue
        if p[0] == "v":
            V.append([float(x) for x in p[1:4]])
        elif p[0] == "vt":
            VT.append(float(p[1]))
        elif p[0] == "f":
            idx = [q.split("/") for q in p[1:4]]
            F.append([int(a) - 1 for a, _ in idx])
            FT.append(int(idx[0][1]) - 1)
    m = Mesh()
    m.add(np.array(V), np.array(F), "x", "x")
    return m, np.array(VT)[FT]


def test_engine_style_playback_matches_reference(tmp_path):
    mesh, zones = car_on_asphalt(ground=16.0, h=0.6)
    sc = Scene(mesh, zones, T0=290.0, n_view_rays=16)
    w = Weather(T_air=296.0, wind=2.0, dni=700.0, dhi=70.0, ghi=600.0, sun_dir=sun_vector(40.0, 200.0))
    sky = SkyModel(0.30, 300.0)
    frames = []
    for _ in range(3):
        for _ in range(5):
            sc.step(60.0, w)
        frames.append(facet_brightness(sc, w.T_air, sky))
    out = export(tmp_path, mesh, np.array(frames), ["a", "b", "c"])
    m2, u = load_obj(out / "scene.obj")
    atlas = read_atlas(out / "brightness.png")
    cam = Camera(position=(7.2, -5.6, 3.1), target=(0, 0, 0.75), width=64, height=48, eps_setting=1.0)
    o, d = cam.rays()
    _, hit = Tracer(m2).closest(o, d)
    texel = np.floor(u * atlas.shape[1]).astype(int)
    row = 2                                   # last frame, as the material samples v = (2 + 0.5) / 3
    playback = np.where(hit >= 0, atlas[row, texel[np.maximum(hit, 0)]], np.nan).reshape(48, 64)
    ref = render(sc, cam, w.T_air, sky=sky, depth=0)
    T_ref = np.where(ref["facet"] >= 0, ref["T_app"], np.nan)
    both = np.isfinite(playback) & np.isfinite(T_ref)
    assert both.sum() > 0.5 * playback.size
    assert np.array_equal(np.isfinite(playback), np.isfinite(T_ref))
    quantum = (T_MAX - T_MIN) / 65535
    assert np.max(np.abs(playback[both] - T_ref[both])) < quantum
