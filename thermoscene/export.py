"""Export a simulated scene for game-engine playback (docs/UNREAL.md).

Writes
  scene.obj            one triangle per facet, vertices duplicated, texture coordinate u = facet texel
  brightness.png       16-bit greyscale atlas, width = number of facets, height = number of frames;
                       value = LWIR brightness temperature (what a camera set to emissivity 1 would read,
                       emitted plus diffusely reflected radiance, view-independent), mapped linearly
                       from T_min..T_max to 0..65535
  colormap.png         256 x 1 RGB palette for display
  export.json          scale, frame times, axis convention, camera poses for comparison renders
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .radiometry import DEFAULT_BAND
from .render import environment_radiance

T_MIN, T_MAX = 233.15, 373.15        # -40 C .. 100 C


def facet_brightness(scene, T_air, sky, band=DEFAULT_BAND):
    """View-independent per-facet brightness temperature (K): eps L(T) + (1 - eps) L_env."""
    L = scene.eps_band * band.radiance(scene.T) + (1 - scene.eps_band) * environment_radiance(scene, T_air, sky, band)
    return band.temperature(L)


def write_obj(mesh, path):
    F = len(mesh)
    a, b, c = mesh.tri()
    with open(path, "w") as f:
        f.write(f"# thermoscene export: {F} facets, scene frame x=east y=north z=up, metres\n")
        for tri in zip(a, b, c):
            for v in tri:
                f.write(f"v {v[0]:.6f} {v[1]:.6f} {v[2]:.6f}\n")
        for i in range(F):
            f.write(f"vt {(i + 0.5) / F:.9f} 0.5\n")
        for i in range(F):
            j = 3 * i + 1
            f.write(f"f {j}/{i + 1} {j + 1}/{i + 1} {j + 2}/{i + 1}\n")


def write_atlas(frames_K, path):
    from PIL import Image
    arr = np.clip((np.asarray(frames_K) - T_MIN) / (T_MAX - T_MIN), 0, 1)
    img = np.round(arr * 65535).astype(np.uint16)
    Image.fromarray(img).save(path)          # uint16 2-D array -> 16-bit greyscale PNG


def read_atlas(path):
    from PIL import Image
    img = np.array(Image.open(path)).astype(float)
    return T_MIN + img / 65535 * (T_MAX - T_MIN)


def write_colormap(path, name="inferno"):
    import matplotlib
    from PIL import Image
    rgb = (matplotlib.colormaps[name](np.linspace(0, 1, 256))[:, :3] * 255).round().astype(np.uint8)
    Image.fromarray(rgb[None, :, :]).save(path)


def export(out_dir, mesh, frames_K, frame_times, cameras=None, display_range_C=(0.0, 70.0)):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_obj(mesh, out / "scene.obj")
    write_atlas(frames_K, out / "brightness.png")
    write_colormap(out / "colormap.png")
    meta = dict(facets=len(mesh), frames=len(frame_times), frame_times=list(frame_times),
                atlas_T_min_K=T_MIN, atlas_T_max_K=T_MAX, display_range_C=list(display_range_C),
                decode="T_K = T_min + value * (T_max - T_min), value in 0..1 (16-bit, linear, not sRGB)",
                sample_uv="u from the mesh texture coordinate; v = (frame + 0.5) / frames",
                axes="scene x = east, y = north, z = up, metres; Unreal: X = 100 x, Y = -100 y, Z = 100 z (cm, "
                     "left-handed); confirm orientation against the reference renders after import",
                cameras=cameras or {})
    (out / "export.json").write_text(json.dumps(meta, indent=2))
    return out
