"""Ray-traced LWIR rendering of a thermal scene, and a simple uncooled-camera model.

Radiance reaching the camera along a pixel ray (band-integrated, W m^-2 sr^-1):
  hit surface:  eps_b L(T_s) + (1 - eps_b) [ s L(mirror ray) + (1 - s) L_env(facet) ]
  sky:          eps_sky(theta) L(T_air),   eps_sky(theta) = 1 - (1 - eps_z)^(1/cos theta)
  below horizon, nothing hit: L(T_far_ground)
with optional path attenuation tau = exp(-beta d) and path emission (1 - tau) L(T_air).
L_env(facet) is the mean incoming band radiance over the facet's precomputed hemisphere rays
(sky by direction, far ground, or the facet hit, closed with one reflection of air-temperature
radiation). Mirror rays recurse up to `depth`; the last bounce falls back to L_env.

The sky model is a stated assumption: the zenith band emissivity eps_z sets how cold a clear
sky looks in 8-14 um, and the path-length scaling makes it warm towards the horizon. eps_z can be
measured with a camera pointed at the clear zenith if the sky is within its range.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .radiometry import DEFAULT_BAND, apparent_temperature
from .scene import FAR_GROUND, SKY


@dataclass
class Camera:
    position: tuple
    target: tuple
    up: tuple = (0.0, 0.0, 1.0)
    hfov_deg: float = 52.0          # Thermal Master P1: 52 x 39 deg
    width: int = 160                # P1 native sensor 160 x 120
    height: int = 120
    eps_setting: float = 0.95       # camera emissivity setting
    T_refl_setting: float = 293.15  # camera reflected-temperature setting, K
    netd: float = 0.0               # K, temporal noise added to the reported temperature

    def rays(self):
        p = np.asarray(self.position, float)
        f = np.asarray(self.target, float) - p
        f /= np.linalg.norm(f)
        r = np.cross(f, self.up)
        r /= np.linalg.norm(r)
        u = np.cross(r, f)
        th = np.tan(np.radians(self.hfov_deg) / 2)
        tv = th * self.height / self.width
        x = (2 * (np.arange(self.width) + 0.5) / self.width - 1) * th
        y = (1 - 2 * (np.arange(self.height) + 0.5) / self.height) * tv
        X, Y = np.meshgrid(x, y)
        d = f[None, None] + X[..., None] * r + Y[..., None] * u
        d /= np.linalg.norm(d, axis=-1, keepdims=True)
        return np.broadcast_to(p, d.shape).reshape(-1, 3), d.reshape(-1, 3)


@dataclass
class SkyModel:
    eps_zenith: float = 0.30        # assumption; see module docstring
    T_far_ground: float | None = None

    def radiance(self, dz, T_air, band=DEFAULT_BAND):
        """Band radiance arriving from direction with z-component dz (escaping rays)."""
        dz = np.asarray(dz, float)
        cos = np.clip(dz, 1e-3, 1.0)
        eps = 1.0 - (1.0 - self.eps_zenith) ** (1.0 / cos)
        L_air = band.radiance(T_air)
        L_g = band.radiance(T_air if self.T_far_ground is None else self.T_far_ground)
        return np.where(dz > 0, eps * L_air, L_g)


def environment_radiance(scene, T_air, sky, band=DEFAULT_BAND):
    """Mean incoming band radiance over each facet's hemisphere rays (F,)."""
    T = scene.T
    hit = scene.view_hit
    Lsurf = scene.eps_band * band.radiance_fast(T) + (1 - scene.eps_band) * band.radiance(T_air)
    L = np.where(hit >= 0, Lsurf[np.maximum(hit, 0)], sky.radiance(np.where(hit == SKY, scene.view_dir_z, -1.0), T_air, band))
    return L.mean(axis=1)


def far_field_brightness(scene, mask, T_air, sky, band=DEFAULT_BAND):
    """Band brightness temperature of the mean radiance leaving the facets in `mask`
    (emitted plus diffusely reflected). Use it as the rendered far-field ground beyond the mesh,
    so the horizon looks like the open ground it stands in for, not like a blackbody."""
    L = scene.eps_band * band.radiance(scene.T) + (1 - scene.eps_band) * environment_radiance(scene, T_air, sky, band)
    return float(band.temperature(np.mean(L[mask])))


def render(scene, camera, T_air, sky=None, depth=3, beta=0.0, band=DEFAULT_BAND, rng=None):
    """Return dict with band radiance image L (W m^-2 sr^-1), apparent temperature image (K, as the
    camera would report with its emissivity / reflected-temperature settings), facet-id image and
    true surface temperature image (NaN for sky)."""
    sky = sky or SkyModel()
    o, d = camera.rays()
    P = len(o)
    L = np.zeros(P)
    w = np.ones(P)
    active = np.arange(P)
    Lb_air = band.radiance(T_air)
    Ls = band.radiance_fast(scene.T)
    Lenv = environment_radiance(scene, T_air, sky, band)
    first_id = None
    for bounce in range(depth + 1):
        t, hid = scene.tracer.closest(o[active], d[active])
        if first_id is None:
            first_id = hid.copy()
        miss = hid < 0
        L[active[miss]] += w[active[miss]] * sky.radiance(d[active[miss], 2], T_air, band)
        hit = ~miss
        a, f, tt = active[hit], hid[hit], t[hit]
        tau = np.exp(-beta * tt) if beta > 0 else np.ones_like(tt)
        L[a] += w[a] * (1 - tau) * Lb_air
        w[a] *= tau
        e, s = scene.eps_band[f], scene.specular[f]
        last = bounce == depth
        L[a] += w[a] * (e * Ls[f] + (1 - e) * ((1 - s) if not last else 1.0) * Lenv[f])
        if last:
            break
        w[a] *= (1 - e) * s
        keep = w[a] > 1e-5
        a, f, tt = a[keep], f[keep], tt[keep]
        n = scene.N[f]
        p = o[a] + tt[:, None] * d[a]
        dn = d[a] - 2 * np.sum(d[a] * n, axis=1, keepdims=True) * n
        o = o.copy()
        d = d.copy()
        o[a] = p + scene.offset * dn
        d[a] = dn
        active = a
        if len(active) == 0:
            break
    H, W = camera.height, camera.width
    T_app = apparent_temperature(L, camera.eps_setting, camera.T_refl_setting, band=band)
    if camera.netd > 0:
        rng = rng or np.random.default_rng(0)
        T_app = T_app + camera.netd * rng.standard_normal(T_app.shape)
    true_T = np.where(first_id >= 0, scene.T[np.maximum(first_id, 0)], np.nan)
    return dict(L=L.reshape(H, W), T_app=T_app.reshape(H, W), facet=first_id.reshape(H, W),
                T_true=true_T.reshape(H, W))


def save_thermal_png(path, T_app_K, title="", vmin=None, vmax=None, cmap="inferno"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    Tc = T_app_K - 273.15
    fig, ax = plt.subplots(figsize=(4.4, 3.0))
    im = ax.imshow(Tc, cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_axis_off()
    ax.set_title(title, fontsize=8)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("apparent temperature (°C)", fontsize=7)
    cb.ax.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
