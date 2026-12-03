"""Fitting surface properties to LWIR camera readings.

Two procedures, matching docs/EXPERIMENTS.md:

E1  Tape-reference emissivity. A strip of high-emissivity tape (eps ~ 0.95) on a metal object gives the
    surface temperature; the camera reading of the bare metal next to it, with the camera's emissivity
    setting and a measured reflected temperature, then gives the metal's band emissivity. The camera's
    absolute offset (the P1 is specified to +/-2 C or 2 %) is common to both readings, so it partly
    cancels; Monte Carlo propagates it with the tape-emissivity and reflected-temperature uncertainty.

E2  Cooling-curve fit. A can of hot water cooling in a still room is described by a lumped model,
        C dT_w/dt = -A_side [m_h h_side (T_s - T_air) + eps sigma (T_s^4 - T_env^4)] - A_top [...],
    where the outer surface T_s sits below the water temperature T_w by the inner-film drop,
    with natural-convection correlations scaled by m_h. (m_h, eps) are inferred on a grid from the camera
    series of the tape band, a few contact-thermometer readings of the water, and an unknown constant
    camera offset that is marginalised analytically (Gaussian prior).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .convection import h_natural
from .radiometry import DEFAULT_BAND, SIGMA


# ------------------------------------------------------------------------------------------ E1
def tape_reference_emissivity(T_app_tape, T_app_metal, eps_set, T_refl, eps_tape=0.95, sd_eps_tape=0.02,
                              sd_offset=1.0, sd_noise=0.05, sd_refl=1.0, n=40000, seed=0, band=DEFAULT_BAND,
                              return_samples=False):
    """Emissivity of the bare surface from region-mean camera readings (K) of tape and metal.
    sd_offset: 1-sigma camera offset common to both readings (K); sd_noise: independent reading noise
    of each region mean (K); T_refl: measured reflected apparent temperature (K), uncertainty sd_refl."""
    rng = np.random.default_rng(seed)
    off = sd_offset * rng.standard_normal(n)
    et = np.clip(eps_tape + sd_eps_tape * rng.standard_normal(n), 0.5, 1.0)
    Tr = T_refl + sd_refl * rng.standard_normal(n)
    ta = T_app_tape - off + sd_noise * rng.standard_normal(n)
    tm = T_app_metal - off + sd_noise * rng.standard_normal(n)
    # radiance the camera measured (its own settings), then the tape's true temperature
    L_tape = eps_set * band.radiance(ta) + (1 - eps_set) * band.radiance(T_refl)
    L_true = (L_tape - (1 - et) * band.radiance(Tr)) / et
    T_true = band.temperature(L_true)
    L_metal = eps_set * band.radiance(tm) + (1 - eps_set) * band.radiance(T_refl)
    eps = (L_metal - band.radiance(Tr)) / (L_true - band.radiance(Tr))
    q = np.quantile(eps, [0.025, 0.5, 0.975])
    out = dict(eps_median=float(q[1]), eps_ci95=[float(q[0]), float(q[2])], eps_sd=float(eps.std()),
               T_surface_median=float(np.median(T_true)))
    return (out, eps) if return_samples else out


# ------------------------------------------------------------------------------------------ E2
@dataclass
class LumpedCan:
    C: float              # J/K (water + can)
    A_side: float         # m2
    A_top: float          # m2
    height: float         # m
    diameter: float       # m (top-plate length is A/P = diameter / 4)
    T_air: float          # K
    T_env: float          # K (surrounding surfaces)
    h_in: float = 300.0   # W/(m2 K), water to inner wall (sets the water-to-surface drop)

    def _flux(self, Ts, m_h, eps, L, nz):
        h = m_h * h_natural(Ts, self.T_air, L, nz)
        return h * (Ts - self.T_air) + eps * SIGMA * (Ts ** 4 - self.T_env ** 4)

    def surfaces(self, Tw, m_h, eps):
        """Outer side and top surface temperatures for water temperature Tw (fixed point; the loss
        conductance is small next to h_in, so it contracts quickly)."""
        Ts = Tw.copy()
        Tt = Tw.copy()
        for _ in range(6):
            Ts = Tw - self._flux(Ts, m_h, eps, self.height, 0.0) / self.h_in
            Tt = Tw - self._flux(Tt, m_h, eps, self.diameter / 4, 1.0) / self.h_in
        return Ts, Tt

    def local_surface(self, Tw, m_h, eps_local):
        """Side-wall surface temperature of a patch with its own emissivity (e.g. the tape band the
        camera looks at), which radiates more and so sits further below the water temperature."""
        Ts = np.array(Tw, dtype=float, copy=True)
        for _ in range(6):
            Ts = Tw - self._flux(Ts, m_h, eps_local, self.height, 0.0) / self.h_in
        return Ts

    def rate(self, Tw, m_h, eps):
        Ts, Tt = self.surfaces(Tw, m_h, eps)
        q = (self.A_side * self._flux(Ts, m_h, eps, self.height, 0.0)
             + self.A_top * self._flux(Tt, m_h, eps, self.diameter / 4, 1.0))
        return -q / self.C

    def simulate(self, T0, t, m_h, eps, dt=5.0, eps_obs=None):
        """RK4 on a fixed grid, sampled at times t (s). Returns (water, observed-surface) temperatures,
        where the observed surface is the side wall, or a patch of emissivity eps_obs if given.
        m_h and eps may be arrays (broadcast)."""
        m_h, eps = np.broadcast_arrays(np.asarray(m_h, float), np.asarray(eps, float))
        T = np.full(m_h.shape, float(T0))
        t = np.asarray(t, float)
        Tw_out = np.empty(m_h.shape + (len(t),))
        Ts_out = np.empty_like(Tw_out)
        tt, k = 0.0, 0
        while k < len(t):
            while k < len(t) and t[k] <= tt + 1e-9:
                Tw_out[..., k] = T
                Ts_out[..., k] = (self.surfaces(T, m_h, eps)[0] if eps_obs is None
                                  else self.local_surface(T, m_h, eps_obs))
                k += 1
            if k >= len(t):
                break
            h = min(dt, t[k] - tt)
            k1 = self.rate(T, m_h, eps)
            k2 = self.rate(T + 0.5 * h * k1, m_h, eps)
            k3 = self.rate(T + 0.5 * h * k2, m_h, eps)
            k4 = self.rate(T + h * k3, m_h, eps)
            T = T + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            tt += h
        return Tw_out, Ts_out


def cooling_posterior(model, T0, t_cam, y_cam, t_ref, y_ref, m_h_grid, eps_grid, sd_noise=0.05,
                      sd_offset=1.0, sd_ref=0.3, use_camera=True, use_reference=True, eps_tape=0.95,
                      T_refl=None, eps_set=0.95, band=DEFAULT_BAND):
    """Grid posterior over (m_h, eps). Camera data y_cam are tape-band apparent temperatures taken with
    emissivity setting eps_set; the model surface temperature is mapped to what that camera would
    report for tape of emissivity eps_tape. The constant camera offset ~ N(0, sd_offset^2) is integrated
    out analytically (Sherman-Morrison). Reference thermometer readings y_ref have sd_ref."""
    MH, EP = np.meshgrid(m_h_grid, eps_grid, indexing="ij")
    T_refl = model.T_env if T_refl is None else T_refl
    logp = np.zeros(MH.shape)
    if use_camera:
        Ts = model.simulate(T0, t_cam, MH, EP, eps_obs=eps_tape)[1]
        L = eps_tape * band.radiance(Ts) + (1 - eps_tape) * band.radiance(model.T_env)
        T_cam_model = band.temperature((L - (1 - eps_set) * band.radiance(T_refl)) / eps_set)
        r = y_cam - T_cam_model
        n = r.shape[-1]
        s2, b2 = sd_noise ** 2, sd_offset ** 2
        quad = (np.sum(r * r, -1) - b2 / (s2 + n * b2) * np.sum(r, -1) ** 2) / s2
        logp += -0.5 * quad
    if use_reference and len(t_ref):
        Tr = model.simulate(T0, t_ref, MH, EP)[0]
        logp += -0.5 * np.sum(((y_ref - Tr) / sd_ref) ** 2, -1)
    p = np.exp(logp - logp.max())
    p /= p.sum()
    mean = np.array([np.sum(p * MH), np.sum(p * EP)])
    sd = np.sqrt([np.sum(p * (MH - mean[0]) ** 2), np.sum(p * (EP - mean[1]) ** 2)])
    denom = sd[0] * sd[1]
    corr = np.sum(p * (MH - mean[0]) * (EP - mean[1])) / denom if denom > 0 else float("nan")
    return dict(p=p, mean=mean, sd=sd, corr=float(corr), MH=MH, EP=EP)
