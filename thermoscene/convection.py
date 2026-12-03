"""External convection coefficients for facets.

Forced: average flat-plate correlation with a laminar leading section (Incropera et al., eq. 7.38,
Re_x,c = 5e5): Nu_L = (0.037 Re_L^0.8 - 871) Pr^(1/3), or 0.664 Re^0.5 Pr^(1/3) if fully laminar.
Natural: Churchill-Chu for vertical plates (Incropera eq. 9.26) and the horizontal-plate
correlations (eqs. 9.30-9.32). Combined as (h_F^3 + h_N^3)^(1/3) (mixed convection, Incropera
eq. 9.64 with n = 3). Air properties are evaluated once at 300 K (Incropera Table A.4), with beta = 1/T_film.
"""
from __future__ import annotations

import numpy as np

NU_AIR = 15.89e-6     # m2/s at 300 K
K_AIR = 0.0263        # W/(m K) at 300 K
PR_AIR = 0.707
G = 9.81


def h_forced(U, L):
    U = np.maximum(np.asarray(U, dtype=float), 1e-9)
    Re = U * L / NU_AIR
    lam = 0.664 * np.sqrt(Re) * PR_AIR ** (1 / 3)
    mix = (0.037 * Re ** 0.8 - 871.0) * PR_AIR ** (1 / 3)
    Nu = np.where(Re < 5e5, lam, mix)
    return Nu * K_AIR / L


def h_natural(T_s, T_air, L, nz):
    """nz: z-component of the outward facet normal (1 = facing up, -1 = facing down, 0 = vertical)."""
    T_s = np.asarray(T_s, dtype=float)
    dT = T_s - T_air
    Tf = 0.5 * (T_s + T_air)
    alpha = NU_AIR / PR_AIR
    Ra = G / Tf * np.abs(dT) * L ** 3 / (NU_AIR * alpha) + 1e-12
    vert = (0.825 + 0.387 * Ra ** (1 / 6) / (1 + (0.492 / PR_AIR) ** (9 / 16)) ** (8 / 27)) ** 2
    up_hot = np.where(Ra < 1e7, 0.54 * Ra ** 0.25, 0.15 * Ra ** (1 / 3))   # hot upper / cold lower surface
    down_hot = 0.52 * Ra ** 0.2                                              # hot lower / cold upper surface
    unstable = (nz > 0) & (dT > 0) | (nz < 0) & (dT < 0)
    horiz = np.where(unstable, up_hot, down_hot)
    w = np.clip(np.abs(nz), 0, 1)            # blend by orientation
    Nu = (1 - w) * vert + w * horiz
    return Nu * K_AIR / L


def h_combined(T_s, T_air, U, L, nz):
    hf = h_forced(U, L)
    hn = h_natural(T_s, T_air, L, nz)
    return (hf ** 3 + hn ** 3) ** (1 / 3)
