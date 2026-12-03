"""Real-time-capable facet thermal model.

Every facet carries a 1-D layered wall (vertex-centred finite volumes, node 0 on the exposed
surface). Each time step is backward Euler; the surface T^4 term is linearised and iterated
(Newton). Facets that bound a lumped zone (car cabin, room, liquid in a can) are coupled to it
implicitly: each facet system is solved for two right-hand sides, T = T_a + T_zone * T_b, which
reduces the zone balance to one scalar equation per zone. Energy is conserved to the Newton
tolerance, and the step is unconditionally stable.

Surface balance on the exposed face of facet i (W/m2, positive into the wall):
    alpha_s [DNI cos(theta_i) f_lit + DHI F_sky + rho_env GHI (1 - F_sky)]
  + eps (G_lw - sigma T0^4) + h (T_air - T0) + q_surface
with G_lw = sigma * mean over hemisphere rays of T_hit^4 (sky, far ground, or the facet that a ray hits,
treated as black at its previous-step temperature).
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

from .convection import h_combined
from .radiometry import SIGMA


@njit(parallel=True, cache=True)
def solve_tridiag_batch(lower, upper, diag, rhs):
    """Thomas algorithm for many systems sharing sub/super diagonals (length M-1) but with their
    own main diagonal and right-hand side (N x M). rhs may have a trailing dimension of 2."""
    N, M = diag.shape
    K = rhs.shape[2]
    out = np.empty_like(rhs)
    for i in prange(N):
        cp = np.empty(M)
        dp = np.empty((M, K))
        b = diag[i, 0]
        cp[0] = upper[0] / b if M > 1 else 0.0
        for k in range(K):
            dp[0, k] = rhs[i, 0, k] / b
        for j in range(1, M):
            den = diag[i, j] - lower[j - 1] * cp[j - 1]
            cp[j] = upper[j] / den if j < M - 1 else 0.0
            for k in range(K):
                dp[j, k] = (rhs[i, j, k] - lower[j - 1] * dp[j - 1, k]) / den
        for k in range(K):
            out[i, M - 1, k] = dp[M - 1, k]
        for j in range(M - 2, -1, -1):
            for k in range(K):
                out[i, j, k] = dp[j, k] - cp[j] * out[i, j + 1, k]
    return out


def discretise(material):
    """Per-unit-area node capacities (J/m2K) and segment conductances (W/m2K)."""
    caps, conds = [0.0], []
    for L in material.layers:
        dx = L.thickness / L.segments
        for _ in range(L.segments):
            c = L.rho * L.cp * dx
            caps[-1] += 0.5 * c
            caps.append(0.5 * c)
            conds.append(L.k / dx)
    return np.array(caps), np.array(conds)


class FacetThermalModel:
    def __init__(self, materials, mat_index, areas, normals, lengths, zone_index, zones, T0):
        """materials: list of Material; mat_index: (F,) int; zone_index: (F,) int (-1 = none);
        zones: list of Zone; T0: initial temperature (scalar or (F,))."""
        self.materials = materials
        self.mat = np.asarray(mat_index)
        self.area = np.asarray(areas, dtype=float)
        self.nz = np.asarray(normals, dtype=float)[:, 2]
        self.L = np.asarray(lengths, dtype=float)
        self.zone = np.asarray(zone_index)
        self.zones = zones
        self.Tz = np.array([z.T0 for z in zones], dtype=float)
        self.groups = []
        T0 = np.broadcast_to(np.asarray(T0, dtype=float), self.mat.shape)
        for m, mat in enumerate(materials):
            idx = np.where(self.mat == m)[0]
            if len(idx) == 0:
                continue
            C, G = discretise(mat)
            M = len(C)
            lower = -G.copy()
            upper = -G.copy()
            base_diag = np.zeros(M)
            base_diag[:-1] += G
            base_diag[1:] += G
            self.groups.append(dict(m=m, mat=mat, idx=idx, C=C, G=G, lower=lower, upper=upper,
                                    base_diag=base_diag, T=np.tile(T0[idx][:, None], (1, M))))
        self.surface_T = T0.copy()
        self.last = {}

    # ------------------------------------------------------------------------------ helpers
    def back_T(self):
        out = np.empty(len(self.mat))
        for g in self.groups:
            out[g["idx"]] = g["T"][:, -1]
        return out

    def stored_energy(self):
        """Wall plus zone energy relative to 0 K (J)."""
        E = sum(float(np.sum(self.area[g["idx"]][:, None] * g["C"][None, :] * g["T"])) for g in self.groups)
        return E + float(sum(z.capacity * t for z, t in zip(self.zones, self.Tz)))

    # ---------------------------------------------------------------------------------- step
    def step(self, dt, T_air, q_solar_abs, G_lw, U_rel, q_surface=None, h_override=None,
             newton_tol=1e-7, newton_max=8):
        """Advance by dt (s). Arrays are per facet: absorbed solar (W/m2), longwave irradiation
        G_lw (W/m2), relative air speed U_rel (m/s), optional extra surface flux q_surface (W/m2).
        h_override fixes the exterior convection coefficient (used in verification)."""
        nF = len(self.mat)
        T_air_f = np.broadcast_to(np.asarray(T_air, dtype=float), (nF,))
        qs = np.zeros(nF) if q_surface is None else np.asarray(q_surface, dtype=float)
        T0_old = self.surface_T
        h = (np.broadcast_to(np.asarray(h_override, dtype=float), (nF,)).copy() if h_override is not None
             else h_combined(T0_old, T_air_f, U_rel, self.L, self.nz))
        eps = np.array([self.materials[m].eps_lw for m in self.mat])
        nZ = len(self.zones)
        T_air_mean = float(np.mean(T_air_f))
        # assemble the linear parts once
        parts = []
        for g in self.groups:
            idx, mat = g["idx"], g["mat"]
            n, M = len(idx), len(g["C"])
            Cdt = g["C"] / dt
            diag0 = np.tile(g["base_diag"] + Cdt, (n, 1))
            rhs0 = g["T"] * Cdt
            diag0[:, 0] += h[idx]
            rhs0[:, 0] += q_solar_abs[idx] + eps[idx] * G_lw[idx] + h[idx] * T_air_f[idx] + qs[idx]
            zrhs = np.zeros((n, M))
            if mat.back == "convective":
                diag0[:, -1] += mat.h_back
                rhs0[:, -1] += mat.h_back * mat.T_back
            elif mat.back == "zone":
                diag0[:, -1] += mat.h_back
                zrhs[:, -1] = mat.h_back
            parts.append((diag0, rhs0, zrhs))
        # Newton on the T^4 term, with the zone balance solved implicitly inside each iteration
        Ts_lin = T0_old.copy()
        Tz_new = self.Tz.copy()
        for it in range(newton_max):
            sols = []
            for g, (diag0, rhs0, zrhs) in zip(self.groups, parts):
                idx = g["idx"]
                k = eps[idx] * SIGMA
                d = diag0.copy()
                r = rhs0.copy()
                d[:, 0] += 4 * k * Ts_lin[idx] ** 3
                r[:, 0] += 3 * k * Ts_lin[idx] ** 4
                sols.append(solve_tridiag_batch(g["lower"], g["upper"], d, np.stack([r, zrhs], -1)))
            if nZ:
                a_coef = np.array([z.capacity / dt + z.loss_UA for z in self.zones])
                b_rhs = np.array([z.capacity / dt * t + z.q_internal + z.loss_UA * T_air_mean
                                  for z, t in zip(self.zones, self.Tz)])
                for g, sol in zip(self.groups, sols):
                    if g["mat"].back != "zone":
                        continue
                    hb = g["mat"].h_back
                    A = self.area[g["idx"]]
                    zi = self.zone[g["idx"]]
                    np.add.at(a_coef, zi, A * hb * (1.0 - sol[:, -1, 1]))
                    np.add.at(b_rhs, zi, A * hb * sol[:, -1, 0])
                Tz_new = b_rhs / a_coef
            Ts_new = np.empty(nF)
            for g, sol in zip(self.groups, sols):
                zf = Tz_new[self.zone[g["idx"]]] if g["mat"].back == "zone" else 0.0
                Ts_new[g["idx"]] = sol[:, 0, 0] + zf * sol[:, 0, 1]
            change = np.max(np.abs(Ts_new - Ts_lin))
            Ts_lin = Ts_new
            if change < newton_tol:
                break
        self.last_newton = (it + 1, float(change))
        for g, sol in zip(self.groups, sols):
            T = sol[..., 0]
            if g["mat"].back == "zone":
                T = T + Tz_new[self.zone[g["idx"]]][:, None] * sol[..., 1]
            g["T"] = T
            self.surface_T[g["idx"]] = T[:, 0]
        # bookkeeping for the energy audit
        Ts = self.surface_T
        q_in = (q_solar_abs + eps * (G_lw - SIGMA * Ts ** 4) + h * (T_air_f - Ts) + qs)
        back = np.zeros(nF)
        for g in self.groups:
            mat = g["mat"]
            if mat.back == "convective":
                back[g["idx"]] = mat.h_back * (mat.T_back - g["T"][:, -1])
        zone_ext = (sum(z.q_internal + z.loss_UA * (float(np.mean(T_air_f)) - t)
                        for z, t in zip(self.zones, Tz_new)) if nZ else 0.0)
        self.Tz = Tz_new
        self.last = dict(h=h, q_in=q_in, external_power=float(np.sum(self.area * (q_in + back))) + zone_ext)
        return self.surface_T
