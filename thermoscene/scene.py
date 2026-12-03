"""A scene: mesh + materials + zones + environment, stepped through time.

Static ray work (hemisphere view rays per facet) is done once; sun shadows are cast per step.
"""
from __future__ import annotations

import numpy as np

from .materials import LIBRARY, Zone
from .radiometry import SIGMA
from .raycast import Tracer, cosine_hemisphere, frame
from .thermal import FacetThermalModel

SKY, FAR_GROUND = -1, -2


class Scene:
    def __init__(self, mesh, zones=(), T0=293.15, n_view_rays=128, library=None, seed=0):
        lib = dict(LIBRARY if library is None else library)
        self.mesh = mesh
        names = sorted(set(mesh.material))
        self.materials = [lib[n] for n in names]
        self.mat_index = np.array([names.index(n) for n in mesh.material])
        self.zones = list(zones)
        znames = [z.name for z in self.zones]
        self.zone_index = np.array([znames.index(z) if z is not None else -1 for z in mesh.zone])
        self.C = mesh.centroids
        self.N = mesh.normals
        self.A = mesh.areas
        self.tracer = Tracer(mesh)
        self.offset = 1e-5 * max(1.0, float(np.ptp(mesh.V)))
        self.model = FacetThermalModel(self.materials, self.mat_index, self.A, self.N,
                                       np.array(mesh.length), self.zone_index, self.zones, T0)
        self._view_rays(n_view_rays, seed)
        self.alpha_s = np.array([m.alpha_solar for m in self.materials])[self.mat_index]
        self.eps_band = np.array([m.eps_band for m in self.materials])[self.mat_index]
        self.specular = np.array([m.specular for m in self.materials])[self.mat_index]
        self.time = 0.0

    # ------------------------------------------------------------------------- static rays
    def _view_rays(self, K, seed):
        rng = np.random.default_rng(seed)
        local = cosine_hemisphere(K)
        t, b, n = frame(self.N)
        # random rotation about the normal per facet, to decorrelate the sample pattern
        ang = rng.uniform(0, 2 * np.pi, len(self.N))
        ca, sa = np.cos(ang)[:, None], np.sin(ang)[:, None]
        t2, b2 = ca * t + sa * b, -sa * t + ca * b
        dirs = (local[None, :, 0:1] * t2[:, None, :] + local[None, :, 1:2] * b2[:, None, :]
                + local[None, :, 2:3] * n[:, None, :])
        F = len(self.N)
        orig = np.repeat(self.C + self.offset * self.N, K, axis=0)
        _, hit = self.tracer.closest(orig, dirs.reshape(-1, 3))
        hit = hit.reshape(F, K)
        up = dirs[..., 2] > 0
        hit = np.where(hit >= 0, hit, np.where(up, SKY, FAR_GROUND))
        self.view_hit = hit
        self.view_dir_z = dirs[..., 2]
        self.F_sky = np.mean(hit == SKY, axis=1)
        self.F_far = np.mean(hit == FAR_GROUND, axis=1)

    # ------------------------------------------------------------------------------ inputs
    def sunlit_fraction(self, sun_dir, samples=4):
        """Fraction of each facet lit by the sun, from `samples` points per triangle."""
        if sun_dir is None:
            return np.zeros(len(self.N))
        a, b, c = self.mesh.tri()
        w = np.array([[1 / 3, 1 / 3, 1 / 3], [2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]])[:samples]
        lit = np.zeros(len(self.N))
        facing = (self.N @ sun_dir) > 0
        for wi in w:
            p = wi[0] * a + wi[1] * b + wi[2] * c + self.offset * self.N
            blocked = self.tracer.blocked(p, np.tile(sun_dir, (len(p), 1)))
            lit += (~blocked) & facing
        return lit / len(w)

    def longwave_irradiation(self, weather):
        """G_lw per facet (W/m2): mean over hemisphere rays of sigma T^4 of what each ray sees."""
        Tsurf = self.model.surface_T
        e_sky = SIGMA * weather.sky_T() ** 4
        e_gnd = SIGMA * weather.ground_T() ** 4
        hit = self.view_hit
        e = np.where(hit >= 0, SIGMA * Tsurf[np.maximum(hit, 0)] ** 4, np.where(hit == SKY, e_sky, e_gnd))
        return e.mean(axis=1)

    def absorbed_solar(self, weather, lit=None):
        if weather.sun_dir is None or weather.ghi <= 0:
            return np.zeros(len(self.N)), np.zeros(len(self.N))
        lit = self.sunlit_fraction(weather.sun_dir) if lit is None else lit
        cosi = np.maximum(self.N @ weather.sun_dir, 0.0)
        q = self.alpha_s * (weather.dni * cosi * lit + weather.dhi * self.F_sky
                            + weather.albedo_env * weather.ghi * (1 - self.F_sky))
        return q, lit

    # -------------------------------------------------------------------------------- step
    def step(self, dt, weather, vehicle_speed=None, q_surface=None):
        """vehicle_speed: dict object-name -> speed (m/s) added to the wind for that object's facets."""
        U = np.full(len(self.N), float(weather.wind))
        if vehicle_speed:
            objs = np.array(self.mesh.obj)
            for name, v in vehicle_speed.items():
                U[objs == name] = np.hypot(weather.wind, v)
        qsol, lit = self.absorbed_solar(weather)
        G = self.longwave_irradiation(weather)
        self.model.step(dt, weather.T_air, qsol, G, U, q_surface=q_surface)
        self.time += dt
        self.last = dict(q_solar=qsol, lit=lit, G_lw=G, U=U)
        return self.model.surface_T

    @property
    def T(self):
        return self.model.surface_T
