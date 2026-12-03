"""Brute-force Moller-Trumbore ray casting, compiled with numba and parallel over rays.

Adequate for scenes of a few thousand triangles; a BVH (or the GPU in a game engine) is the path to
larger scenes.
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

EPS = 1e-9


@njit(cache=True, fastmath=False)
def _hit(o, d, v0, e1, e2, tmin, tmax):
    p0 = d[1] * e2[2] - d[2] * e2[1]
    p1 = d[2] * e2[0] - d[0] * e2[2]
    p2 = d[0] * e2[1] - d[1] * e2[0]
    det = e1[0] * p0 + e1[1] * p1 + e1[2] * p2
    if abs(det) < EPS:
        return -1.0
    inv = 1.0 / det
    s0 = o[0] - v0[0]; s1 = o[1] - v0[1]; s2 = o[2] - v0[2]
    u = (s0 * p0 + s1 * p1 + s2 * p2) * inv
    if u < 0.0 or u > 1.0:
        return -1.0
    q0 = s1 * e1[2] - s2 * e1[1]
    q1 = s2 * e1[0] - s0 * e1[2]
    q2 = s0 * e1[1] - s1 * e1[0]
    v = (d[0] * q0 + d[1] * q1 + d[2] * q2) * inv
    if v < 0.0 or u + v > 1.0:
        return -1.0
    t = (e2[0] * q0 + e2[1] * q1 + e2[2] * q2) * inv
    if t < tmin or t > tmax:
        return -1.0
    return t


@njit(parallel=True, cache=True)
def closest_hits(orig, dirs, v0, e1, e2, tmin):
    """For each ray return (t, triangle index); index -1 when the ray escapes."""
    R = orig.shape[0]
    T = np.full(R, np.inf)
    I = np.full(R, -1, dtype=np.int64)
    for r in prange(R):
        best = np.inf
        bi = -1
        for k in range(v0.shape[0]):
            t = _hit(orig[r], dirs[r], v0[k], e1[k], e2[k], tmin, best)
            if t > 0.0 and t < best:
                best = t
                bi = k
        T[r] = best
        I[r] = bi
    return T, I


@njit(parallel=True, cache=True)
def occluded(orig, dirs, v0, e1, e2, tmin, tmax):
    """Boolean per ray: does anything block it within (tmin, tmax)?"""
    R = orig.shape[0]
    out = np.zeros(R, dtype=np.bool_)
    for r in prange(R):
        for k in range(v0.shape[0]):
            if _hit(orig[r], dirs[r], v0[k], e1[k], e2[k], tmin, tmax) > 0.0:
                out[r] = True
                break
    return out


class Tracer:
    def __init__(self, mesh):
        a, b, c = mesh.tri()
        self.v0 = np.ascontiguousarray(a)
        self.e1 = np.ascontiguousarray(b - a)
        self.e2 = np.ascontiguousarray(c - a)

    def closest(self, orig, dirs, tmin=1e-6):
        return closest_hits(np.ascontiguousarray(orig, dtype=np.float64),
                            np.ascontiguousarray(dirs, dtype=np.float64), self.v0, self.e1, self.e2, tmin)

    def blocked(self, orig, dirs, tmin=1e-6, tmax=np.inf):
        return occluded(np.ascontiguousarray(orig, dtype=np.float64),
                        np.ascontiguousarray(dirs, dtype=np.float64), self.v0, self.e1, self.e2, tmin, tmax)


# ------------------------------------------------------------------ hemisphere sampling
def hammersley(n):
    i = np.arange(n)
    rev = np.zeros(n)
    f, k = 0.5, i.copy()
    while np.any(k > 0):
        rev += f * (k & 1)
        k >>= 1
        f *= 0.5
    return (i + 0.5) / n, rev


def cosine_hemisphere(n, rng=None):
    """n cosine-weighted unit directions about +z (Hammersley points, Malley's method)."""
    u1, u2 = hammersley(n)
    r = np.sqrt(u1)
    phi = 2 * np.pi * u2
    return np.stack([r * np.cos(phi), r * np.sin(phi), np.sqrt(np.maximum(0.0, 1 - u1))], -1)


def frame(nrm):
    """Orthonormal tangent frames (t, b, n) for each normal."""
    n = nrm / np.linalg.norm(nrm, axis=1, keepdims=True)
    a = np.where(np.abs(n[:, [2]]) < 0.9, [[0.0, 0.0, 1.0]], [[1.0, 0.0, 0.0]])
    t = np.cross(a, n)
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    b = np.cross(n, t)
    return t, b, n
