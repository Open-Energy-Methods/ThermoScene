"""Triangle meshes built from simple primitives, with per-facet attributes.

Scene frame: x = east, y = north, z = up (metres). Every triangle is one thermal facet.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Mesh:
    V: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    F: np.ndarray = field(default_factory=lambda: np.zeros((0, 3), dtype=np.int64))
    material: list = field(default_factory=list)     # material name per facet
    obj: list = field(default_factory=list)          # object name per facet
    zone: list = field(default_factory=list)         # zone name per facet or None
    length: list = field(default_factory=list)       # characteristic length for convection, m
    tag: list = field(default_factory=list)          # free label (e.g. "hood", "tape")

    def add(self, V, F, material, obj, zone=None, length=1.0, tag=""):
        off = len(self.V)
        self.V = np.vstack([self.V, V])
        self.F = np.vstack([self.F, np.asarray(F, dtype=np.int64) + off])
        n = len(F)
        self.material += [material] * n
        self.obj += [obj] * n
        self.zone += [zone] * n
        self.length += [length] * n
        self.tag += [tag] * n
        return self

    def merge(self, other: "Mesh"):
        off = len(self.V)
        self.V = np.vstack([self.V, other.V])
        self.F = np.vstack([self.F, other.F + off])
        for a in ("material", "obj", "zone", "length", "tag"):
            getattr(self, a).extend(getattr(other, a))
        return self

    # ---------------------------------------------------------------- derived geometry
    def tri(self):
        return self.V[self.F[:, 0]], self.V[self.F[:, 1]], self.V[self.F[:, 2]]

    @property
    def centroids(self):
        a, b, c = self.tri()
        return (a + b + c) / 3

    @property
    def normals(self):
        a, b, c = self.tri()
        n = np.cross(b - a, c - a)
        return n / np.linalg.norm(n, axis=1, keepdims=True)

    @property
    def areas(self):
        a, b, c = self.tri()
        return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)

    def __len__(self):
        return len(self.F)


# ------------------------------------------------------------------------- primitives
def quad(o, u, v, nu=1, nv=1):
    """Grid of triangles over the parallelogram o + s u + t v; normal along u x v."""
    o, u, v = (np.asarray(x, dtype=float) for x in (o, u, v))
    s = np.linspace(0, 1, nu + 1)
    t = np.linspace(0, 1, nv + 1)
    S, T = np.meshgrid(s, t, indexing="ij")
    V = o + S[..., None] * u + T[..., None] * v
    V = V.reshape(-1, 3)
    idx = np.arange((nu + 1) * (nv + 1)).reshape(nu + 1, nv + 1)
    F = []
    for i in range(nu):
        for j in range(nv):
            a, b, c, d = idx[i, j], idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]
            F += [[a, b, c], [a, c, d]]
    return V, np.array(F)


def _n(length, h):
    return max(1, int(np.ceil(length / h)))


def box(mesh, center, size, material, obj, h=0.5, zone=None, faces=None, length=None, tags=None):
    """Axis-aligned box with outward normals. `faces` restricts to e.g. {"+z", "-x"};
    `material` may be a dict face -> material name."""
    c = np.asarray(center, dtype=float)
    sx, sy, sz = (0.5 * np.asarray(size, dtype=float))
    L = length if length is not None else float(max(size))
    spec = {
        "+x": (c + [sx, -sy, -sz], [0, 2 * sy, 0], [0, 0, 2 * sz]),
        "-x": (c + [-sx, -sy, -sz], [0, 0, 2 * sz], [0, 2 * sy, 0]),
        "+y": (c + [-sx, sy, -sz], [0, 0, 2 * sz], [2 * sx, 0, 0]),
        "-y": (c + [-sx, -sy, -sz], [2 * sx, 0, 0], [0, 0, 2 * sz]),
        "+z": (c + [-sx, -sy, sz], [2 * sx, 0, 0], [0, 2 * sy, 0]),
        "-z": (c + [-sx, -sy, -sz], [0, 2 * sy, 0], [2 * sx, 0, 0]),
    }
    for f, (o, u, v) in spec.items():
        if faces is not None and f not in faces:
            continue
        V, F = quad(o, u, v, _n(np.linalg.norm(u), h), _n(np.linalg.norm(v), h))
        m = material[f] if isinstance(material, dict) else material
        t = tags.get(f, "") if isinstance(tags, dict) else (tags or "")
        mesh.add(V, F, m, obj, zone, L, t)
    return mesh


def cylinder(mesh, base, radius, height, material, obj, n_theta=24, n_z=4, caps=("top", "bottom"),
             zone=None, axis="z", cap_material=None, tag_fn=None, length=None, cap_length=None):
    """Closed or open cylinder along +z (axis="z") or +y (axis="y", for wheels). Caps use the
    horizontal-plate length A/P = radius/2 unless cap_length is given."""
    th = np.linspace(0, 2 * np.pi, n_theta + 1)
    z = np.linspace(0, height, n_z + 1)
    TH, Z = np.meshgrid(th[:-1], z, indexing="ij")
    P = np.stack([radius * np.cos(TH), radius * np.sin(TH), Z], -1).reshape(-1, 3)
    idx = np.arange(n_theta * (n_z + 1)).reshape(n_theta, n_z + 1)
    Fs, tags = [], []
    for i in range(n_theta):
        i2 = (i + 1) % n_theta
        for j in range(n_z):
            a, b, c, d = idx[i, j], idx[i2, j], idx[i2, j + 1], idx[i, j + 1]
            Fs += [[a, b, c], [a, c, d]]
            tg = tag_fn(0.5 * (th[i] + th[i + 1]), 0.5 * (z[j] + z[j + 1])) if tag_fn else ""
            tags += [tg, tg]
    V = P
    F = np.array(Fs)
    L = length if length is not None else float(max(2 * radius, height))
    def place(Vl):
        if axis == "y":       # rotate z-axis onto y
            Vl = Vl[:, [0, 2, 1]] * [1, 1, 1]
        return Vl + np.asarray(base, dtype=float)
    off = len(mesh.V)
    mesh.V = np.vstack([mesh.V, place(V)])
    mesh.F = np.vstack([mesh.F, F + off])
    mesh.material += [material] * len(F)
    mesh.obj += [obj] * len(F)
    mesh.zone += [zone] * len(F)
    mesh.length += [L] * len(F)
    mesh.tag += tags
    cm = cap_material or material
    for cap in caps:
        zc = height if cap == "top" else 0.0
        ring = np.stack([radius * np.cos(th[:-1]), radius * np.sin(th[:-1]), np.full(n_theta, zc)], -1)
        Vc = np.vstack([[0, 0, zc], ring])
        Fc = np.array([[0, 1 + i, 1 + (i + 1) % n_theta] for i in range(n_theta)])
        if cap == "bottom":
            Fc = Fc[:, [0, 2, 1]]
        mesh.add(place(Vc), Fc, cm, obj, zone, radius / 2 if cap_length is None else cap_length, cap)
    if axis == "y":            # axis swap mirrors the mesh: restore outward orientation
        k = len(F) + len(caps) * n_theta
        mesh.F[-k:] = mesh.F[-k:][:, [0, 2, 1]]
    return mesh
