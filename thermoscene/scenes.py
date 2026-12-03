"""Demonstration scenes: a parked car on asphalt, a building, and a can of hot water on a table.

Geometry is deliberately generic and coarse (boxes and cylinders); it exists to exercise the
physics and rendering, not to represent any particular vehicle or structure.
"""
from __future__ import annotations

from .geometry import Mesh, box, cylinder, quad
from .materials import Zone


def graded_ground(mesh, half, inner, h_fine, h_coarse, material="asphalt over soil", length=None):
    """Square ground plane [-half, half]^2 at z = 0 with a finely meshed inner rectangle
    inner = (x0, x1, y0, y1) for sharp shadows near the objects, coarse elsewhere."""
    x0, x1, y0, y1 = inner
    L = 2 * half if length is None else length
    def patch(xa, xb, ya, yb, h):
        if xb - xa <= 0 or yb - ya <= 0:
            return
        nx, ny = max(1, round((xb - xa) / h)), max(1, round((yb - ya) / h))
        V, F = quad((xa, ya, 0.0), (xb - xa, 0, 0), (0, yb - ya, 0), nx, ny)
        mesh.add(V, F, material, "ground", None, L, "ground")
    patch(x0, x1, y0, y1, h_fine)
    patch(-half, half, -half, y0, h_coarse)
    patch(-half, half, y1, half, h_coarse)
    patch(-half, x0, y0, y1, h_coarse)
    patch(x1, half, y0, y1, h_coarse)
    return mesh


def car_on_asphalt(ground=24.0, h=0.35, paint="painted steel, dark"):
    m = Mesh()
    # asphalt: 0.4 m facets in a 9 x 7 m patch around the car, 2 m facets out to +/- ground/2
    graded_ground(m, ground / 2, (-4.5, 4.5, -3.5, 3.5), 0.4, 2.0, length=ground)
    # lower body: 4.5 x 1.8 x 0.75 m, 0.2 m above the road; front (+x) carries the bonnet
    box(m, (0, 0, 0.575), (4.5, 1.8, 0.75), paint, "car", h=h, zone="cabin", length=4.5,
        tags={"+z": "body_top"})
    # cabin: 2.4 x 1.6 x 0.55 m; roof painted, sides glass
    box(m, (-0.3, 0, 1.225), (2.4, 1.6, 0.55),
        {"+z": paint, "-z": paint, "+x": "glass", "-x": "glass", "+y": "glass", "-y": "glass"},
        "car", h=h, zone="cabin", length=4.5, faces={"+z", "+x", "-x", "+y", "-y"}, tags={"+z": "roof"})
    for x in (-1.4, 1.4):
        for y in (-0.95, 0.75):
            cylinder(m, (x, y, 0.33), 0.33, 0.2, "tyre rubber", "car", n_theta=12, n_z=1, axis="y",
                     caps=("top", "bottom"), length=0.66)
    zones = [Zone("cabin", capacity=60e3, T0=288.15, loss_UA=10.0)]
    return m, zones


def building(size=(12.0, 8.0, 6.0), h=1.0, ground=40.0):
    m = Mesh()
    graded_ground(m, ground / 2, (-13.0, 13.0, -11.0, 11.0), 1.0, 4.0, length=ground)
    sx, sy, sz = size
    box(m, (0, 0, sz / 2), size, {"+x": "concrete wall, insulated", "-x": "concrete wall, insulated",
                                  "+y": "concrete wall, insulated", "-y": "concrete wall, insulated",
                                  "+z": "flat roof, dark membrane"},
        "building", h=h, faces={"+x", "-x", "+y", "-y", "+z"}, length=max(size))
    return m, []


def can_with_tape(radius=0.033, height=0.115, T_water=333.15, h_table=0.6):
    """A drinks can of hot water on a table; a band of black tape around the middle."""
    m = Mesh()
    box(m, (0, 0, -0.01), (h_table, h_table, 0.02), "wooden table top", "table", h=0.05, faces={"+z"},
        length=h_table)

    def tag(theta, z):
        return "tape" if 0.035 < z < 0.075 else "metal"
    cylinder(m, (0, 0, 0.0005), radius, height, "aluminium, bare", "can", n_theta=36, n_z=12,
             zone="water", caps=("top",), tag_fn=tag, length=height)
    # repaint the tape band
    for i, t in enumerate(m.tag):
        if t == "tape":
            m.material[i] = "black tape on aluminium"
    water = 0.33 * 4186.0
    zones = [Zone("water", capacity=water, T0=T_water)]
    return m, zones
