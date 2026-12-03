"""Surface and layer properties.

Property values are representative textbook-range values chosen for demonstration; each scene
documents its choices. Emissivities and absorptivities are exactly the quantities the calibration
module is meant to replace with values fitted to camera recordings.
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Layer:
    thickness: float      # m
    k: float              # W/(m K)
    rho: float            # kg/m3
    cp: float             # J/(kg K)
    segments: int = 4     # finite-volume segments through the layer


@dataclass(frozen=True)
class Material:
    name: str
    layers: tuple         # outer surface first
    alpha_solar: float    # shortwave absorptivity
    eps_lw: float         # broadband longwave emissivity (thermal model)
    eps_band: float       # 8-14 um band emissivity (rendering); often close to eps_lw
    specular: float = 0.0  # fraction of band reflection that is mirror-like (rest diffuse)
    back: str = "adiabatic"  # "adiabatic", "convective" or "zone"
    h_back: float = 0.0   # W/(m2 K) on the back face when convective/zone
    T_back: float = 293.15  # K, fixed back temperature for "convective"

    @property
    def n_nodes(self):
        return sum(l.segments for l in self.layers) + 1


# ---------------------------------------------------------------------------------- library
def _m(name, layers, a, e, eb=None, spec=0.0, **kw):
    return Material(name, tuple(layers), a, e, e if eb is None else eb, spec, **kw)


STEEL_PAINTED_DARK = _m("painted steel, dark", [Layer(0.0008, 45.0, 7850, 470, 2)], 0.90, 0.90, spec=0.15,
                        back="zone", h_back=4.0)
STEEL_PAINTED_LIGHT = _m("painted steel, light", [Layer(0.0008, 45.0, 7850, 470, 2)], 0.35, 0.90, spec=0.15,
                         back="zone", h_back=4.0)
GLASS = _m("glass", [Layer(0.004, 1.0, 2500, 840, 2)], 0.15, 0.84, spec=0.6, back="zone", h_back=4.0)
RUBBER = _m("tyre rubber", [Layer(0.010, 0.2, 1100, 2000, 3)], 0.90, 0.94, back="adiabatic")
ASPHALT = _m("asphalt over soil", [Layer(0.05, 0.75, 2300, 920, 5), Layer(0.95, 1.0, 1800, 1000, 10)],
             0.90, 0.93, back="convective", h_back=1e3, T_back=283.15)
CONCRETE_WALL = _m("concrete wall, insulated", [Layer(0.15, 1.4, 2300, 880, 6), Layer(0.10, 0.04, 30, 1400, 4),
                                                Layer(0.012, 0.25, 900, 1000, 1)],
                   0.65, 0.92, back="convective", h_back=7.7, T_back=294.15)
ROOF_MEMBRANE = _m("flat roof, dark membrane", [Layer(0.005, 0.2, 1100, 1500, 2), Layer(0.20, 0.035, 30, 1400, 6),
                                                Layer(0.20, 1.4, 2300, 880, 4)],
                   0.90, 0.90, back="convective", h_back=10.0, T_back=294.15)
ALUMINIUM_BARE = _m("aluminium, bare", [Layer(0.0002, 205.0, 2700, 900, 1)], 0.15, 0.05, spec=0.9,
                    back="zone", h_back=300.0)
BLACK_TAPE_ON_AL = _m("black tape on aluminium", [Layer(0.00015, 0.2, 1200, 1500, 1), Layer(0.0002, 205.0, 2700, 900, 1)],
                      0.95, 0.95, spec=0.05, back="zone", h_back=300.0)
TABLE_TOP = _m("wooden table top", [Layer(0.02, 0.15, 600, 1600, 6)], 0.6, 0.90, back="convective", h_back=3.0,
               T_back=294.15)

LIBRARY = {m.name: m for m in [STEEL_PAINTED_DARK, STEEL_PAINTED_LIGHT, GLASS, RUBBER, ASPHALT, CONCRETE_WALL,
                               ROOF_MEMBRANE, ALUMINIUM_BARE, BLACK_TAPE_ON_AL, TABLE_TOP]}


@dataclass
class Zone:
    """A lumped interior air or liquid volume (car cabin, room, can of water)."""
    name: str
    capacity: float       # J/K
    T0: float             # K
    q_internal: float = 0.0   # W of internal heat input
    loss_UA: float = 0.0  # W/K extra loss path to T_air (leakage, ventilation)
    meta: dict = field(default_factory=dict)
