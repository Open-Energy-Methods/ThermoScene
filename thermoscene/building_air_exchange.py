"""Prescribed sensible air exchange and convective gains for buildings.

Fixed ACH per zone, fixed dry-air properties, no moisture, infiltration model,
heat recovery or fan power. Positive losses denote heat leaving the building.
"""
from dataclasses import dataclass, replace
from collections.abc import Mapping

import numpy as np

from .building_network import ThermalNetwork
from .building_transient import TransientSolver, _scalar, _vector
from .building_control import HeatingController, HeatingStep


def _zone_values(network, values, label, *, positive=False):
    if not isinstance(values, Mapping) or set(values) != set(network.zone_ids):
        raise ValueError(f'{label} must map exactly the network zone IDs')
    a = np.array([_scalar(values[z], label, positive=positive) for z in network.zone_ids])
    if np.any(a < 0):
        raise ValueError(f'{label} cannot be negative')
    a.flags.writeable = False
    return a


def floor_area_gains(network, area_m2_by_zone, intensity_W_m2):
    """Constant purely convective heat gains in network zone order, watts."""
    area = _zone_values(network, area_m2_by_zone, 'floor area', positive=True)
    intensity = _scalar(intensity_W_m2, 'gain intensity')
    if intensity < 0:
        raise ValueError('Negative gain intensity')
    gains = area*intensity
    if not np.isfinite(gains).all():
        raise ValueError('Nonfinite heat gains')
    gains.flags.writeable = False
    return gains


@dataclass(frozen=True)
class SensibleEnergyLedger:
    heating_J: float
    internal_gain_J: float
    envelope_loss_J: float
    ground_loss_J: float
    ventilation_loss_J: float
    storage_change_J: float
    balance_residual_J: float
    zone_ventilation_loss_J: np.ndarray


@dataclass(frozen=True)
class BuildingAirStep:
    control: HeatingStep
    energy: SensibleEnergyLedger


class AirExchangeModel:
    """Couple fixed ventilation conductances to a base ThermalNetwork.

    Use a single augmented factorization; the original envelope is unchanged.
    Zone IDs, not dict order, define the alignment of volume and ACH data.
    Separate ventilation outdoor forcing is supported by an affine source
    correction, which is not counted as an internal gain in the ledger.
    """
    def __init__(self, network: ThermalNetwork, volume_m3_by_zone, *,
                 ach=0., density_kg_m3=1.2, cp_J_kgK=1005., method='exact'):
        if not isinstance(network, ThermalNetwork):
            raise ValueError('Expected ThermalNetwork')
        self.network = network
        self.volume_m3 = _zone_values(network, volume_m3_by_zone, 'volume', positive=True)
        rates = ach if isinstance(ach, Mapping) else {z: ach for z in network.zone_ids}
        self.ach = _zone_values(network, rates, 'ACH')
        self.density_kg_m3 = _scalar(density_kg_m3, 'density', positive=True)
        self.cp_J_kgK = _scalar(cp_J_kgK, 'specific heat', positive=True)
        self.flow_m3_s = self.volume_m3*self.ach/3600
        self.H_W_K = self.flow_m3_s*self.density_kg_m3*self.cp_J_kgK
        if not np.isfinite(self.H_W_K).all():
            raise ValueError('Nonfinite ventilation conductance')
        self.flow_m3_s.flags.writeable = False
        self.H_W_K.flags.writeable = False
        h = np.zeros_like(network.C); h[:len(network.zone_ids)] = self.H_W_K
        K = network.K + np.diag(h); O = network.O + h
        R = network.reduced_K + np.diag(self.H_W_K); ro = network.reduced_O + self.H_W_K
        for a in (K, O, R, ro):
            a.flags.writeable = False
        self.solver = TransientSolver(replace(network, K=K, O=O, reduced_K=R,
                                               reduced_O=ro, source_sha256=None), method)
        self.controller = HeatingController(self.solver)

    def step(self, temperature_C, dt_s, outdoor_C, ground_C, target_C, *,
             ventilation_outdoor_C=None, zone_gain_W=None, capacity_W=None):
        """Heating-only interval; use .energy for physical heat accounting.

        The nested control object uses the augmented numerical network and
        its gain term includes the forcing correction if temperatures differ.
        The separate physical ledger never counts that correction as a gain.
        """
        dt = _scalar(dt_s, 'dt_s', positive=True)
        out = _scalar(outdoor_C, 'outdoor_C')
        vent = out if ventilation_outdoor_C is None else _scalar(ventilation_outdoor_C, 'ventilation_outdoor_C')
        ground = _scalar(ground_C, 'ground_C')
        nz = len(self.network.zone_ids)
        gains = np.zeros(nz) if zone_gain_W is None else _vector(zone_gain_W, nz, 'zone_gain_W')
        if np.any(gains < 0):
            raise ValueError('Internal gains must be nonnegative')
        correction = self.H_W_K*(vent-out)
        control = self.controller.step(temperature_C, dt, out, ground, target_C,
                                       capacity_W=capacity_W, zone_gain_W=gains+correction)
        thermal = control.thermal
        I = thermal.integral_C_s
        envelope = float(self.network.O@(I-dt*out))
        soil = float(self.network.G@(I-dt*ground))
        zone_vent = self.H_W_K*(I[:nz]-dt*vent)
        ventilation = float(zone_vent.sum())
        gain = float(gains.sum()*dt)
        storage = thermal.storage_change_J
        residual = storage+envelope+soil+ventilation-control.heating_J-gain
        if not np.isfinite([envelope,soil,ventilation,gain,storage,residual]).all():
            raise ValueError('Nonfinite energy ledger')
        zone_vent.flags.writeable = False
        ledger = SensibleEnergyLedger(control.heating_J, gain, envelope, soil,
                                      ventilation, storage, float(residual), zone_vent)
        return BuildingAirStep(control, ledger)
