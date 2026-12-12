"""Unified civilian building sensible-energy simulation (EP06 network).

All forcing is constant within each control interval. Heating is an ideal
interval-end controller, not an equipment model. No cooling, solar, humidity,
heat recovery, or inferred weather/geometry. Time is local standard time.
"""
from dataclasses import dataclass, fields, asdict
from numbers import Integral
from pathlib import Path
import argparse
import hashlib
import json
import math

import numpy as np

from .building_network import ThermalNetwork, load_ep06_contract
from .building_transient import _scalar, _vector
from .building_control import daily_heating_schedule
from .building_weather import interval_forcing, load_weather, CALENDAR
from .building_air_exchange import AirExchangeModel, floor_area_gains, _zone_values

ENERGY_FIELDS = ('heating_J', 'internal_gain_J', 'envelope_loss_J',
                 'ground_loss_J', 'ventilation_loss_J', 'storage_change_J')


def _integer(x, name, minimum=1):
    if not isinstance(x, Integral) or isinstance(x, (bool, np.bool_)) or x < minimum:
        raise ValueError(f'Invalid {name}')
    return int(x)


@dataclass(frozen=True)
class SimulationConfig:
    dt_s: int = 3600
    ground_C: float = 10.
    ach: float = .6
    density_kg_m3: float = 1.2
    cp_J_kgK: float = 1005.
    gain_W_m2: float = 0.
    day_C: float = 20.
    night_C: float = 20.
    night_start_hour: int = 22
    night_end_hour: int = 6
    method: str = 'exact'
    ventilation_forcing: str = 'hourly_held'
    initialization: str = 'periodic'
    initial_outdoor_C: float = 0.
    max_cycles: int = 6
    closure_tolerance_K: float = .001
    # Optional fixed capacity allocated proportional to zone air volume.
    total_capacity_W: float | None = None

    def __post_init__(self):
        dt = _integer(self.dt_s, 'dt_s')
        if 3600 % dt:
            raise ValueError('Timestep must divide one hour')
        for name in ('ground_C', 'initial_outdoor_C', 'day_C', 'night_C'):
            _scalar(getattr(self, name), name)
        for name in ('ach', 'gain_W_m2', 'total_capacity_W'):
            v = getattr(self, name)
            if name == 'total_capacity_W' and v is None:
                continue
            if _scalar(v, name) < 0:
                raise ValueError(f'{name} must be nonnegative')
        for name in ('density_kg_m3', 'cp_J_kgK', 'closure_tolerance_K'):
            _scalar(getattr(self, name), name, positive=True)
        _integer(self.max_cycles, 'max_cycles')
        daily_heating_schedule(1, dt, 1, day_C=self.day_C, night_C=self.night_C,
                               night_start_hour=self.night_start_hour, night_end_hour=self.night_end_hour)
        if self.method not in ('exact', 'backward_euler'):
            raise ValueError('Unknown integration method')
        if self.initialization not in ('periodic', 'fixed'):
            raise ValueError('Unknown initialization method')
        if self.ventilation_forcing not in ('hourly_held', 'minute_endpoint_mean'):
            raise ValueError('Unknown ventilation forcing')
        if self.ventilation_forcing == 'minute_endpoint_mean' and dt % 60:
            raise ValueError('Interpolated forcing requires whole-minute timestep')

    @classmethod
    def from_dict(cls, data):
        if not isinstance(data, dict) or set(data) - {f.name for f in fields(cls)}:
            raise ValueError('Unknown configuration keys or invalid configuration')
        return cls(**data)


@dataclass(frozen=True)
class SimulationResult:
    config: SimulationConfig
    zone_ids: tuple
    initial_C: np.ndarray
    final_C: np.ndarray
    air_end_C: np.ndarray
    heating_W: np.ndarray
    target_C: np.ndarray
    endpoint_deficit_K: np.ndarray
    energy_J: np.ndarray
    outdoor_C: np.ndarray
    ventilation_outdoor_C: np.ndarray
    cycles_including_reported_period: int
    closure_K: float
    max_step_residual_J: float
    balance_residual_J: float
    storage_residual_J: float
    volume_m3: np.ndarray

    def summary(self):
        dt = self.config.dt_s
        totals = dict(zip((f[:-2]+'_kWh' for f in ENERGY_FIELDS),
                          [math.fsum(self.energy_J[:, i])/3.6e6 for i in range(len(ENERGY_FIELDS))]))
        q = self.heating_W.sum(axis=1)
        per_hour = 3600//dt
        totals.update(hours=len(q)*dt/3600,
                      peak_interval_W=float(q.max()),
                      peak_hourly_W=float(q.reshape(-1, per_hour).mean(axis=1).max()),
                      max_air_endpoint_C=float(self.air_end_C.max()),
                      max_endpoint_deficit_K=float(self.endpoint_deficit_K.max()),
                      zone_heating_kWh=dict(zip(self.zone_ids, (self.heating_W.sum(axis=0)*dt/3.6e6).tolist())),
                      volume_weighted_endpoint_deficit_Kh=float(np.sum(self.endpoint_deficit_K@self.volume_m3)/self.volume_m3.sum()*dt/3600),
                      volume_weighted_endpoint_exceedance_26C_Kh=float(np.sum(np.maximum(self.air_end_C-26, 0)@self.volume_m3)/self.volume_m3.sum()*dt/3600),
                      cycles_including_reported_period=self.cycles_including_reported_period,
                      closure_K=self.closure_K, periodic_converged=self.config.initialization=='periodic',
                      max_step_residual_J=self.max_step_residual_J,
                      balance_residual_J=self.balance_residual_J,
                      storage_residual_J=self.storage_residual_J)
        if len(q)==8760*per_hour:
            hourly = self.energy_J.reshape(8760, per_hour, -1).sum(axis=1)
            months = np.array([t.month for t in CALENDAR])
            totals['monthly'] = [dict(month=m, **dict(zip((f[:-2]+'_kWh' for f in ENERGY_FIELDS),
                (hourly[months==m].sum(axis=0)/3.6e6).tolist()))) for m in range(1,13)]
        return totals


def simulate(network: ThermalNetwork, volume_m3_by_zone, hourly_outdoor_C, config: SimulationConfig,
             *, area_m2_by_zone=None, initial_C=None, previous_ventilation_C=None):
    """Run whole-hour forcing starting at local midnight.

    Periodic mode repeats the complete provided period until closure, reporting
    the converged final cycle only. Period must contain whole days. Fixed mode
    reports one pass, without implying periodic convergence. Default initial
    state is a fabric equilibrium with prescribed daytime air temperature and
    initial_outdoor_C. An explicit full initial state may be supplied instead.
    """
    if not isinstance(config, SimulationConfig) or not isinstance(network, ThermalNetwork):
        raise ValueError('Expected validated configuration and network')
    hourly = np.asarray(hourly_outdoor_C, dtype=float)
    if hourly.ndim!=1 or not hourly.size or not np.isfinite(hourly).all():
        raise ValueError('Expected finite hourly temperatures')
    if config.initialization=='periodic' and len(hourly)%24:
        raise ValueError('Periodic forcing must span whole days')
    dt = config.dt_s
    held = interval_forcing(hourly, dt, mode='hourly_held').ravel()
    if config.ventilation_forcing=='minute_endpoint_mean':
        if config.initialization=='periodic':
            if previous_ventilation_C is not None:
                raise ValueError('Periodic predecessor is explicitly the final forcing hour')
            previous_ventilation_C = hourly[-1]
        vent = interval_forcing(hourly, dt, mode=config.ventilation_forcing, previous_C=previous_ventilation_C).ravel()
    else:
        vent = interval_forcing(hourly, dt, mode='hourly_held', previous_C=previous_ventilation_C).ravel()
    n = len(network.zone_ids); steps = len(held)
    model = AirExchangeModel(network, volume_m3_by_zone, ach=config.ach, density_kg_m3=config.density_kg_m3,
                             cp_J_kgK=config.cp_J_kgK, method=config.method)
    if area_m2_by_zone is None:
        if config.gain_W_m2:
            raise ValueError('Floor areas required for internal gains')
        gains = np.zeros(n)
    else:
        gains = floor_area_gains(network, area_m2_by_zone, config.gain_W_m2)
    cap = None if config.total_capacity_W is None else config.total_capacity_W*model.volume_m3/model.volume_m3.sum()
    targets = daily_heating_schedule(steps, dt, n, day_C=config.day_C, night_C=config.night_C,
                                     night_start_hour=config.night_start_hour, night_end_hour=config.night_end_hour)
    t = network.steady_state([config.day_C]*n, config.initial_outdoor_C, config.ground_C) if initial_C is None else _vector(initial_C,len(network.C),'initial_C').copy()
    air = np.empty((steps,n)); heat = np.empty_like(air); deficit = np.empty_like(air); energy = np.empty((steps,len(ENERGY_FIELDS)))
    cycles = config.max_cycles if config.initialization=='periodic' else 1
    for cycle in range(1, cycles+1):
        start = t.copy(); max_res = 0.
        for i in range(steps):
            r = model.step(t, dt, held[i], config.ground_C, targets[i], ventilation_outdoor_C=vent[i], zone_gain_W=gains, capacity_W=cap)
            t = r.control.thermal.temperature_C
            air[i] = t[:n]; heat[i] = r.control.heating_W; deficit[i] = r.control.endpoint_deficit_K
            e = r.energy
            energy[i] = [getattr(e, f) for f in ENERGY_FIELDS]
            res = abs(e.balance_residual_J)
            if res > max(.01, 1e-9*float(np.abs(energy[i]).sum())):
                raise ValueError(f'Energy balance failed at interval {i}')
            max_res = max(max_res,res)
        closure = float(np.max(np.abs(t-start)))
        if config.initialization=='fixed' or closure <= config.closure_tolerance_K:
            break
    else:
        raise ValueError(f'Periodic initialization did not converge: {closure:.6g} K after {cycles} cycles')
    sums = np.array([math.fsum(energy[:, i]) for i in range(len(ENERGY_FIELDS))])
    residual = float(sums[2:].sum()-sums[:2].sum())
    storage_res = float(sums[-1]-network.C@(t-start))
    tolerance = max(.05,1e-9*float(np.abs(energy).sum()))
    if not np.isfinite([residual,storage_res]).all() or max(abs(residual),abs(storage_res)) > tolerance:
        raise ValueError('Period energy or storage balance failed')
    for arr in (start,t,air,heat,deficit,energy,held,vent):
        arr.flags.writeable=False
    return SimulationResult(config,network.zone_ids,start,t,air,heat,targets,deficit,energy,held,vent,cycle,closure,max_res,residual,storage_res,model.volume_m3)


def load_inputs(contract_path, bim_path=None):
    """Load EP06 contract, optionally hash-verified BIM net floor areas."""
    raw = Path(contract_path).read_bytes(); c = json.loads(raw.decode('utf-8-sig'))
    net = load_ep06_contract(contract_path)
    if hashlib.sha256(raw).hexdigest()!=net.source_sha256:
        raise ValueError('Contract changed during read')
    volume = {z['id']:z['volume_m3'] for z in c['zones']}
    _zone_values(net,volume,'volume',positive=True)
    area = None; bim_sha = None
    if bim_path is not None:
        data = Path(bim_path).read_bytes(); bim_sha = hashlib.sha256(data).hexdigest()
        if bim_sha!=c['input_sha256']['bim']:
            raise ValueError('BIM hash mismatch')
        bim = json.loads(data.decode('utf-8-sig'))
        spaces = [e for e in bim['elements'] if e['ifc_class']=='IfcSpace']
        area = {e['global_id']:e['properties_raw']['BaseQuantities']['NetFloorArea'] for e in spaces}
        if len(area)!=len(spaces):
            raise ValueError('Duplicate BIM space')
        _zone_values(net,area,'floor area',positive=True)
    return net,volume,area,bim_sha


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--contract',required=True,type=Path)
    p.add_argument('--bim',type=Path)
    p.add_argument('--weather',required=True,type=Path)
    p.add_argument('--config',required=True,type=Path)
    p.add_argument('--output',required=True,type=Path)
    p.add_argument('--expected-station')
    p.add_argument('--expected-epw-sha256')
    p.add_argument('--previous-ventilation-C',type=float)
    a = p.parse_args(argv)
    if a.output.exists():
        p.error('Output exists; choose a new path')
    raw = a.config.read_bytes(); cfg = SimulationConfig.from_dict(json.loads(raw.decode('utf-8-sig')))
    net,vol,area,bim_sha = load_inputs(a.contract,a.bim)
    weather = load_weather(a.weather, expected_station=a.expected_station, expected_epw_sha256=a.expected_epw_sha256)
    r = simulate(net,vol,weather.dry_bulb_C,cfg,area_m2_by_zone=area,previous_ventilation_C=a.previous_ventilation_C)
    provenance = {k:v for k,v in vars(weather).items() if k!='dry_bulb_C'}
    report = dict(schema_version=1, scope='equivalent building sensible energy; not measured demand or equipment sizing',
                  config=asdict(cfg), config_sha256=hashlib.sha256(raw).hexdigest(), contract_sha256=net.source_sha256,
                  bim_sha256=bim_sha, weather=provenance, previous_ventilation_C=a.previous_ventilation_C,
                  zone_ids=list(net.zone_ids), states=len(net.C),
                  initial_state_C=r.initial_C.tolist(), final_state_C=r.final_C.tolist(), summary=r.summary())
    text = json.dumps(report,indent=2,allow_nan=False)+'\n'
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x',encoding='utf-8') as f:
        f.write(text)
    print(json.dumps({k:v for k,v in report['summary'].items() if k!='monthly'},indent=2,allow_nan=False))
    print('Saved:',a.output)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
