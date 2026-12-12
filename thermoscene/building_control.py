"""Ideal interval-end sensible heating for civilian building energy analysis.

This is not a continuous thermostat or an equipment sizing model. Positive
heating is held constant over the interval; cooling is not available.
"""
from dataclasses import dataclass
from functools import lru_cache
from numbers import Integral

import numpy as np

from .building_transient import TransientSolver, StepResult, _scalar, _vector


def daily_heating_schedule(n_steps, dt_s, n_zones, *, day_C=20., night_C=17.,
                           night_start_hour=22, night_end_hour=6, start_second=0):
    """Targets in interval-start order, applied at the end of each interval.

    Fixed 24-hour local standard-time schedule; no daylight-saving changes.
    Switches must align with interval boundaries; equal night start/end is
    ambiguous and rejected. For constant heating set day_C == night_C.
    """
    for value, name in [(n_steps, 'n_steps'), (dt_s, 'dt_s'), (n_zones, 'n_zones'),
                        (start_second, 'start_second'), (night_start_hour, 'night_start_hour'),
                        (night_end_hour, 'night_end_hour')]:
        if not isinstance(value, Integral) or isinstance(value, (bool, np.bool_)):
            raise ValueError(f'{name} must be an integer')
    if n_steps <= 0 or n_zones <= 0 or dt_s <= 0 or 86400 % dt_s:
        raise ValueError('Positive dimensions and timestep dividing one day required')
    if not (0 <= night_start_hour < 24 and 0 <= night_end_hour < 24 and night_start_hour != night_end_hour):
        raise ValueError('Invalid night interval')
    if not 0 <= start_second < 86400 or any((h*3600-start_second) % dt_s for h in (night_start_hour, night_end_hour)):
        raise ValueError('Schedule changes must align with interval boundaries')
    day = _scalar(day_C, 'day_C'); night = _scalar(night_C, 'night_C')
    if night > day:
        raise ValueError('Night setback cannot exceed daytime target')
    seconds = (start_second + np.arange(n_steps, dtype=np.int64)*dt_s) % 86400
    a, b = night_start_hour*3600, night_end_hour*3600
    mask = (seconds >= a) & (seconds < b) if a < b else (seconds >= a) | (seconds < b)
    result = np.repeat(np.where(mask, night, day)[:, None], n_zones, axis=1)
    result.flags.writeable = False
    return result


def _response(response, n):
    R = np.asarray(response, dtype=float)
    if R.shape != (n, n) or not np.isfinite(R).all() or not np.allclose(R, R.T, atol=1e-14, rtol=1e-10):
        raise ValueError('Expected finite symmetric heating response')
    if np.linalg.eigvalsh(R).min() <= 0:
        raise ValueError('Heating response must be positive definite')
    return R


def _capacity(capacity_W, n):
    if capacity_W is None:
        return np.full(n, np.inf)
    cap = _vector(capacity_W, n, 'capacity_W')
    if np.any(cap < 0):
        raise ValueError('Heating capacity cannot be negative')
    return cap


def _solve(free, R, target, cap):
    # Box-constrained convex quadratic: 1/2 q^T R q - (target-free)^T q.
    # Projected residual is measured in kelvin rather than watts.
    d = target-free; diag = np.diag(R); q = np.zeros(len(free))
    for _ in range(5000):
        for i in range(len(q)):
            q[i] = np.clip(q[i]+(d[i]-R[i]@q)/diag[i], 0., cap[i])
        grad = R@q-d
        residual = float(np.max(np.abs(q-np.clip(q-grad/diag, 0., cap))*diag))
        if residual <= 1e-10:
            if not np.isfinite(q).all():
                raise ValueError('Nonfinite heating result')
            q.flags.writeable = False
            return q, residual
    raise ValueError('Heating complementarity solve did not converge')


def solve_heating_load(free_C, response_K_W, target_C, capacity_W=None):
    """Return heating W and projected KKT residual K for the interval.

    At zero heat the endpoint may exceed target; at positive uncapped heat
    it equals target; at a finite upper bound an unmet target is permitted.
    Zero capacity is allowed. No shared building-wide capacity allocation.
    """
    free = np.asarray(free_C, dtype=float)
    if free.ndim != 1 or free.size == 0 or not np.isfinite(free).all():
        raise ValueError('Expected finite nonempty free temperature vector')
    n = len(free)
    return _solve(free, _response(response_K_W, n), _vector(target_C, n, 'target_C'), _capacity(capacity_W, n))


@dataclass(frozen=True)
class HeatingStep:
    thermal: StepResult
    heating_W: np.ndarray
    target_C: np.ndarray
    endpoint_deficit_K: np.ndarray
    heating_J: float
    gain_J: float
    projected_residual_K: float


class HeatingController:
    """Use a fixed TransientSolver and cached endpoint response per timestep."""
    def __init__(self, solver: TransientSolver):
        if not isinstance(solver, TransientSolver):
            raise ValueError('Expected a TransientSolver')
        self.solver = solver

    @lru_cache(maxsize=16)
    def _response_for_dt(self, dt):
        s = self.solver
        R = np.column_stack([s.step(np.zeros(s.n), dt, 0., 0., q).temperature_C[:s.nz]
                             for q in np.eye(s.nz)])
        R = _response(R, s.nz)
        R.flags.writeable = False
        return R

    def step(self, temperature_C, dt_s, outdoor_C, ground_C, target_C, *,
             capacity_W=None, zone_gain_W=None):
        s = self.solver; dt = _scalar(dt_s, 'dt_s', positive=True)
        target = _vector(target_C, s.nz, 'target_C').copy()
        gains = np.zeros(s.nz) if zone_gain_W is None else _vector(zone_gain_W, s.nz, 'zone_gain_W')
        cap = _capacity(capacity_W, s.nz)
        R = self._response_for_dt(dt)
        free = s.step(temperature_C, dt, outdoor_C, ground_C, gains)
        q, residual = _solve(free.temperature_C[:s.nz], R, target, cap)
        actual = s.step(temperature_C, dt, outdoor_C, ground_C, gains+q)
        if not np.allclose(actual.temperature_C[:s.nz], free.temperature_C[:s.nz]+R@q, rtol=0, atol=1e-8):
            raise ValueError('Heating response does not reproduce endpoint')
        deficit = np.maximum(target-actual.temperature_C[:s.nz], 0.)
        if capacity_W is None and np.max(deficit) > 1e-8:
            raise ValueError('Unlimited heating endpoint constraint failed')
        target.flags.writeable = False; deficit.flags.writeable = False
        return HeatingStep(actual, q, target, deficit, float(q.sum()*dt),
                           float(gains.sum()*dt), residual)
