"""Transient sensible heat balance for a civilian building ThermalNetwork.

Piecewise-constant reservoir temperatures and prescribed zone heat input.
No thermostat, ventilation, solar gain or geometry inference in this layer.
Temperatures in Celsius, time in seconds, power in watts, energy in joules.
"""
from dataclasses import dataclass
from functools import lru_cache
from numbers import Real

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from .building_network import ThermalNetwork


def _scalar(value, name, positive=False):
    if not isinstance(value, Real) or isinstance(value, (bool, np.bool_)) or not np.isfinite(value):
        raise ValueError(f'{name} must be a finite real number')
    value = float(value)
    if positive and value <= 0:
        raise ValueError(f'{name} must be positive')
    return value


def _vector(value, size, name):
    a = np.asarray(value, dtype=float)
    if a.shape != (size,) or not np.isfinite(a).all():
        raise ValueError(f'{name} must be a finite vector of length {size}')
    return a


@dataclass(frozen=True)
class StepResult:
    temperature_C: np.ndarray
    integral_C_s: np.ndarray
    input_J: float
    outdoor_loss_J: float
    ground_loss_J: float
    storage_change_J: float
    balance_residual_J: float
    max_state_residual_J: float


class TransientSolver:
    """Reuse a factorization for many steps on the same validated network.

    Exact modal solution for constant interval forcing, or backward Euler.
    Backward Euler uses endpoint quadrature for the energy ledger.
    No automatic temperature clipping or implicit HVAC action.
    """

    def __init__(self, network: ThermalNetwork, method='exact'):
        if method not in ('exact', 'backward_euler'):
            raise ValueError('Unknown integration method')
        self.network = network
        self.method = method
        self.n = len(network.C)
        self.nz = len(network.zone_ids)
        self.s = np.sqrt(network.C)
        if method == 'exact':
            self.w, self.V = np.linalg.eigh(network.K / self.s[:, None] / self.s[None, :])
            if not np.all(np.isfinite(self.w)) or np.any(self.w <= 0):
                raise ValueError('Expected positive modal decay rates')

    @lru_cache(maxsize=16)
    def _coefficients(self, dt):
        if self.method == 'backward_euler':
            return cho_factor(self.network.K + np.diag(self.network.C / dt))
        x = self.w * dt
        f = -np.expm1(-x) / self.w
        g = np.empty_like(x)
        small = x < 1e-4
        z = x[small]
        g[small] = dt**2 * (0.5-z/6+z*z/24-z**3/120+z**4/720)
        g[~small] = (dt - f[~small]) / self.w[~small]
        return f, g

    def step(self, temperature_C, dt_s, outdoor_C, ground_C, zone_heat_W=None):
        """Advance one interval. Positive zone heat is added to the air.

        Signed reservoir losses are positive when heat leaves the network.
        Returns end temperature, integrated temperature and energy ledger.
        """
        m = self.network
        dt = _scalar(dt_s, 'dt_s', positive=True)
        out = _scalar(outdoor_C, 'outdoor_C')
        ground = _scalar(ground_C, 'ground_C')
        t = _vector(temperature_C, self.n, 'temperature_C')
        q = np.zeros(self.n)
        if zone_heat_W is not None:
            q[:self.nz] = _vector(zone_heat_W, self.nz, 'zone_heat_W')
        b = m.O*out + m.G*ground + q
        r = b - m.K@t
        if self.method == 'exact':
            f, g = self._coefficients(dt)
            modal = self.V.T@(r/self.s)
            delta = (self.V@(f*modal))/self.s
            # Integral of change from the starting temperature; avoids
            # subtracting two large absolute temperature integrals.
            di = (self.V@(g*modal))/self.s
        else:
            delta = cho_solve(self._coefficients(dt), r)
            di = dt*delta
        end = t + delta
        integral = dt*t + di
        storage = float(m.C@(end-t))
        outdoor = float(m.O@((t-out)*dt+di))
        soil = float(m.G@((t-ground)*dt+di))
        supplied = float(q.sum()*dt)
        residual = storage + outdoor + soil - supplied
        local = m.C*(end-t) - (dt*r - m.K@di)
        if not (np.isfinite(end).all() and np.isfinite(integral).all() and np.isfinite(local).all() and np.isfinite([storage,outdoor,soil,supplied,residual]).all()):
            raise ValueError('Nonfinite integration result')
        end.flags.writeable = False
        integral.flags.writeable = False
        return StepResult(end, integral, supplied, outdoor, soil, storage,
                          float(residual), float(np.max(np.abs(local))))
