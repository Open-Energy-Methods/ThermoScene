"""Civilian building-energy equivalent thermal network, SI units.

Pure assembly of audited series-resistance paths, with no BIM or EnergyPlus
runtime dependency. Does not infer missing geometry or construction properties.
"""
from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
from numbers import Real, Integral
import numpy as np


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _number(value, label, *, positive=False):
    _require(isinstance(value, Real) and not isinstance(value, bool)
             and np.isfinite(value), f"Invalid {label}")
    value = float(value)
    _require(not positive or value > 0, f"Nonpositive {label}")
    return value


def _match(a, b, label, atol=1e-8):
    a, b = np.asarray(a), np.asarray(b)
    _require(a.shape == b.shape and np.allclose(a, b, rtol=1e-11, atol=atol),
             f"Mismatch: {label}")


def _identifier(value):
    _require(isinstance(value, str) and bool(value.strip()), "Invalid identifier")
    return value


@dataclass(frozen=True)
class ThermalNetwork:
    """C dT/dt = -K T + O Tout + G Tground + Q, with air states first."""
    zone_ids: tuple
    path_ids: tuple
    C: np.ndarray
    K: np.ndarray
    O: np.ndarray
    G: np.ndarray
    reduced_K: np.ndarray
    reduced_O: np.ndarray
    reduced_G: np.ndarray
    source_sha256: str | None = None

    def steady_loads(self, temperatures, outdoor_C, ground_C):
        """Signed heat input needed at prescribed air temperatures, in W."""
        t = np.asarray(temperatures, dtype=float)
        _require(t.shape == (len(self.zone_ids),) and np.isfinite(t).all(),
                 "Expected finite temperatures in zone order")
        return (self.reduced_K @ t
                - self.reduced_O * _number(outdoor_C, "outdoor temperature")
                - self.reduced_G * _number(ground_C, "ground temperature"))

    def steady_state(self, temperatures, outdoor_C, ground_C):
        """Full equilibrium state for prescribed zone-air temperatures."""
        self.steady_loads(temperatures, outdoor_C, ground_C)
        t = np.asarray(temperatures, dtype=float)
        n = len(t)
        forcing = self.O * outdoor_C + self.G * ground_C
        return np.r_[t, np.linalg.solve(self.K[n:, n:],
                    forcing[n:] - self.K[n:, :n] @ t)] if len(self.C) > n else t.copy()


def assemble_network(zones, paths, *, source_sha256=None):
    """Assemble arbitrary nonempty, reservoir-connected equivalent networks.

    Path schema follows EP06-A: one or more series resistances and equal
    capacitance per storage cell. Ground paths are prescribed reservoirs.
    Arrays are read-only to prevent accidental mutation of the model.
    """
    zones, paths = list(zones), list(paths)
    ids = tuple(_identifier(z['id']) for z in zones)
    pids = tuple(_identifier(p['id']) for p in paths)
    _require(ids and len(set(ids)) == len(ids), "Empty/duplicate zone ids")
    _require(pids and len(set(pids)) == len(pids), "Empty/duplicate path ids")
    ix = {z:i for i,z in enumerate(ids)}
    n = len(ids)
    caps = [_number(z['air_capacity_J_K'], 'air capacitance', positive=True) for z in zones]
    validated = []
    for p in paths:
        kind = p['kind']; a = p['zone_a']; b = p['zone_b']; cells = p['storage_cells']
        _require(kind in ('outdoor','ground','internal'), 'Unknown path kind')
        _require(a in ix and (b in ix and b != a if kind == 'internal' else b is None), 'Invalid endpoints')
        _require(p['reservoir'] == (None if kind == 'internal' else kind), 'Invalid reservoir')
        _require(isinstance(cells, Integral) and not isinstance(cells, bool) and cells >= 0, 'Invalid cell count')
        cap = _number(p['storage_capacity_J_K'], 'storage capacitance')
        _require((cells > 0 and cap > 0) or (cells == 0 and cap == 0), 'Inconsistent storage')
        mode = p['storage_mode']
        _require((mode == 'resistance_only' and cells == 0) or
                 (mode == 'distributed_wall' and cells > 0 and kind != 'ground') or
                 (mode == 'lumped_ground_proxy' and kind == 'ground' and cells == 1), 'Invalid storage mode')
        h = _number(p['H_W_K'], 'conductance', positive=True)
        _match(h, _number(p['area_m2'], 'area', positive=True)*_number(p['U_W_m2K'], 'U', positive=True), 'area times U')
        r = np.array([_number(x, 'resistance', positive=True) for x in p['series_resistances_K_W']])
        _require(r.shape == (cells+1,), 'Wrong resistance count')
        _match(r.sum(), 1/h, 'series resistance', atol=1e-12)
        validated.append((kind, ix[a], ix[b] if b is not None else None, cells, h, r))
        if cells:
            caps.extend([cap/cells]*cells)
    C = np.array(caps); K = np.zeros((len(C),len(C))); O = np.zeros(len(C)); G = O.copy()
    R = np.zeros((n,n)); ro = np.zeros(n); rg = ro.copy(); cursor = n
    def link(matrix, i, j, h):
        matrix[i,i] += h; matrix[j,j] += h
        matrix[i,j] -= h; matrix[j,i] -= h
    for kind,a,b,cells,h,r in validated:
        chain = [a]+list(range(cursor,cursor+cells)); cursor += cells
        if b is not None:
            chain.append(b)
        for i,j,res in zip(chain,chain[1:],r):
            link(K,i,j,1/res)
        if b is None:
            v,rv = (O,ro) if kind == 'outdoor' else (G,rg)
            v[chain[-1]] += 1/r[-1]; K[chain[-1],chain[-1]] += 1/r[-1]
            rv[a] += h; R[a,a] += h
        else:
            link(R,a,b,h)
    _match(K.sum(axis=1), O+G, 'full conservation')
    _match(R.sum(axis=1), ro+rg, 'reduced conservation')
    _require(np.linalg.eigvalsh(K).min()>0, 'Network must be connected to reservoirs')
    if len(C)>n:
        B,D = K[:n,n:],K[n:,n:]
        _match(K[:n,:n]-B@np.linalg.solve(D,B.T), R, 'Schur conductance')
        _match(O[:n]-B@np.linalg.solve(D,O[n:]), ro, 'Schur outdoor')
        _match(G[:n]-B@np.linalg.solve(D,G[n:]), rg, 'Schur ground')
    for arr in (C,K,O,G,R,ro,rg):
        arr.flags.writeable = False
    return ThermalNetwork(ids,pids,C,K,O,G,R,ro,rg,source_sha256)


def load_ep06_contract(path):
    """Read an audited EP06-A JSON and independently check stored summaries."""
    raw = Path(path).read_bytes()
    c = json.loads(raw.decode('utf-8-sig'))
    net = assemble_network(c['zones'],c['paths'],source_sha256=hashlib.sha256(raw).hexdigest())
    n = len(net.zone_ids)
    _match(len(net.C),c['states'],'state count')
    _match(net.C[:n].sum(),c['air_capacity_J_K'],'air capacity')
    _match(net.C[n:].sum(),c['fabric_capacity_J_K'],'fabric capacity')
    _match(net.reduced_K,c['reduced_K_W_K'],'stored reduced matrix')
    _match(net.reduced_O,c['outdoor_vector_W_K'],'stored outdoor vector')
    _match(net.reduced_G,c['ground_vector_W_K'],'stored ground vector')
    for name,case in c['steady_cases'].items():
        t = [case['zone_temperature_C'][z] for z in net.zone_ids]
        q = net.steady_loads(t,case['outdoor_C'],case['ground_reference_C'])
        _match(q,[case['zone_net_heat_out_W'][z] for z in net.zone_ids],name)
        _match(q.sum(),case['total_net_heat_out_W'],name+' total')
    return net
