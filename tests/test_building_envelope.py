"""Civilian building-envelope verification against elementary heat-transfer balances."""
import numpy as np
import pytest

from thermoscene.materials import Layer, Material
from thermoscene.thermal import FacetThermalModel, discretise


@pytest.mark.parametrize('segments', [(1, 1, 1), (2, 5, 3), (10, 20, 6)])
def test_layer_discretisation_preserves_areal_capacity_and_resistance(segments):
    layers = tuple(Layer(d, k, rho, cp, n) for (d, k, rho, cp), n in zip(
        [(0.15, 1.4, 2300, 880), (0.10, 0.04, 30, 1400),
         (0.012, 0.25, 900, 1000)], segments))
    mat = Material('insulated wall', layers, 0.0, 0.0, 0.0)
    capacities, conductances = discretise(mat)
    assert len(capacities) == sum(segments) + 1
    assert np.all(capacities > 0) and np.all(conductances > 0)
    assert capacities.sum() == pytest.approx(sum(l.thickness*l.rho*l.cp for l in layers))
    assert np.sum(1/conductances) == pytest.approx(sum(l.thickness/l.k for l in layers))


def test_equal_indoor_outdoor_temperatures_give_zero_heat_flow():
    T = 293.15
    mat = Material('wall', (Layer(0.1, 0.04, 30, 1400, 3),), 0.0, 0.0, 0.0,
                   back='convective', h_back=8.0, T_back=T)
    m = FacetThermalModel([mat], [0], [12.0], [[1, 0, 0]], [1.0], [-1], [], T)
    z = np.zeros(1)
    E = m.stored_energy()
    m.step(3600.0, T, z, z, z, h_override=20.0)
    np.testing.assert_allclose(m.groups[0]['T'], T, rtol=0, atol=1e-10)
    assert m.last['external_power'] == pytest.approx(0.0, abs=1e-9)
    assert m.stored_energy() == pytest.approx(E, rel=1e-13)


def test_adiabatic_wall_under_uniform_heat_input():
    layer = Layer(0.1, 1.4, 2300, 880, 5)
    mat = Material('thermal mass', (layer,), 0.0, 0.0, 0.0)
    area, T, dt, flux = 4.0, 293.15, 120.0, 60.0
    m = FacetThermalModel([mat], [0], [area], [[1, 0, 0]], [1.0], [-1], [], T)
    z = np.zeros(1)
    E = m.stored_energy()
    for _ in range(10):
        m.step(dt, T, z, z, z, q_surface=np.array([flux]), h_override=0.0)
    expected = area * flux * dt * 10
    assert m.stored_energy() - E == pytest.approx(expected, rel=1e-10)
    C = m.groups[0]['C']
    mean_T = np.dot(C, m.groups[0]['T'][0]) / C.sum()
    assert mean_T == pytest.approx(T + flux * dt * 10 / C.sum(), abs=1e-10)
