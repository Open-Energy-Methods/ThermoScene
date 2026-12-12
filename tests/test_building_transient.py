"""Civilian building heat-balance regressions; no EnergyPlus runtime needed."""
import json
from pathlib import Path
import numpy as np
import pytest
from thermoscene.building_network import assemble_network, load_ep06_contract
from thermoscene.building_transient import TransientSolver

ROOT = Path(__file__).resolve().parents[1]


def path(id, kind, a, b, h, cells=0):
    return dict(id=id,kind=kind,zone_a=a,zone_b=b,reservoir=None if b else kind,
        storage_cells=cells,storage_mode='distributed_wall' if cells else 'resistance_only',
        storage_capacity_J_K=100*cells,H_W_K=h,area_m2=1,U_W_m2K=h,
        series_resistances_K_W=[1/(h*(cells+1))]*(cells+1))


def single():
    return assemble_network([dict(id='a',air_capacity_J_K=100)], [path('o','outdoor','a',None,5)])


def two():
    return assemble_network([dict(id='a',air_capacity_J_K=1000),dict(id='b',air_capacity_J_K=2000)],
        [path('o','outdoor','a',None,5,2),path('i','internal','a','b',3),path('g','ground','b',None,2)])


def test_analytic_decay_and_integral():
    r=TransientSolver(single()).step([20],20,10,0)
    np.testing.assert_allclose(r.temperature_C,[10+10*np.exp(-1)],atol=1e-12)
    np.testing.assert_allclose(r.integral_C_s,[200+200*(1-np.exp(-1))],atol=1e-10)
    assert abs(r.balance_residual_J)<1e-9
    assert abs(r.max_state_residual_J)<1e-9


@pytest.mark.parametrize('method',['exact','backward_euler'])
def test_equilibrium(method):
    m=two(); t=m.steady_state([20,15],0,10); q=m.steady_loads([20,15],0,10)
    r=TransientSolver(m,method).step(t,3600,0,10,q)
    np.testing.assert_allclose(r.temperature_C,t,atol=1e-10)
    assert abs(r.balance_residual_J)<1e-7
    assert r.max_state_residual_J<1e-7


@pytest.mark.parametrize('method',['exact','backward_euler'])
def test_variable_forcing_conservation(method):
    m=two(); s=TransientSolver(m,method); start=np.full(len(m.C),20.); t=start.copy(); net=0
    for k in range(24):
        r=s.step(t,600,10+5*np.sin(k/4),12,[50,0]); t=r.temperature_C
        net+=r.input_J-r.outdoor_loss_J-r.ground_loss_J
        assert abs(r.balance_residual_J)<1e-7
        assert r.max_state_residual_J<1e-7
    assert abs(m.C@(t-start)-net)<1e-6


def test_exact_semigroup():
    s=TransientSolver(two()); t=np.full(s.n,20.)
    full=s.step(t,3600,0,10,[100,0]); a=s.step(t,1200,0,10,[100,0]); b=s.step(a.temperature_C,2400,0,10,[100,0])
    np.testing.assert_allclose(full.temperature_C,b.temperature_C,atol=1e-10)
    np.testing.assert_allclose(full.integral_C_s,a.integral_C_s+b.integral_C_s,atol=1e-7)


def test_backward_euler_first_order():
    exact=TransientSolver(single()).step([20],20,10,0).temperature_C[0]
    s=TransientSolver(single(),'backward_euler'); errors=[]
    for dt in (2,1,.5):
        t=[20.]
        for _ in range(round(20/dt)): t=s.step(t,dt,10,0).temperature_C
        errors.append(abs(t[0]-exact))
    assert 1.8<errors[0]/errors[1]<2.2
    assert 1.8<errors[1]/errors[2]<2.2


def test_small_interval():
    r=TransientSolver(single()).step([20],1e-6,10,0)
    np.testing.assert_allclose(r.temperature_C,[10+10*np.exp(-5e-8)],rtol=0,atol=1e-12)
    assert abs(r.balance_residual_J)<1e-11


def test_reversed_flow():
    r=TransientSolver(single()).step([10],20,20,0)
    assert r.outdoor_loss_J<0 and r.storage_change_J>0
    assert abs(r.balance_residual_J)<1e-9


@pytest.mark.parametrize('bad',[dict(dt_s=0),dict(dt_s=-1),dict(dt_s=float('nan')),dict(dt_s=True),dict(outdoor_C=float('inf')),dict(ground_C=None),dict(zone_heat_W=[1,2]),dict(zone_heat_W=[float('nan')]),dict(temperature_C=[1,2]),dict(temperature_C=[float('nan')])])
def test_bad_input(bad):
    args=dict(temperature_C=[20],dt_s=60,outdoor_C=10,ground_C=0);args.update(bad)
    with pytest.raises(ValueError):TransientSolver(single()).step(**args)


def test_fzk_72h_legacy_trajectory():
    m=load_ep06_contract(ROOT/'validation/energyplus/EP06_network_contract.json')
    benchmark=json.loads((ROOT/'geometry/processed/FZK_coupled_fvm_benchmark.json').read_text(encoding='utf-8-sig'))
    legacy=benchmark['cases']['matched_U/lightweight_cast/N16']['hourly']
    s=TransientSolver(m); t=m.steady_state([20]*7,0,10); peak_res=0; peak_error=0
    for row in legacy:
        if row['hour']:
            r=s.step(t,3600,0,10);t=r.temperature_C
            peak_res=max(peak_res,abs(r.balance_residual_J),r.max_state_residual_J)
        expected=[row['zone_air_C'][z] for z in m.zone_ids]
        peak_error=max(peak_error,float(np.max(np.abs(t[:7]-expected))))
    print(f'FZK 72h: max air difference={peak_error:.9g} K; max step energy residual={peak_res:.9g} J')
    assert peak_error<1e-7
    assert peak_res<0.01
