"""Interval-end ideal heat control regressions, including archived FZK data."""
import json
from pathlib import Path
import numpy as np
import pytest
from thermoscene.building_network import assemble_network
from thermoscene.building_transient import TransientSolver
from thermoscene.building_control import daily_heating_schedule, solve_heating_load, HeatingController
from test_building_transient import single, two

ROOT = Path(__file__).resolve().parents[1]

@pytest.mark.parametrize('free,cap,expected',[(18,None,10),(22,None,0),(18,[5],5),(18,[0],0),(20,None,0)])
def test_scalar_load(free,cap,expected):
    q,r=solve_heating_load([free],[[.2]],[20],cap)
    np.testing.assert_allclose(q,[expected],atol=1e-9); assert r<=1e-10

@pytest.mark.parametrize('free,cap,expected', [([18,18],None,[20/3,20/3]),([18,19.5],None,[10,0]),([18,18],[3,20],[3,8.5]),([18,18],[0,20],[0,10])])
def test_coupled_load(free,cap,expected):
    q,r=solve_heating_load(free,[[.2,.1],[.1,.2]],[20,20],cap)
    np.testing.assert_allclose(q,expected,atol=1e-8); assert r<=1e-10

@pytest.mark.parametrize('free,R,target,cap', [([],[],[],None),([18],[[0]],[20],None),([18,18],[[1,2],[0,1]],[20,20],None),([18],[[.2]],[20],[-1]),([18],[[.2]],[20],[np.inf]),([np.nan],[[.2]],[20],None),([18],[[.2]],[np.nan],None),([18],[[np.nan]],[20],None)])
def test_bad_load(free,R,target,cap):
    with pytest.raises(ValueError): solve_heating_load(free,R,target,cap)

@pytest.mark.parametrize('dt',[60,900,3600])
def test_schedule(dt):
    n=3600//dt; a=daily_heating_schedule(24*n,dt,2)
    assert np.all(a[:6*n]==17) and np.all(a[6*n:22*n]==20) and np.all(a[22*n:]==17)
    assert not a.flags.writeable

@pytest.mark.parametrize('kw',[dict(dt_s=7200,night_start_hour=21),dict(night_start_hour=6),dict(start_second=1),dict(night_C=21),dict(dt_s=0)])
def test_invalid_schedule(kw):
    args=dict(n_steps=24,dt_s=3600,n_zones=1);args.update(kw)
    with pytest.raises(ValueError): daily_heating_schedule(**args)

@pytest.mark.parametrize('method',['exact','backward_euler'])
def test_controller_equilibrium(method):
    m=single(); ctrl=HeatingController(TransientSolver(m,method))
    r=ctrl.step([20],60,0,10,[20],zone_gain_W=[25])
    np.testing.assert_allclose(r.heating_W,[75],atol=1e-8)
    assert abs(r.thermal.balance_residual_J)<1e-8
    assert abs(r.heating_J+r.gain_J-r.thermal.input_J)<1e-8
    assert r.endpoint_deficit_K.max()<1e-8


def test_capacity_deficit_and_free_float():
    ctrl=HeatingController(TransientSolver(single()))
    r=ctrl.step([20],60,0,10,[20],capacity_W=[25])
    assert r.heating_W[0]==25 and r.endpoint_deficit_K[0]>0
    r=ctrl.step([20],60,30,10,[20]); assert r.heating_W[0]==0 and r.thermal.temperature_C[0]>20


def test_mixed_targets_energy():
    m=two(); c=HeatingController(TransientSolver(m)); t=m.steady_state([20,20],0,10)
    r=c.step(t,600,0,10,[21,17],zone_gain_W=[3,5]); assert min(r.heating_W)>=0
    assert r.endpoint_deficit_K.max()<1e-8 and abs(r.thermal.balance_residual_J)<1e-7
    assert np.max(np.abs(r.heating_W*(r.thermal.temperature_C[:2]-r.target_C)))<1e-6


def legacy_network():
    # For regression ONLY: equivalent outdoor resistance paths represent
    # the archived constant 0.6 ACH ventilation conductance. The separate
    # ventilation ledger and distinct forcing belong in the next stage.
    c=json.loads((ROOT/'validation/energyplus/EP06_network_contract.json').read_text(encoding='utf-8-sig'))
    paths=list(c['paths']); zones=c['zones']
    for z in zones:
        h=z['volume_m3']*.6/3600*1.2*1005
        paths.append(dict(id='regression_vent_'+z['id'],kind='outdoor',zone_a=z['id'],zone_b=None,reservoir='outdoor',storage_cells=0,storage_mode='resistance_only',storage_capacity_J_K=0,H_W_K=h,area_m2=1,U_W_m2K=h,series_resistances_K_W=[1/h]))
    return assemble_network(zones,paths)

@pytest.mark.parametrize('case',['constant_20/15min','night_setback_17/15min','night_setback_17/6kW'])
def test_fzk_legacy_72h(case):
    bounded=case.endswith('kW'); name='FZK_heating_capacity_benchmark.json' if bounded else 'FZK_heating_benchmark.json'
    data=json.loads((ROOT/'geometry/processed'/name).read_text(encoding='utf-8-sig'))['cases'][case]
    m=legacy_network(); ctrl=HeatingController(TransientSolver(m)); t=m.steady_state([20]*7,0,10)
    cap=[data['zone_cap_W'][z] for z in m.zone_ids] if bounded else None
    targets=daily_heating_schedule(288,900,7,night_C=17 if case.startswith('night') else 20)
    peak_t=peak_q=peak_res=heat=0.
    for i,row in enumerate(data['records']):
        target=np.asarray(row['target_C'] if bounded else [row['target_C'][z] for z in m.zone_ids]); np.testing.assert_array_equal(targets[i],target)
        ref_t=row['air_end_C'] if bounded else [row['zone_end_C'][z] for z in m.zone_ids]
        ref_q=row['heating_W'] if bounded else [row['zone_heating_W'][z] for z in m.zone_ids]
        r=ctrl.step(t,900,row['outdoor_C'],10,targets[i],capacity_W=cap);t=r.thermal.temperature_C
        peak_t=max(peak_t,float(np.max(abs(t[:7]-ref_t)))); peak_q=max(peak_q,float(np.max(abs(r.heating_W-ref_q)))); peak_res=max(peak_res,abs(r.thermal.balance_residual_J));heat+=r.heating_J/3.6e6
    print(f'{case}: max air={peak_t:.9g} K, max heat={peak_q:.9g} W, energy={heat:.9f} kWh, max step residual={peak_res:.9g} J')
    assert peak_t<1e-7 and peak_q<1e-4 and abs(heat-data['heating_kWh'])<1e-6 and peak_res<.01
