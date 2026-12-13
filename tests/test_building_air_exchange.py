"""Sensible ventilation and gains, separate energy accounting."""
import json
from pathlib import Path
import numpy as np
import pytest
from thermoscene.building_network import load_ep06_contract
from thermoscene.building_air_exchange import AirExchangeModel, floor_area_gains
from thermoscene.building_control import HeatingController, daily_heating_schedule
from thermoscene.building_transient import TransientSolver
from test_building_transient import single, two

ROOT = Path(__file__).resolve().parents[1]

@pytest.mark.parametrize('method',['exact','backward_euler'])
@pytest.mark.parametrize('vent',[0., 10., 30.])
def test_steady_separate_boundaries(method,vent):
    m=single(); model=AirExchangeModel(m, {'a':100}, ach=.6, method=method)
    h=20.1; expected=100+h*(20-vent)-10
    # Allow signed ventilation; the 30 C case free-floats if heating is zero.
    r=model.step([20],60,0,10,[20],ventilation_outdoor_C=vent,zone_gain_W=[10])
    e=r.energy
    assert abs(e.balance_residual_J)<1e-8
    if expected>=0:
        np.testing.assert_allclose(r.control.heating_W,[expected],atol=1e-8)
        assert abs(e.envelope_loss_J-6000)<1e-7
        assert abs(e.ventilation_loss_J-h*(20-vent)*60)<1e-7
    else:
        assert r.control.heating_W[0]==0 and r.control.thermal.temperature_C[0]>20
        assert e.ventilation_loss_J<0
    assert e.internal_gain_J==600

@pytest.mark.parametrize('method',['exact','backward_euler'])
def test_zero_vent_regression(method):
    m=two(); t=m.steady_state([20,20],0,10); gain=[10,20]
    r=AirExchangeModel(m,{'a':10,'b':20},method=method).step(t,900,0,10,[19,21],zone_gain_W=gain)
    ref=HeatingController(TransientSolver(m,method)).step(t,900,0,10,[19,21],zone_gain_W=gain)
    np.testing.assert_array_equal(r.control.thermal.temperature_C,ref.thermal.temperature_C)
    assert r.energy.ventilation_loss_J==0
    assert abs(r.energy.envelope_loss_J-ref.thermal.outdoor_loss_J)<1e-7

@pytest.mark.parametrize('method',['exact','backward_euler'])
def test_variable_forcing_capacity_and_conservation(method):
    m=two(); t=m.steady_state([20,20],0,10); initial=t.copy()
    model=AirExchangeModel(m,{'b':20,'a':10},ach={'b':.6,'a':.3},method=method)
    np.testing.assert_allclose(model.flow_m3_s,[10*.3/3600,20*.6/3600])
    expected=0.
    for i in range(24):
        r=model.step(t,600,0,10,[21,20],ventilation_outdoor_C=4*np.sin(i),zone_gain_W=[1,2],capacity_W=[0,5]); t=r.control.thermal.temperature_C; e=r.energy
        assert r.control.heating_W[0]==0 and r.control.heating_W[1]<=5
        assert abs(e.balance_residual_J)<1e-6
        assert abs(e.zone_ventilation_loss_J.sum()-e.ventilation_loss_J)<1e-9
        expected+=e.heating_J+e.internal_gain_J-e.envelope_loss_J-e.ground_loss_J-e.ventilation_loss_J
    assert abs(m.C@(t-initial)-expected)<1e-5

@pytest.mark.parametrize('vol,kwargs', [({'a':0},{}),({'a':-1},{}),({'b':10},{}),({'a':10,'b':20},{}),({'a':np.nan},{}),({'a':10},{'ach':-1}),({'a':10},{'ach':True}),({'a':10},{'ach':{'b':.6}}),({'a':10},{'density_kg_m3':0}),({'a':10},{'cp_J_kgK':np.inf})])
def test_invalid_model(vol,kwargs):
    with pytest.raises(ValueError): AirExchangeModel(single(),vol,**kwargs)

@pytest.mark.parametrize('area,intensity',[({'a':0},2),({'b':2},2),({'a':1},-1),({'a':1},np.nan)])
def test_bad_floor_gains(area,intensity):
    with pytest.raises(ValueError): floor_area_gains(single(),area,intensity)

@pytest.mark.parametrize('kwargs',[{'zone_gain_W':[-1]}, {'zone_gain_W':[np.nan]}, {'ventilation_outdoor_C':np.nan}])
def test_bad_step(kwargs):
    with pytest.raises(ValueError): AirExchangeModel(single(),{'a':10}).step([20],60,0,10,[20],**kwargs)


def fzk():
    p=ROOT/'validation/energyplus/EP06_network_contract.json'; c=json.loads(p.read_text(encoding='utf-8-sig')); m=load_ep06_contract(p)
    v={z['id']:z['volume_m3'] for z in c['zones']}
    bim=json.loads((ROOT/'geometry/processed/FZK_BIM.json').read_text(encoding='utf-8-sig'))
    area={e['global_id']:e['properties_raw']['BaseQuantities']['NetFloorArea'] for e in bim['elements'] if e['ifc_class']=='IfcSpace'}
    return m,v,area


def test_fzk_steady_gain_ledger():
    m,v,area=fzk(); model=AirExchangeModel(m,v,ach=.6); gain=floor_area_gains(m,area,2.)
    assert abs(gain.sum()-346.6848741646)<1e-8
    assert abs(model.H_W_K.sum()-94.635460260)<1e-6
    t=m.steady_state([20]*7,0,10); r=model.step(t,86400,0,10,[20]*7,zone_gain_W=gain); e=r.energy
    np.testing.assert_allclose(r.control.thermal.temperature_C,t,atol=1e-8)
    assert abs(e.heating_J/3.6e6-108.708883637)<1e-6
    assert abs(e.internal_gain_J/3.6e6-8.32043697995)<1e-8
    assert abs(e.balance_residual_J)<.01


def test_fzk_72h_separate_ledger():
    m,v,area=fzk(); model=AirExchangeModel(m,v,ach=.6); t=m.steady_state([20]*7,0,10); initial=t.copy()
    case=json.loads((ROOT/'geometry/processed/FZK_heating_benchmark.json').read_text(encoding='utf-8-sig'))['cases']['night_setback_17/15min']
    ledger=np.zeros(6); peak_t=peak_q=max_res=0.
    for row in case['records']:
        r=model.step(t,900,row['outdoor_C'],10,[row['target_C'][z] for z in m.zone_ids]); t=r.control.thermal.temperature_C; e=r.energy
        peak_t=max(peak_t,np.max(np.abs(t[:7]-[row['zone_end_C'][z] for z in m.zone_ids])))
        peak_q=max(peak_q,np.max(np.abs(r.control.heating_W-[row['zone_heating_W'][z] for z in m.zone_ids])))
        max_res=max(max_res,abs(e.balance_residual_J)); ledger+=np.array([e.heating_J,e.internal_gain_J,e.envelope_loss_J,e.ground_loss_J,e.ventilation_loss_J,e.storage_change_J])/3.6e6
    assert peak_t<1e-7 and peak_q<1e-4 and max_res<.01
    assert abs(ledger[0]-case['heating_kWh'])<1e-6
    assert abs(ledger[5]-m.C@(t-initial)/3.6e6)<1e-8
    assert abs(ledger[2:6].sum()-ledger[:2].sum())<1e-8
    print('FZK 72h ledger kWh (heat,gain,envelope,ground,vent,storage):',ledger.tolist(),'max residual J:',max_res)


def test_fzk_synthetic_annual_gains():
    m,v,area=fzk(); model=AirExchangeModel(m,v,ach=.6); gain=floor_area_gains(m,area,2.); t=m.steady_state([20]*7,0,10)
    # A full constant-weather year with cyclic daily operation. First converge
    # the daily state, then run all 8760 hourly steps and compare archived totals.
    targets=daily_heating_schedule(24,3600,7)
    for day in range(365):
        initial=t.copy()
        for target in targets: t=model.step(t,3600,0,10,target,zone_gain_W=gain).control.thermal.temperature_C
        if np.max(np.abs(t-initial))<1e-10: break
    else: raise AssertionError('Daily warmup did not converge')
    initial=t.copy(); total=np.zeros(6); max_res=0.
    for i in range(8760):
        r=model.step(t,3600,0,10,targets[i%24],zone_gain_W=gain); t=r.control.thermal.temperature_C; e=r.energy
        total+=np.array([e.heating_J,e.internal_gain_J,e.envelope_loss_J,e.ground_loss_J,e.ventilation_loss_J,e.storage_change_J])/3.6e6
        max_res=max(max_res,abs(e.balance_residual_J))
    archived=json.loads((ROOT/'geometry/processed/FZK_internal_gains_synthetic_regression.json').read_text(encoding='utf-8-sig'))['cases']['night_setback_17/2W_m2']
    ref=[archived['heating_kWh'],archived['internal_gains_kWh'],*[archived['net_heat_out_kWh'][k] for k in ('fabric','ground_proxy','ventilation')]]
    # Archived initial state uses repeated-year warmup; daily warmup converges
    # to the same periodic year for this constant outdoor forcing.
    np.testing.assert_allclose(total[:5],ref,atol=1e-5,rtol=0)
    assert abs(total[5])<1e-7 and np.max(np.abs(t-initial))<1e-8
    assert max_res<.01
    print('FZK annual synthetic ledger kWh:',total.tolist(),'max archived delta kWh:',np.max(np.abs(total[:5]-ref)),'max step residual J:',max_res)
