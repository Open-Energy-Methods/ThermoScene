"""Integration tests for the unified civilian building simulation."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pytest
from thermoscene.building_simulation import SimulationConfig, simulate, load_inputs, main
from test_building_transient import single, two
from test_building_weather import epw
ROOT = Path(__file__).resolve().parents[1]
CONTRACT = ROOT/'validation/energyplus/EP06_network_contract.json'
BIM = ROOT/'geometry/processed/FZK_BIM.json'

@pytest.mark.parametrize('bad',[{'dt_s':0},{'dt_s':7},{'dt_s':True},{'ach':-1},{'gain_W_m2':-1},
    {'night_C':21},{'night_start_hour':6},{'method':'invalid'},{'initialization':'unknown'},
    {'ventilation_forcing':'bad'},{'dt_s':30,'ventilation_forcing':'minute_endpoint_mean'},
    {'max_cycles':0},{'closure_tolerance_K':0},{'total_capacity_W':-1},{'ground_C':float('nan')},
    {'unknown_key':1}])
def test_invalid_config(bad):
    with pytest.raises(ValueError): SimulationConfig.from_dict(bad)

@pytest.mark.parametrize('method',['exact','backward_euler'])
def test_analytical_steady(method):
    r=simulate(single(),{'a':100},[0]*24,SimulationConfig(method=method,gain_W_m2=2),area_m2_by_zone={'a':5})
    s=r.summary()
    assert s['periodic_converged'] and s['closure_K']<1e-8
    assert s['heating_kWh']==pytest.approx((100+20.1*20-10)*24/1000,abs=1e-9)
    assert s['internal_gain_kWh']==pytest.approx(.24)
    assert s['ground_loss_kWh']==0 and abs(s['balance_residual_J'])<1e-7
    assert not r.air_end_C.flags.writeable

def test_fixed_capacity_and_hourly_aggregation():
    c=SimulationConfig(dt_s=900,initialization='fixed',total_capacity_W=20,night_C=17,ach=0)
    r=simulate(two(),{'a':10,'b':30},[0]*24,c)
    assert (r.heating_W<=np.array([5,15])+1e-10).all()
    assert r.summary()['max_endpoint_deficit_K']>0
    assert not r.summary()['periodic_converged'] and r.cycles_including_reported_period==1
    assert r.summary()['peak_hourly_W']==pytest.approx(r.heating_W.sum(1).reshape(24,4).mean(1).max())

def test_separate_interpolated_forcing():
    c=SimulationConfig(dt_s=900,initialization='fixed',ventilation_forcing='minute_endpoint_mean')
    r=simulate(single(),{'a':100},[0,4],c,previous_ventilation_C=8.)
    np.testing.assert_array_equal(r.outdoor_C,[0]*4+[4]*4)
    expected=np.r_[np.linspace(8,0,61)[1:],np.linspace(0,4,61)[1:]].reshape(-1,15).mean(1)
    np.testing.assert_allclose(r.ventilation_outdoor_C,expected,atol=2e-15)
    with pytest.raises(ValueError): simulate(single(),{'a':100},[0,4],c)

def test_periodic_predecessor_and_convergence():
    c=SimulationConfig(ventilation_forcing='minute_endpoint_mean')
    weather=np.arange(24)/2
    r=simulate(single(),{'a':10},weather,c)
    assert r.ventilation_outdoor_C[0]==pytest.approx(weather[-1]+(weather[0]-weather[-1])*61/120)
    assert r.closure_K<=c.closure_tolerance_K
    with pytest.raises(ValueError): simulate(single(),{'a':10},weather,c,previous_ventilation_C=0)
    with pytest.raises(ValueError,match='did not converge'):
        simulate(single(),{'a':10},[30]*24,SimulationConfig(max_cycles=1),initial_C=[0])

@pytest.mark.parametrize('weather,kwargs', [([],{}),([np.nan],{}),([0],{}),([0]*24,{'initial_C':[20,20]}),([0]*24,{'previous_ventilation_C':0})])
def test_bad_inputs(weather,kwargs):
    with pytest.raises(ValueError): simulate(single(),{'a':10},weather,SimulationConfig(),**kwargs)

def test_missing_floor_area():
    with pytest.raises(ValueError,match='Floor areas'):
        simulate(single(),{'a':10},[0]*24,SimulationConfig(gain_W_m2=2))

def test_bim_provenance(tmp_path):
    n,v,a,sha=load_inputs(CONTRACT,BIM)
    assert len(n.C)==349 and sum(v.values())==pytest.approx(470.823185343,abs=1e-6)
    assert sum(a.values())==pytest.approx(173.3424370823)
    assert sha==hashlib.sha256(BIM.read_bytes()).hexdigest()
    p=tmp_path/'bim.json'; p.write_bytes(BIM.read_bytes()+b' ')
    with pytest.raises(ValueError,match='BIM hash mismatch'): load_inputs(CONTRACT,p)

def test_fzk_72h_integration():
    n,v,a,_=load_inputs(CONTRACT,BIM)
    case=json.loads((ROOT/'geometry/processed/FZK_heating_benchmark.json').read_text(encoding='utf-8-sig'))['cases']['night_setback_17/15min']
    rows=case['records']; weather=np.array([row['outdoor_C'] for row in rows]); assert np.all(weather.reshape(-1,4)==weather[::4,None])
    r=simulate(n,v,weather[::4],SimulationConfig(dt_s=900,night_C=17,initialization='fixed'))
    ref=np.array([[row['zone_end_C'][z] for z in n.zone_ids] for row in rows]); q=np.array([[row['zone_heating_W'][z] for z in n.zone_ids] for row in rows])
    assert np.max(np.abs(r.air_end_C-ref))<1e-7 and np.max(np.abs(r.heating_W-q))<1e-4
    assert abs(r.summary()['heating_kWh']-case['heating_kWh'])<1e-6
    print('72h max air delta K:',np.max(np.abs(r.air_end_C-ref)),'max heat delta W:',np.max(np.abs(r.heating_W-q)))

def test_fzk_annual_synthetic_integration():
    n,v,a,_=load_inputs(CONTRACT,BIM)
    r=simulate(n,v,np.zeros(8760),SimulationConfig(night_C=17,gain_W_m2=2),area_m2_by_zone=a)
    s=r.summary()
    ref=json.loads((ROOT/'geometry/processed/FZK_internal_gains_synthetic_regression.json').read_text(encoding='utf-8-sig'))['cases']['night_setback_17/2W_m2']
    keys=['heating_kWh','internal_gain_kWh','envelope_loss_kWh','ground_loss_kWh','ventilation_loss_kWh']
    expected=[ref['heating_kWh'],ref['internal_gains_kWh'],*[ref['net_heat_out_kWh'][k] for k in ('fabric','ground_proxy','ventilation')]]
    np.testing.assert_allclose([s[k] for k in keys],expected,atol=1e-5,rtol=0)
    for key in keys: assert sum(m[key] for m in s['monthly'])==pytest.approx(s[key],abs=1e-7)
    assert r.closure_K<=r.config.closure_tolerance_K and abs(s['balance_residual_J'])<.05
    assert abs(s['storage_residual_J'])<.05 and len(s['monthly'])==12
    json.dumps(s,allow_nan=False)
    print('8760h heating:',s['heating_kWh'],'max archived energy delta kWh:',np.max(np.abs(np.array([s[k] for k in keys])-expected)),'closure K:',r.closure_K,'max step residual J:',r.max_step_residual_J)

def test_cli_end_to_end_and_no_overwrite(tmp_path):
    raw=dict(zones=[dict(id='a',air_capacity_J_K=100,volume_m3=100)],paths=[dict(id='o',kind='outdoor',zone_a='a',zone_b=None,reservoir='outdoor',storage_cells=0,storage_mode='resistance_only',storage_capacity_J_K=0,H_W_K=5,area_m2=1,U_W_m2K=5,series_resistances_K_W=[.2])],states=1,air_capacity_J_K=100,fabric_capacity_J_K=0,reduced_K_W_K=[[5]],outdoor_vector_W_K=[5],ground_vector_W_K=[0],steady_cases={})
    contract=tmp_path/'contract.json'; contract.write_text(json.dumps(raw)); weather=tmp_path/'weather.epw'; weather.write_bytes(epw()); cfg=tmp_path/'config.json'; cfg.write_text(json.dumps({'initialization':'fixed','ach':0.0})); out=tmp_path/'out.json'
    args=['--contract',str(contract),'--weather',str(weather),'--config',str(cfg),'--output',str(out),'--expected-station','107270']
    assert main(args)==0
    report=json.loads(out.read_text()); assert report['summary']['hours']==8760 and report['config']['ach']==0
    assert report['weather']['epw_sha256']==hashlib.sha256(weather.read_bytes()).hexdigest()
    assert report['contract_sha256']==hashlib.sha256(contract.read_bytes()).hexdigest()
    with pytest.raises(SystemExit): main(args)
