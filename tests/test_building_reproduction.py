"""Frozen civilian building reproduction gates and synthetic end-to-end test."""
from dataclasses import asdict
import json
from pathlib import Path
import pytest
from thermoscene import building_reproduction as r
from thermoscene.building_weather import parse_epw

ROOT=Path(__file__).resolve().parents[1]
CONTRACT=ROOT/'validation/energyplus/EP06_network_contract.json'
BIM=ROOT/'geometry/processed/FZK_BIM.json'
SCENARIOS=ROOT/'docs/research/EP06/scenarios'


def test_frozen_inputs():
    assert set(r.preflight(CONTRACT,BIM,SCENARIOS))==set(r.CASES)


def test_contract_metadata_and_physics():
    c=r.read_json(CONTRACT)
    c['input_sha256']['net']='changed-provenance-only'
    c['matrix_max_absolute_differences']={}
    assert r.contract_digest(c)==r.CONTRACT_SHA
    c['paths'][0]['H_W_K']+=.01
    assert r.contract_digest(c)!=r.CONTRACT_SHA


def test_config_changed(tmp_path):
    for name in r.CASES:
        data=r.read_json(SCENARIOS/(name+'.json')); data['ach']=.3
        (tmp_path/(name+'.json')).write_text(json.dumps(data))
    with pytest.raises(ValueError,match='configuration mismatch'):
        r.preflight(CONTRACT,BIM,tmp_path)


def test_bim_changed(tmp_path):
    p=tmp_path/'bim.json'; p.write_bytes(BIM.read_bytes()+b'\n')
    with pytest.raises(ValueError,match='BIM byte hash mismatch'):
        r.preflight(CONTRACT,p,SCENARIOS)


def test_synthetic_fixture():
    w=parse_epw(r.synthetic_epw()); assert w.station=='107270' and len(w.dry_bulb_C)==8760 and (w.dry_bulb_C==0).all()


def nominal():
    name=r.CASES[0]
    s=dict(zip(r.METRICS,r.TARGETS['karlsruhe'][0])); s.update(periodic_converged=True,closure_K=0.,max_step_residual_J=0.,balance_residual_J=0.,storage_residual_J=0.,max_endpoint_deficit_K=0.,storage_change_kWh=0.)
    return {'interval_count':8760,'zone_ids':list(range(7)),'config':asdict(r.CONFIGS[name]),'summary':s}


def test_actual_regression_gate():
    errors=r.gate_case(nominal(),r.CASES[0],'karlsruhe'); assert len(errors)==12 and all(v['absolute_error']==0 for v in errors.values())


@pytest.mark.parametrize('key,value',[('heating_kWh',19623.),('peak_hourly_W',5820.),('closure_K',.01),('max_step_residual_J',float('nan')),('periodic_converged',False)])
def test_bad_annual_gate(key,value):
    m=nominal(); m['summary'][key]=value
    with pytest.raises(ValueError): r.gate_case(m,r.CASES[0],'karlsruhe')


def test_historical_failures_retained():
    a={'audit_status':'PASS','external_hash_checked':True,'payload_count':26,'report_count':12,'scalar_checks_recomputed':164,'weather_epw_sha256':r.EPW_SHA,'reports':{k:{'status':v} for k,v in r.HISTORICAL.items()}}
    r.gate_evidence(a); a['reports']['D3B']['status']='PASS'
    with pytest.raises(ValueError,match='qualification matrix'): r.gate_evidence(a)


def test_failed_report(tmp_path):
    p=tmp_path/'failed'; code=r.main(['--contract',str(tmp_path/'missing'),'--bim',str(BIM),'--scenarios',str(SCENARIOS),'--synthetic','--output',str(p)])
    assert code==1 and r.read_json(p/'reproduction_report.json')['status']=='FAIL'
    before=(p/'reproduction_report.json').read_bytes()
    assert r.main(['--contract',str(CONTRACT),'--bim',str(BIM),'--scenarios',str(SCENARIOS),'--synthetic','--output',str(p)])==1
    assert (p/'reproduction_report.json').read_bytes()==before


def test_real_requires_evidence(tmp_path):
    with pytest.raises(ValueError,match='requires weather and evidence'):
        r.reproduce(contract=CONTRACT,bim=BIM,scenarios=SCENARIOS,output=tmp_path/'missing',weather='dummy')
    assert not (tmp_path/'missing').exists()


def test_synthetic_end_to_end(tmp_path):
    out=tmp_path/'reproduction'
    rep=r.reproduce(contract=CONTRACT,bim=BIM,scenarios=SCENARIOS,output=out,synthetic=True)
    assert rep['status']=='PASS_SYNTHETIC_ONLY' and rep['gates']['archived_evidence']=='NOT_RUN_SYNTHETIC'
    assert rep['gates']['semantic_comparison']=='PASS'
    assert set(rep['outputs'])=={'synthetic_fixture.epw','constant_20_ventilation.zip','night_setback_gains.zip','annual_comparison.zip'}
    assert all(r.record(out/name)==rec for name,rec in rep['outputs'].items())
    assert r.read_json(out/'reproduction_report.json')==rep
