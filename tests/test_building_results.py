import csv
from dataclasses import replace
import io
import json
import zipfile
import numpy as np
import pytest
from thermoscene.building_results import export_results,verify_archive,main
from thermoscene.building_simulation import simulate,SimulationConfig
from test_building_transient import single,two
from test_building_weather import epw
from test_building_simulation import CONTRACT,BIM
from thermoscene.building_simulation import load_inputs


def rows(z,name):
    return list(csv.DictReader(io.StringIO(z.read(name).decode())))


@pytest.fixture
def result():
    return simulate(two(),{'a':10,'b':30},[0]*24,SimulationConfig(dt_s=900,initialization='fixed',night_C=17,total_capacity_W=20,ach=.6))


def test_interval_and_zone_roundtrip(tmp_path,result):
    p=tmp_path/'out.zip'; meta=export_results(result,p,provenance={'test':True})
    assert verify_archive(p)==meta
    with zipfile.ZipFile(p) as z:
        a=rows(z,'intervals.csv'); b=rows(z,'zones.csv')
        assert len(a)==96 and len(b)==192
        assert a[0]['start_local_standard']=='2001-01-01T00:00:00'
        assert a[-1]['end_local_standard']=='2001-01-02T00:00:00'
        assert a[0]['duration_s']=='900'
        np.testing.assert_array_equal([float(x['heating_J']) for x in a],result.energy_J[:,0])
        np.testing.assert_array_equal(np.array([float(x['air_endpoint_C']) for x in b]).reshape(96,2),result.air_end_C)
        np.testing.assert_allclose(np.array([float(x['heating_J']) for x in b]).reshape(96,2).sum(1),result.energy_J[:,0],atol=.01)
        assert not rows(z,'monthly.csv')


def test_no_overwrite(tmp_path,result):
    p=tmp_path/'x.zip'; export_results(result,p); old=p.read_bytes()
    with pytest.raises(FileExistsError): export_results(result,p)
    assert p.read_bytes()==old


@pytest.mark.parametrize('bad',[{'outdoor_C':np.array([np.nan])},{'zone_ids':('a','a')},
    {'energy_J':np.zeros((96,6))},{'endpoint_deficit_K':np.zeros((96,2))},
    {'heating_W':np.full((96,2),-1.)},{'air_end_C':np.zeros((96,1))}])
def test_bad_result(tmp_path,result,bad):
    with pytest.raises(ValueError): export_results(replace(result,**bad),tmp_path/'bad.zip')
    assert not (tmp_path/'bad.zip').exists()


def test_manifest_mismatch(tmp_path,result):
    p=tmp_path/'x.zip'; export_results(result,p)
    q=tmp_path/'bad.zip'
    with zipfile.ZipFile(p) as a,zipfile.ZipFile(q,'w') as b:
        for n in a.namelist(): b.writestr(n,a.read(n)+(b' ' if n=='summary.json' else b''))
    with pytest.raises(ValueError,match='Checksum mismatch'): verify_archive(q)


def test_annual_calendar_and_monthly(tmp_path):
    r=simulate(single(),{'a':100},[0]*8760,SimulationConfig(ach=0,initialization='fixed'))
    p=tmp_path/'annual.zip'; meta=export_results(r,p)
    with zipfile.ZipFile(p) as z:
        a=rows(z,'intervals.csv'); m=rows(z,'monthly.csv')
        assert len(a)==8760 and len(m)==12
        assert a[-1]['end_local_standard']=='2002-01-01T00:00:00'
        assert sum(float(x['heating_kWh']) for x in m)==pytest.approx(meta['summary']['heating_kWh'])


def test_actual_contract_export(tmp_path):
    n,v,a,_=load_inputs(CONTRACT,BIM)
    r=simulate(n,v,[0]*24,SimulationConfig(gain_W_m2=2,initialization='fixed'),area_m2_by_zone=a)
    p=tmp_path/'actual.zip'; export_results(r,p)
    with zipfile.ZipFile(p) as z:
        b=rows(z,'zones.csv'); assert len(b)==24*7
        assert {x['zone_id'] for x in b}==set(n.zone_ids)
        assert sum(float(x['heating_J']) for x in b)/3.6e6==pytest.approx(r.summary()['heating_kWh'])


def test_cli(tmp_path):
    w=tmp_path/'weather.epw'; w.write_bytes(epw()); c=tmp_path/'config.json'
    c.write_text(json.dumps({'initialization':'fixed','ach':0.0}))
    contract=tmp_path/'contract.json'
    contract.write_text(json.dumps(dict(zones=[dict(id='a',air_capacity_J_K=100,volume_m3=100)],paths=[dict(id='o',kind='outdoor',zone_a='a',zone_b=None,reservoir='outdoor',storage_cells=0,storage_mode='resistance_only',storage_capacity_J_K=0,H_W_K=5,area_m2=1,U_W_m2K=5,series_resistances_K_W=[.2])],states=1,air_capacity_J_K=100,fabric_capacity_J_K=0,reduced_K_W_K=[[5]],outdoor_vector_W_K=[5],ground_vector_W_K=[0],steady_cases={})))
    p=tmp_path/'out.zip'; args=['--contract',str(contract),'--weather',str(w),'--config',str(c),'--output',str(p)]
    assert main(args)==0
    m=verify_archive(p); assert len(m['provenance']['software']['module_sha256'])==7
    assert m['interval_count']==8760
    with pytest.raises(SystemExit): main(args)
