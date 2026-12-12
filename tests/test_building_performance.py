"""Read-only performance analysis regression tests (civilian buildings)."""
import csv
import hashlib
import io
import json
import zipfile
import numpy as np
import pytest
from thermoscene.building_results import export_results
from thermoscene.building_simulation import simulate, SimulationConfig, load_inputs
from thermoscene.building_performance import read_annual, compare, compatible, zone_labels, main
from test_building_transient import single
from test_building_simulation import CONTRACT, BIM

@pytest.fixture(scope='module')
def annual(tmp_path_factory):
    root=tmp_path_factory.mktemp('performance'); n,v,area,bim=load_inputs(CONTRACT,BIM)
    t=np.zeros(8760); provenance={'contract_sha256':n.source_sha256,'bim_sha256':bim,'weather':{'epw_sha256':'a'*64,'source':'synthetic fixture; not real EPW'}}
    for key,cfg in [('base',SimulationConfig()),('candidate',SimulationConfig(night_C=17,gain_W_m2=2))]:
        r=simulate(n,v,t,cfg,area_m2_by_zone=area)
        export_results(r,root/(key+'.zip'),provenance=provenance)
    return root

@pytest.fixture(scope='module')
def data(annual):
    return read_annual(annual/'base.zip'),read_annual(annual/'candidate.zip')

def test_annual_ledgers(data):
    a,b=data
    assert a['air'].shape==b['air'].shape==(8760,7)
    assert b['meta']['summary']['heating_kWh']==pytest.approx(37520.91795351294,abs=1e-5)
    assert b['monthly'].sum(0)[0]==pytest.approx(b['zone_kWh'].sum(),abs=1e-7)

def test_zone_labels(data):
    a,_=data; names=zone_labels(a,CONTRACT)
    assert len(names)==7 and any('Galerie' in x for x in names)
    assert zone_labels(a)[0]=='Z01'

def test_comparison(data):
    a,b=data; r=compare(a,b,zone_labels(a,CONTRACT))
    assert r['heating_reduction_pct']>0
    assert set(r['config_changes'])=={'night_C','gain_W_m2'}
    assert r['recovery']['hour_count']==365
    assert r['recovery']['worst_hour_index']%24==6
    assert r['baseline']['peak_hourly_W']==pytest.approx(a['hourly'].max())
    assert r['candidate_peak_day_of_year']==np.argmax(b['hourly'])//24+1
    assert compare(a,a,zone_labels(a))['recovery'] is None

@pytest.mark.parametrize('bad',['identity','dt','weather','contract','outdoor'])
def test_incompatible(data,bad):
    a,b=data; b=dict(b); b['meta']=json.loads(json.dumps(b['meta']))
    if bad=='identity': b['ids']=b['ids'][::-1]
    if bad=='dt': b['dt']=900
    if bad=='weather': b['meta']['provenance']['weather']['epw_sha256']='b'*64
    if bad=='contract': b['meta']['provenance']['contract_sha256']='b'*64
    if bad=='outdoor': b['outdoor']=b['outdoor']+1
    with pytest.raises(ValueError): compatible(a,b)

def mutate(src,dest,name,transform,rehash=True):
    with zipfile.ZipFile(src) as z: payload={n:z.read(n) for n in z.namelist()}
    payload[name]=transform(payload[name])
    if rehash:
        m=json.loads(payload['manifest.json']); m['files'][name]={'sha256':hashlib.sha256(payload[name]).hexdigest(),'bytes':len(payload[name])}; payload['manifest.json']=json.dumps(m).encode()
    with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in payload.items(): z.writestr(k,v)

def replace_csv(raw,key,value):
    reader=csv.DictReader(io.StringIO(raw.decode())); rows=list(reader); rows[0][key]=value
    out=io.StringIO(); w=csv.DictWriter(out,fieldnames=reader.fieldnames); w.writeheader(); w.writerows(rows)
    return out.getvalue().encode()

@pytest.mark.parametrize('name,key,value,rehash',[('intervals.csv','heating_mean_W','99999',False),('intervals.csv','start_local_standard','2001-01-02T00:00:00',True),('zones.csv','heating_J','999999999',True),('monthly.csv','heating_kWh','0',True),('zones.csv','air_endpoint_C','nan',True)])
def test_bad_payload(annual,tmp_path,name,key,value,rehash):
    p=tmp_path/'bad.zip'; mutate(annual/'base.zip',p,name,lambda raw:replace_csv(raw,key,value),rehash)
    with pytest.raises(ValueError): read_annual(p)

def test_nonannual_rejected(tmp_path):
    p=tmp_path/'short.zip'; r=simulate(single(),{'a':100},[0]*24,SimulationConfig(initialization='fixed')); export_results(r,p)
    with pytest.raises(ValueError,match='annual'): read_annual(p)

def test_wrong_label_contract(tmp_path,data):
    p=tmp_path/'different.json'; p.write_bytes(CONTRACT.read_bytes()+b' ')
    with pytest.raises(ValueError,match='checksum'): zone_labels(data[0],p)

def test_cli_plots_and_no_overwrite(annual,tmp_path):
    p=tmp_path/'comparison.zip'; args=['--baseline',str(annual/'base.zip'),'--candidate',str(annual/'candidate.zip'),'--contract',str(CONTRACT),'--output',str(p)]
    assert main(args)==0
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        m=json.loads(z.read('manifest.json')); assert len(m['files'])==11
        for k,v in m['files'].items(): assert hashlib.sha256(z.read(k)).hexdigest()==v['sha256'] and len(z.read(k))==v['bytes']
        assert len([n for n in z.namelist() if n.endswith('.png')])==7
        assert all(z.read(n).startswith(b'\x89PNG') for n in z.namelist() if n.endswith('.png'))
    old=p.read_bytes()
    with pytest.raises(FileExistsError): main(args)
    assert p.read_bytes()==old


def test_subhourly_aggregation(tmp_path):
    p=tmp_path/'half_hour.zip'
    r=simulate(single(),{'a':100},[0]*8760,SimulationConfig(dt_s=1800,initialization='fixed',ach=0))
    export_results(r,p)
    a=read_annual(p)
    assert a['air'].shape==(17520,1)
    assert len(a['hourly'])==8760
    assert a['hourly'].max()==pytest.approx(r.summary()['peak_hourly_W'])
    assert a['monthly'].sum(0)[0]==pytest.approx(r.summary()['heating_kWh'])
