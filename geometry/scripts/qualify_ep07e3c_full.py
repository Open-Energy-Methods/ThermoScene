#!/usr/bin/env python3
"""EP07-E3C: execute and qualify continuous experiment predictions, without observations."""
import argparse, csv, datetime as dt, hashlib, json, math, os, platform, sys, tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import scipy
import replay_ep07e3b_experiment as replay

PRIMARY_HOURS=888
PHASES={'initialization':48,'constant_30':168,'ROLBS':360,'reinitialization':144,'free_float_to_logged_end':168}
# The phase labels themselves are checked against the actual upstream input sequence.
ROOMS=tuple(replay.ROOMS)
START=dt.datetime.fromisoformat('2013-08-21T00:00:00+01:00')
BASE_REPLAY=replay.Replay
SCRIPT_NAMES=('qualify_ep07e3c_full.py','replay_ep07e3b_experiment.py','benchmark_ep07e3a_network.py','benchmark_ep07e2_airflow.py','benchmark_ep07d2_glazing.py')

def check(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()

def read(p): return json.loads(p.read_text(encoding='utf-8'))

def write(p,obj):
    tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(tmp,p)

def input_paths(a):
    return {k:getattr(a,k) for k in ('geometry','construction','network')}|{k:getattr(a,k)/'manifest.json' for k in ('prepared','solar','glazing','longwave','airflow')}

def identities(a):
    folder=Path(__file__).resolve().parent
    p=read(a.prepared/'manifest.json');l=read(a.longwave/'manifest.json');g=read(a.glazing/'manifest.json');tables={}
    for minutes in (10,60):
        for name in [f'weather_{minutes}min.csv',*[f'{h}_inputs_{minutes}min.csv' for h in ('N2','O5')]]:
            path=a.prepared/name;tables['prepared/'+name]=sha(path);check(tables['prepared/'+name]==p['files'][name]['sha256'],'Prepared input hash mismatch: '+name)
        for directory,name,expected in [(a.longwave,f'exterior_longwave_{minutes}min.csv',l['resolutions'][str(minutes)]['sha256']),(a.glazing,f'glazing_{minutes}min.csv',g['resolutions'][str(minutes)]['file_sha256'])]:
            path=directory/name;tables[name]=sha(path);check(tables[name]==expected,'Radiation input hash mismatch: '+name)
    return {'inputs':{k:sha(p) for k,p in input_paths(a).items()},'consumed_tables':tables,'scripts':{n:sha(folder/n) for n in SCRIPT_NAMES},'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform()}}

def settings(cells,minutes=60,initial_C=20.,kp=1000.,rtol=2e-7):
    return dict(cells=cells,minutes=minutes,initial_C=initial_C,kp=kp,cap=2000.,rtol=rtol,duct='physical')

CASES={'hourly_n16':settings(16),'hourly_n32':settings(32),'native10_n16':settings(16,10),'hourly_n16_init25':settings(16,initial_C=25.),'hourly_n16_kp4000':settings(16,kp=4000.),'hourly_n16_tight':settings(16,rtol=2e-8)}

def expected_grid(rows,hours,minutes,house):
    check(len(rows)==hours*60//minutes,'Interval count')
    for i,r in enumerate(rows):
        start=START+dt.timedelta(minutes=i*minutes)
        check(r['house']==house and dt.datetime.fromisoformat(r['interval_start'])==start and dt.datetime.fromisoformat(r['interval_end'])==start+dt.timedelta(minutes=minutes) and int(r['dt_s'])==60*minutes,'Prediction grid mismatch')
        vals=[float(r[k]) for k in (*[q+'_mean_C' for q in ROOMS],*[q+'_end_C' for q in ROOMS],*[q+'_heater_mean_W' for q in ROOMS],*[f'surface_{j:03d}_end_C' for j in range(123)],'heater_kWh','storage_change_kWh','energy_residual_J','airflow_and_cellar_duct_kWh','boundary_convection_kWh','exterior_longwave_kWh','absorbed_and_transmitted_solar_kWh')]
        check(all(map(math.isfinite,vals)),'Nonfinite prediction')
        check(abs(sum(float(r[q+'_heater_mean_W']) for q in ROOMS)*minutes/60/1000-float(r['heater_kWh']))<1e-8,'Heater ledger mismatch')
        rhs=sum(float(r[k]) for k in ('heater_kWh','airflow_and_cellar_duct_kWh','boundary_convection_kWh','exterior_longwave_kWh','absorbed_and_transmitted_solar_kWh'))
        check(abs(float(r['storage_change_kWh'])-rhs)*3.6e6<.4,'Per-interval energy ledger mismatch')
    if hours==PRIMARY_HOURS:
        # Validate ordered block lengths rather than assuming spelling of phase labels.
        blocks=[]
        for r in rows:
            if not blocks or blocks[-1][0]!=r['phase']:blocks.append([r['phase'],0])
            blocks[-1][1]+=minutes/60
        check([(k,round(v,6)) for k,v in blocks]==list(PHASES.items()),f'Phase duration mismatch {blocks}')
    return rows

def read_case(folder,ident,cfg,house,hours):
    m=read(folder/'manifest.json')
    check(m['identity']==ident and m['settings']==cfg and m['house']==house and m['hours']==hours,'Existing case identity/settings mismatch; use new output directory')
    p=folder/m['report']['file'];check(sha(p)==m['report']['sha256'],'Prediction checksum mismatch')
    check(m['report']['max_integrated_energy_J']<.2 and m['report']['max_surface_W']<1e-6 and m['report']['max_instant_energy_W']<1e-5,'Numerical acceptance failure')
    with p.open(newline='',encoding='utf-8') as f: rows=list(csv.DictReader(f))
    return m,expected_grid(rows,hours,cfg['minutes'],house)

def run_case(a,ident,name,cfg,house,hours):
    dest=a.output_dir/name/house
    if dest.exists():
        m,rows=read_case(dest,ident,cfg,house,hours);print('REUSE',name,house,flush=True);return m,rows
    dest.parent.mkdir(parents=True,exist_ok=True)
    # Completed cases are atomic; a failed/aborted house is not labelled successful.
    with tempfile.TemporaryDirectory(prefix='.running-',dir=dest.parent) as tmp:
        p=Path(tmp);o=SimpleNamespace(**vars(a));o.__dict__.update(cfg,output_dir=p,houses=[house],start_hour=0,hours=hours)
        g,c,l,data=replay.load_inputs(o)
        class InitialReplay(BASE_REPLAY):
            def initial(self):
                y=super().initial();y[:len(self.C)]=cfg['initial_C']+273.15;return y
        replay.Replay=InitialReplay
        try:report=replay.simulate(g,c,l,data[house],o,house)
        finally:replay.Replay=BASE_REPLAY
        model=BASE_REPLAY(g,c,l,cfg['cells'],False)
        m=dict(status='PASS_continuous_replay_numerics_not_empirical_validation',identity=ident,settings=cfg,house=house,hours=hours,room_order=list(ROOMS),surface_mapping=[dict(id=i,**v) for i,v in enumerate(model.s)],report=report)
        write(p/'manifest.json',m);result=read_case(p,ident,cfg,house,hours)
        # Move only after complete validation. No restart from an arbitrary phase.
        os.replace(p,dest)
    return result

def align_hourly(rows,minutes):
    n=60//minutes;check(len(rows)%n==0,'Incomplete aggregation bins')
    out=[]
    means=[q+'_mean_C' for q in ROOMS];ends=[q+'_end_C' for q in ROOMS]+[f'surface_{j:03d}_end_C' for j in range(123)]
    for i in range(0,len(rows),n):
        block=rows[i:i+n];check(len({r['phase'] for r in block})==1,'Phase crossing in aggregation')
        r={'interval_end':block[-1]['interval_end'],'phase':block[-1]['phase'],'outage_review':any(x['outage_review'] not in ('0','False','false','') for x in block),'heater_kWh':sum(float(x['heater_kWh']) for x in block)}
        r.update({k:sum(float(x[k]) for x in block)/n for k in means});r.update({k:float(block[-1][k]) for k in ends});out.append(r)
    return out

def compare(base,other,base_m,other_m):
    b=align_hourly(base,base_m);f=align_hourly(other,other_m)
    check(len(b)==len(f) and all(x['interval_end']==y['interval_end'] and x['phase']==y['phase'] for x,y in zip(b,f)),'Comparison alignment')
    phases=list(dict.fromkeys(r['phase'] for r in b));result={}
    for phase in ['all',*phases]:
        pairs=[(x,y) for x,y in zip(b,f) if phase=='all' or x['phase']==phase]
        air=np.array([[y[q+'_mean_C']-x[q+'_mean_C'] for q in ROOMS] for x,y in pairs]);end=np.array([[y[q+'_end_C']-x[q+'_end_C'] for q in ROOMS] for x,y in pairs]);surf=np.array([[y[f'surface_{j:03d}_end_C']-x[f'surface_{j:03d}_end_C'] for j in range(123)] for x,y in pairs]);e0=sum(x['heater_kWh'] for x,y in pairs);e1=sum(y['heater_kWh'] for x,y in pairs)
        result[phase]=dict(hours=len(pairs),air_mean_max_K=float(np.max(abs(air))),air_mean_rms_K=float(np.sqrt(np.mean(air**2))),air_endpoint_max_K=float(np.max(abs(end))),surface_endpoint_max_K=float(np.max(abs(surf))),base_heating_kWh=e0,other_heating_kWh=e1,heating_delta_kWh=e1-e0,heating_relative_delta=abs(e1-e0)/max(abs(e1),1.))
    return result

def gate(metrics,kind):
    # A priori engineering numerical criteria; not empirical accuracy targets.
    lim={'mesh':(.05,.05,.1,.005),'tight':(.002,.002,.005,.0005)}[kind]
    keys=('air_mean_max_K','air_endpoint_max_K','surface_endpoint_max_K','heating_relative_delta')
    return all(all(v[k]<=l for k,l in zip(keys,lim)) for v in metrics.values())

def self_test():
    # Constant synthetic time series: native 10-min averages and endpoints align exactly.
    def make(minutes):
        result=[]
        for i in range(60//minutes):
            r=dict(interval_end=(START+dt.timedelta(minutes=(i+1)*minutes)).isoformat(),phase='initialization',outage_review='0',heater_kWh=minutes/60)
            r.update({q+'_mean_C':20. for q in ROOMS});r.update({q+'_end_C':20. for q in ROOMS});r.update({f'surface_{j:03d}_end_C':20. for j in range(123)});result.append(r)
        return result
    b=make(60);f=make(10);r=compare(b,f,60,10);check(gate(r,'mesh') and r['all']['air_mean_max_K']==0 and abs(r['all']['heating_delta_kWh'])<1e-12,'Aggregation self-test')
    f[-1]['surface_000_end_C']=21.;check(not gate(compare(b,f,60,10),'mesh'),'Mesh failure self-test')
    f[-1]['interval_end']='2013-08-21T02:00:00+01:00'
    try:compare(b,f,60,10)
    except ValueError:pass
    else:raise ValueError('Misalignment acceptance')
    print('PASS_E3C_comparison_self_tests')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true')
    for k in ('geometry','construction','longwave','prepared','solar','glazing','airflow','network','output-dir'):p.add_argument('--'+k,type=Path)
    p.add_argument('--stage',choices=('smoke','baseline','mesh','resolution','sensitivity','all'),default='baseline');p.add_argument('--houses',nargs='+',choices=('N2','O5'),default=['N2','O5']);a=p.parse_args();self_test()
    if a.self_test:return
    check(all(getattr(a,k.replace('-','_')) is not None for k in ('geometry','construction','longwave','prepared','solar','glazing','airflow','network','output-dir')),'Required source paths')
    check(len(a.houses)==len(set(a.houses)),'Duplicate houses')
    a.output_dir.mkdir(parents=True,exist_ok=True);ident=identities(a);hours=2 if a.stage=='smoke' else PRIMARY_HOURS
    matrix={'smoke':['hourly_n16','hourly_n32'],'baseline':['hourly_n16'],'mesh':['hourly_n16','hourly_n32','hourly_n16_tight'],'resolution':['hourly_n16','native10_n16'],'sensitivity':['hourly_n16','hourly_n16_init25','hourly_n16_kp4000'],'all':list(CASES)}[a.stage]
    results={};reports={};comparisons={};gates={}
    for house in a.houses:
        results[house]={};reports[house]={};comparisons[house]={};gates[house]={}
        for name in matrix:
            m,rows=run_case(a,ident,name,CASES[name],house,hours);results[house][name]=rows;reports[house][name]=m['report']
            if name=='hourly_n16':continue
            v=compare(results[house]['hourly_n16'],rows,60,CASES[name]['minutes']);comparisons[house][name]=v
            kind={'hourly_n32':'mesh','hourly_n16_tight':'tight'}.get(name)
            if kind:gates[house][kind]=gate(v,kind)
    complete=hours==PRIMARY_HOURS and set(a.houses)=={'N2','O5'};has_mesh=complete and all(set(g)=={'mesh','tight'} for g in gates.values());passed=has_mesh and all(all(g.values()) for g in gates.values())
    status=('PASS_hourly_numerical_screen_not_empirical_validation' if passed else 'FAIL_hourly_numerical_screen' if has_mesh else 'PASS_replay_execution_only_not_qualified')
    write(a.output_dir/f'summary_{a.stage}.json',dict(status=status,stage=a.stage,hours=hours,identity=ident,cases={k:CASES[k] for k in matrix},reports=reports,comparisons=comparisons,gates=gates,limits={'mesh':{'air_mean_K':.05,'air_endpoint_K':.05,'surface_endpoint_K':.1,'heating_relative':.005},'tight':{'air_mean_K':.002,'air_endpoint_K':.002,'surface_endpoint_K':.005,'heating_relative':.0005}},notes=['No observed room temperature or measured setpoint-phase heating consumed.','Mesh and tolerance gates applied to each phase and all hours; relative heating denominator floored at 1 kWh.','Native vs hourly compares different measured input series, not pure numerical timestep convergence.','Initialization and controller sensitivity are diagnostics, not calibrated alternatives.','All cases keep physical duct assumptions, no thermal bridges.','Hourly numerical screen does not qualify ten-minute spatial mesh.']))
    print(status,flush=True)
    if has_mesh and not passed:sys.exit(2)
if __name__=='__main__':main()
