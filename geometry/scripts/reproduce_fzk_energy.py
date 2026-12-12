"""Civilian building-energy regression suite; not physical validation."""
import argparse
import datetime as dt
import hashlib
import json
import math
import os
import platform
from pathlib import Path
import subprocess
import sys
import time


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))


def verify(value, expected, tolerance, label):
    if not math.isfinite(value) or abs(value-expected)>tolerance:
        raise ValueError(f'{label}: {value} differs from {expected} by more than {tolerance}')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2])
    parser.add_argument('--synthetic',action='store_true')
    parser.add_argument('--output',type=Path,help='New results directory; never overwrites existing results')
    a=parser.parse_args(); root=a.root.resolve(); scripts=root/'geometry/scripts'; data=root/'geometry/processed'
    bim=data/'FZK_BIM.json'; saved=root/'unreal/Saved/ThermoSceneAudit/FZK_BIM.json'
    if not bim.exists(): bim=saved
    if saved.exists() and bim.exists() and sha(saved)!=sha(bim): raise ValueError('Two different BIM exports; resolve first')
    net=data/'FZK_net_area_audit.json'; mat=data/'FZK_material_candidates_v0_1.json'; ifc=root/'geometry/source/AC20-FZK-Haus.ifc'
    weather=root/'geometry/weather/DEU_BW_Karlsruhe.107270_TMYx.2011-2025.zip'
    inputs=[ifc,bim,net,mat]+([] if a.synthetic else [weather])
    for p in inputs:
        if not p.is_file(): raise FileNotFoundError(p)
    if sha(ifc)!=read(bim)['sha256']: raise ValueError('Source IFC checksum mismatch')
    out=a.output.resolve() if a.output else root/'geometry/reproducibility'/dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    suffix='synthetic_regression' if a.synthetic else 'benchmark'
    tr=out/'FZK_transmission_benchmark.json'; base=[bim,tr,mat]; w='synthetic' if a.synthetic else weather
    annual=out/('FZK_annual_synthetic_regression.json' if a.synthetic else 'FZK_annual_weather_benchmark.json')
    gains=out/f'FZK_internal_gains_{suffix}.json'; solar=out/f'FZK_solar_aperture_{suffix}.json'
    stages=[('transmission','benchmark_fzk_transmission.py',[bim,net],tr),
      ('zone_rc','benchmark_fzk_zone_rc.py',[bim,tr],out/'FZK_zone_rc_benchmark.json'),
      ('fabric_rc','benchmark_fzk_fabric_rc.py',base,out/'FZK_fabric_rc_benchmark.json'),
      ('slab_fvm','benchmark_building_slab_fvm.py',[],out/'building_slab_fvm_benchmark.json'),
      ('coupled_fvm','benchmark_fzk_coupled_fvm.py',base,out/'FZK_coupled_fvm_benchmark.json'),
      ('environment','benchmark_fzk_environment.py',base,out/'FZK_environment_benchmark.json'),
      ('heating','benchmark_fzk_heating.py',base,out/'FZK_heating_benchmark.json'),
      ('capacity','benchmark_fzk_heating_capacity.py',base,out/'FZK_heating_capacity_benchmark.json'),
      ('annual','benchmark_fzk_annual_weather.py',base+[w],annual),
      ('internal_gains','benchmark_fzk_internal_gains.py',base+[w,annual],gains),
      ('solar_aperture','benchmark_fzk_solar_aperture.py',base+[w,gains],solar)]
    source=[scripts/s[1] for s in stages]
    for p in source:
        if not p.is_file(): raise FileNotFoundError(p)
    out.mkdir(parents=True,exist_ok=False)
    import numpy as np
    report={'scope':__doc__,'mode':'synthetic' if a.synthetic else 'Karlsruhe weather','status':'running','python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'inputs':{p.name:sha(p) for p in inputs},'scripts':{p.name:sha(p) for p in source+[Path(__file__).resolve()]},'stages':[]}
    rp=out/'reproduction_report.json'
    def save(): rp.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    env=os.environ.copy()
    for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'): env[k]='1'
    save()
    try:
        for i,(name,script,args,target) in enumerate(stages,1):
            print(f'[{i}/11] {name}',flush=True)
            cmd=[sys.executable,str(scripts/script),*map(str,args),str(target)]
            if a.synthetic and i>=9: cmd.append('--synthetic-test')
            log=out/(name+'.log'); start=time.monotonic()
            with log.open('w',encoding='utf-8') as f:
                r=subprocess.run(cmd,cwd=root,env=env,stdout=f,stderr=subprocess.STDOUT)
            entry={'stage':name,'returncode':r.returncode,'seconds':round(time.monotonic()-start,3),'log':log.name}; report['stages'].append(entry); save()
            if r.returncode: raise RuntimeError(f'{name} failed: {log}')
            d=read(target); count=len(d.get('cases',d.get('scenarios',{})))
            expected={'transmission':3,'fabric_rc':3,'coupled_fvm':11,'environment':3,'heating':6,'capacity':10,'annual':2,'internal_gains':6,'solar_aperture':6}.get(name)
            if expected is not None: verify(count,expected,0,name+' case count')
            if name=='transmission':
                verify(d['outdoor_H_W_K'],128.898504,1e-5,'outdoor H')
                verify(d['ground_proxy_H_W_K'],40.55424,1e-6,'ground H')
            if name=='zone_rc': verify(d['hold_power_W'],2983.512487,1e-4,'hold power')
            if name=='slab_fvm': verify(d['steady']['U_W_m2K'],1.042238069,1e-8,'slab U')
            if name=='coupled_fvm': verify(d['cases']['matched_U/lightweight_cast/N16']['states'],349,0,'states')
            if name=='heating': verify(d['cases']['constant_20/15min']['heating_kWh'],350.2678,.001,'72h heating')
            if name=='capacity': verify(d['cases']['night_setback_17/6kW']['heating_kWh'],316.1869,.001,'capacity heating')
            if i>=9:
                for key,case in d['cases'].items():
                    if not 0<=case['max_year_end_start_difference_K']<.001: raise ValueError('Periodic state failed: '+key)
                    verify(case['annual_energy_residual_J'],0,.1,'annual energy residual: '+key)
                reference=data/target.name
                if reference.exists():
                    ref=read(reference)
                    if ref['status']!=d['status'] or any(ref['input_sha256'][k]!=d['input_sha256'][k] for k in ('bim','materials')): raise ValueError('Incompatible baseline: '+str(reference))
                    if not a.synthetic and ref['weather']['epw_sha256']!=d['weather']['epw_sha256']: raise ValueError('Weather baseline mismatch')
                    if ref['cases'].keys()!=d['cases'].keys(): raise ValueError('Case keys changed')
                    for key,case in d['cases'].items():
                        verify(case['heating_kWh'],ref['cases'][key]['heating_kWh'],.01,key+' heat kWh')
                        verify(case['peak_interval_W'],ref['cases'][key]['peak_interval_W'],.1,key+' peak W')
                        if 'volume_weighted_endpoint_exceedance_26C_Kh' in case:
                            k='volume_weighted_endpoint_exceedance_26C_Kh'; verify(case[k],ref['cases'][key][k],.01,key+' exceedance Kh')
                    entry['reference_sha256']=sha(reference); entry['baseline_comparison']='pass'
                else: entry['baseline_comparison']='not available; internal checks only'
            entry.update(status='pass',output=target.name,output_sha256=sha(target),cases=count); save()
        report['status']='pass'
    except Exception as e:
        report.update(status='failed',error=str(e)); raise
    finally:
        save(); print('Report:',rp,flush=True)
    print('PASS: all 11 numerical stages completed.',flush=True)


if __name__=='__main__': main()
