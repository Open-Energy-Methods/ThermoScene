"""Frozen civilian FZK-Haus sensible-energy reproduction, not EnergyPlus rerun."""
import argparse
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import platform
import sys

from . import building_results as results
from . import building_performance as performance
from .building_simulation import SimulationConfig
from .building_verification import audit_archive
from .building_weather import CALENDAR

EPW_SHA = '2f78dc3aa8fe41a35d618fffb22a953013bb0e04da299d855da28e2bdb541e2d'
EVIDENCE_SHA = '05830a60b5a090ad1654df2a10851b04e82d2134196b4876de48a684a85f7375'
BIM_SHA = 'eae806f3cdd47c014f434bae4565694321acc9740ba998b6759c82b48b5b2f5a'
CONTRACT_SHA = '3bf95949fc3e55afdb3ef8d60dbc83c3a55be279304c6a5e94324c537c2b2058'
CASES = ('constant_20_ventilation', 'night_setback_gains')
CONFIGS = {CASES[0]: SimulationConfig(), CASES[1]: SimulationConfig(night_C=17, gain_W_m2=2)}
# Stage 6 Windows outputs and archived constant-zero-C synthetic regression.
TARGETS = {
    'karlsruhe': ((19622.721551,5819.490675,0.,9252.612422,3579.018969,6791.090160),
                  (15429.305316,9498.849816,3036.959498,8674.984143,3411.134457,6380.146214)),
    'synthetic': ((42715.702025203864,4876.221692375781,0.),
                  (37520.917953497075,8608.499407286112,3036.9594976816647))}
METRICS = ('heating_kWh','peak_hourly_W','internal_gain_kWh','envelope_loss_kWh','ground_loss_kWh','ventilation_loss_kWh')
HISTORICAL = {'B':'PASS','C1':'PASS','C2':'FAIL','C2-diagnostics':'DIAGNOSTIC',
              'C2-replay':'DIAGNOSTIC','C2-lag':'DIAGNOSTIC','C2-closeout':'DIAGNOSTIC',
              'D1':'PASS','D2A':'PASS','D2B':'PASS','D3A':'PASS','D3B':'FAIL'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def record(path):
    raw = Path(path).read_bytes()
    return {'sha256':sha(raw),'bytes':len(raw)}


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def write_json(path, data):
    with Path(path).open('x',encoding='utf-8') as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write('\n')


def contract_digest(data):
    # Two known copies differ only in provenance/roundoff-diagnostic fields.
    data = {k:v for k,v in data.items() if k not in ('input_sha256','matrix_max_absolute_differences')}
    return sha(json.dumps(data,sort_keys=True,separators=(',',':'),allow_nan=False).encode())


def preflight(contract,bim,scenarios):
    c=read_json(contract)
    require(contract_digest(c)==CONTRACT_SHA,'Frozen network content mismatch')
    require(c['input_sha256']['bim']==BIM_SHA and record(bim)['sha256']==BIM_SHA,'Frozen BIM byte hash mismatch')
    paths={name:Path(scenarios)/(name+'.json') for name in CASES}
    for name,p in paths.items():
        require(SimulationConfig.from_dict(read_json(p))==CONFIGS[name],f'{name}: frozen configuration mismatch')
    return paths


def synthetic_epw():
    # Dry-bulb parser fixture only; not a complete physical weather dataset.
    header=['LOCATION,Synthetic,Fixture,DEU,Synthetic constant 0 C,107270,49,8,1,100']+['X']*6
    header.append('DATA PERIODS,1,1,Data,Monday,1/1,12/31')
    rows=[','.join(map(str,[2001,t.month,t.day,t.hour+1,60,'?',0]+[0]*28)) for t in CALENDAR]
    return ('\n'.join(header+rows)+'\n').encode()


def gate_case(meta,name,mode):
    require(meta['interval_count']==8760 and len(meta['zone_ids'])==7,f'{name}: annual interval/zone count mismatch')
    require(meta['config']==asdict(CONFIGS[name]),f'{name}: output config mismatch')
    s=meta['summary']; errors={}
    require(s['periodic_converged'] is True,f'{name}: periodic initialization failed')
    for key,target in zip(METRICS,TARGETS[mode][CASES.index(name)]):
        value=float(s[key]); delta=abs(value-target)
        require(math.isfinite(value) and delta<=.001,f'{name}: {key} regression failed ({value}, expected {target})')
        errors[key]={'actual':value,'reference':target,'absolute_error':delta,'limit':.001}
    for key,limit in {'closure_K':1e-8,'max_step_residual_J':1e-4,'balance_residual_J':.1,
                      'storage_residual_J':.1,'max_endpoint_deficit_K':1e-7,'storage_change_kWh':1e-6}.items():
        value=float(s[key]); delta=abs(value)
        require(math.isfinite(value) and delta<=limit,f'{name}: {key} gate failed')
        errors[key]={'actual':value,'reference':0.,'absolute_error':delta,'limit':limit}
    return errors


def gate_evidence(a):
    require(a['audit_status']=='PASS' and a['external_hash_checked'] is True,'Evidence audit not pinned and passed')
    require((a['payload_count'],a['report_count'],a['scalar_checks_recomputed'])==(26,12,164),'Evidence counts mismatch')
    require(a['weather_epw_sha256']==EPW_SHA,'Evidence weather mismatch')
    require({k:v['status'] for k,v in a['reports'].items()}==HISTORICAL,'Historical qualification matrix mismatch')


def reproduce(*,contract,bim,scenarios,output,weather=None,evidence=None,synthetic=False):
    mode='synthetic' if synthetic else 'karlsruhe'
    require((synthetic and weather is None) or (not synthetic and weather is not None and evidence is not None),
            'Synthetic mode takes no weather; Karlsruhe mode requires weather and evidence')
    output=Path(output); output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'FAIL','mode':mode,'scope':'Software reproduction and archived report audit, not independent EnergyPlus rerun',
            'python':platform.python_version(),'runner_sha256':record(__file__)['sha256'],'gates':{},'inputs':{},'outputs':{}}
    try:
        configs=preflight(contract,bim,scenarios)
        report['inputs'].update(contract=record(contract),bim=record(bim),configs={k:record(v) for k,v in configs.items()},contract_content_sha256=CONTRACT_SHA)
        report['gates']['preflight']='PASS'
        if evidence is not None:
            audit=audit_archive(evidence,EVIDENCE_SHA); gate_evidence(audit)
            report['inputs']['ep06_evidence']=record(evidence)
            write_json(output/'ep06_verification.json',audit)
            report['gates']['archived_evidence']='PASS'; report['historical_qualification']=HISTORICAL
        else:
            report['gates']['archived_evidence']='NOT_RUN_SYNTHETIC'
        if synthetic:
            weather=output/'synthetic_fixture.epw'; weather.write_bytes(synthetic_epw())
        weather_sha=sha(synthetic_epw()) if synthetic else EPW_SHA
        report['inputs']['weather']=record(weather); report['inputs']['expected_epw_sha256']=weather_sha
        for name in CASES:
            p=output/(name+'.zip')
            results.main(['--contract',str(contract),'--bim',str(bim),'--weather',str(weather),
                          '--config',str(configs[name]),'--expected-station','107270',
                          '--expected-epw-sha256',weather_sha,'--output',str(p)])
            meta=results.verify_archive(p); prov=meta['provenance']
            require(prov['weather']['epw_sha256']==weather_sha and prov['weather']['archive_sha256']==report['inputs']['weather']['sha256'] and prov['contract_sha256']==report['inputs']['contract']['sha256'] and prov['bim_sha256']==BIM_SHA and prov['config_sha256']==report['inputs']['configs'][name]['sha256'],f'{name}: output provenance mismatch')
            report['gates'][name]=gate_case(meta,name,mode)
        comp=performance.export_comparison(output/(CASES[0]+'.zip'),output/(CASES[1]+'.zip'),output/'annual_comparison.zip',contract)
        require(set(comp['config_changes'])=={'night_C','gain_W_m2'} and comp['recovery']['hour_count']==365,'Comparison scope or recovery count mismatch')
        require(comp['input_archive_sha256']=={'baseline':record(output/(CASES[0]+'.zip'))['sha256'],'candidate':record(output/(CASES[1]+'.zip'))['sha256']},'Comparison input hash mismatch')
        report['gates']['semantic_comparison']='PASS'
        report['comparison']={k:comp[k] for k in ('heating_reduction_pct','config_changes','recovery')}
        report['status']='PASS_SYNTHETIC_ONLY' if synthetic else 'PASS'
    except (Exception,SystemExit) as exc:
        report['error']=f'{type(exc).__name__}: {exc}'
        raise
    finally:
        report['outputs']={p.name:record(p) for p in sorted(output.iterdir()) if p.is_file()}
        write_json(output/'reproduction_report.json',report)
    return report


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('contract','bim','scenarios','output'):
        p.add_argument('--'+name,required=True,type=Path)
    p.add_argument('--weather',type=Path); p.add_argument('--evidence',type=Path); p.add_argument('--synthetic',action='store_true')
    a=p.parse_args(argv)
    try:
        report=reproduce(**vars(a))
    except (Exception,SystemExit) as exc:
        print(f'Reproduction failed: {exc}',file=sys.stderr); return 1
    print('Reproduction:',report['status']); print('Report:',a.output/'reproduction_report.json'); return 0


if __name__=='__main__':
    raise SystemExit(main())
