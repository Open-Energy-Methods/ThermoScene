#!/usr/bin/env python3
"""Read-only EP07-E3C surface-resolution forensic audit; no integration or observations."""
import argparse, csv, json, math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay


def require(ok,msg):
    if not ok: raise ValueError(msg)


def classify(surfaces,elements,windows):
    out=[]; lookup={}
    for e in elements:
        for k,i in enumerate(e['surfaces']):
            require(i not in lookup,'Duplicate element surface');lookup[i]=(e,k)
    win={}
    for j,(room,fac,area,i,k,shut) in enumerate(windows,1):
        # Network constructs the glass pair followed by the frame pair.
        for sid,part in ((i,'window_glass_or_effective_blind'),(k,'window_glass_or_effective_blind'),(i+2,'window_frame'),(k+2,'window_frame')):
            require(sid in lookup and lookup[sid][0]['kind']=='effective_core' and lookup[sid][0]['room']==room and lookup[sid][0]['boundary']==fac,'Window identity')
            require(sid not in win,'Duplicate window surface');win[sid]=(j,part)
    for i,s in enumerate(surfaces):
        e,side=lookup.get(i,({},None));j,part=win.get(i,(None,None))
        if part is None: part=e.get('assembly','entrance_glazing' if e.get('kind')=='effective_core' else 'junction')
        where='interior' if s['room'] is not None else 'outdoor' if s['boundary'] in replay.DIR else 'attic_or_cellar'
        kind=e.get('kind','junction')
        out.append(dict(id=i,part=part,location=where,group=where+'_'+kind,window_id=j,room=s['room'] or e.get('room'),boundary=s['boundary'],element_boundary=e.get('boundary'),face=s['face'],area_m2=s['A']))
    return out


def matrix(rows,n): return np.array([[float(r[f'surface_{j:03d}_end_C']) for j in range(n)] for r in rows])


def analyze(b,n,meta):
    require(len(n)==6*len(b),'Native interval count')
    for i,r in enumerate(b):
        block=n[6*i:6*i+6]
        require(block[0]['interval_start']==r['interval_start'] and block[-1]['interval_end']==r['interval_end'] and all(z['phase']==r['phase'] and z['blind']==r['blind'] for z in block),'Phase, blind or endpoint mismatch')
    B=matrix(b,len(meta));N=matrix(n,len(meta));D=N[5::6]-B;A=abs(D)
    def event(i,j):
        return dict(**meta[j],interval_end=b[i]['interval_end'],phase=b[i]['phase'],blind=b[i]['blind'],hourly_C=float(B[i,j]),native_C=float(N[6*i+5,j]),delta_K=float(D[i,j]),abs_delta_K=float(A[i,j]),hour_index=i)
    def stats(x):
        return dict(max_abs_K=float(np.max(abs(x))),rms_K=float(np.sqrt(np.mean(x*x))),p95_abs_K=float(np.quantile(abs(x),.95)),p99_abs_K=float(np.quantile(abs(x),.99)),fraction_gt_1K=float(np.mean(abs(x)>1)),fraction_gt_5K=float(np.mean(abs(x)>5)),fraction_gt_10K=float(np.mean(abs(x)>10)))
    groups={};per=[]
    for j,m in enumerate(meta):
        i=int(np.argmax(A[:,j]));per.append(dict(**m,**stats(D[:,j]),worst=event(i,j)))
    for group in sorted({m['group'] for m in meta}):
        js=[j for j,m in enumerate(meta) if m['group']==group];i,k=np.unravel_index(np.argmax(A[:,js]),(len(b),len(js)));groups[group]=dict(surfaces=len(js),**stats(D[:,js]),worst=event(int(i),js[k]))
    phases={}
    for phase in dict.fromkeys(r['phase'] for r in b):
        ii=[i for i,r in enumerate(b) if r['phase']==phase];k,j=np.unravel_index(np.argmax(A[ii]),(len(ii),len(meta)));phases[phase]=event(ii[k],int(j))
    top=[event(*map(int,np.unravel_index(k,A.shape))) for k in np.argsort(A.ravel(),kind='stable')[-20:][::-1]]
    return dict(all=stats(D),groups=groups,phases=phases,per_surface=per,top_events=top)


def forcing_context(event,base,native,models):
    i=event['hour_index'];j=event['id'];shut=event['blind']=='down';m=models[shut]
    def row(data):
        r,b,w=data;f=m.measured_forcing(b,w);s=m.s[j];boundary=s['boundary'];A=s['A']
        result=dict(interval_end=r['interval_end'],ambient_C=b['outside']-273.15,cellar_C=b['cellar']-273.15,attic_C=b['attic']-273.15,supply_raw_C=b['raw']-273.15,incident_facade_SW_W_m2=b['sun'].get(boundary),incident_facade_LW_W_m2=b['lw_face'].get(boundary),direct_surface_absorbed_SW_W_m2=float(f[2][j]/A),zone_transmitted_SW_W=float(f[3][replay.IDX[s['room']]]) if s['room'] else None)
        if event['window_id'] is not None:
            v=w[event['window_id']-1];result['window_optical_W']={k:float(v[k]) for k in ('incident_W','outer_absorbed_W','inner_absorbed_W','blind_absorbed_W','transmitted_W')}
        return result
    return dict(hourly=row(base[i]),native_six_intervals=[row(z) for z in native[6*i:6*i+6]])


def self_test():
    meta=[dict(id=0,group='outdoor_effective_core'),dict(id=1,group='interior_solid')];b=[];n=[]
    for i in range(6):
        n.append(dict(interval_start=str(i),interval_end=str(i+1),phase='test',blind='up',surface_000_end_C=20.+i,surface_001_end_C=20.))
    b=[dict(interval_start='0',interval_end='6',phase='test',blind='up',surface_000_end_C=20.,surface_001_end_C=20.)]
    d=analyze(b,n,meta);require(d['all']['max_abs_K']==5 and d['top_events'][0]['id']==0 and d['groups']['interior_solid']['max_abs_K']==0,'Known delta fixture')
    n[-1]['interval_end']='7'
    try:analyze(b,n,meta)
    except ValueError:pass
    else:raise ValueError('Misalignment accepted')
    print('PASS_surface_resolution_self_tests')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    require(a.root is not None,'--root required');r=a.root;old=r/'replay_full';new=r/'replay_resolution_v2';summary=legacy.read(new/'summary_resolution.json');mesh=legacy.read(old/'summary_mesh.json')
    require(summary['status']=='PASS_corrected_native_replay_execution_only_not_qualified' and mesh['status']=='PASS_hourly_numerical_screen_not_empirical_validation','Upstream status')
    args=SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')},houses=['N2','O5'],kp=1000.,cap=2000.,duct='physical')
    ident=legacy.identities(args);require(ident==summary['legacy_identity']==mesh['identity'],'Legacy identity mismatch');native_ident={**ident,'scripts':{**ident['scripts'],'qualify_ep07e3c_resolution_fix.py':legacy.sha(Path(__file__).with_name('qualify_ep07e3c_resolution_fix.py'))},'integration':'interval_local_ledger_retry_v1'};require(native_ident==summary['native_identity'],'Native identity mismatch')
    args.minutes=60;g,c,l,bd=replay.load_inputs(args);args.minutes=10;_,_,_,nd=replay.load_inputs(args)
    models={v:replay.Replay(g,c,l,1,v) for v in (False,True)};m=models[False];meta=classify(m.s,m.records,m.window_records);require(len(meta)==123,'Surface count')
    expected=[dict(id=i,**v) for i,v in enumerate(m.s)];reports={}
    for house in args.houses:
        bm,b=legacy.read_case(old/'hourly_n16'/house,ident,legacy.CASES['hourly_n16'],house,888);nm,n=legacy.read_case(new/'native10_n16_local'/house,native_ident,legacy.CASES['native10_n16'],house,888)
        require(bm['surface_mapping']==nm['surface_mapping']==expected,'Surface mapping mismatch')
        for label,man in [('hourly_n16',bm),('native10_n16_local',nm)]: require(man['report']==summary['reports'][house][label],'Summary report mismatch')
        d=analyze(b,n,meta);require(abs(d['all']['max_abs_K']-summary['comparisons'][house]['all']['surface_endpoint_max_K'])<1e-9,'Summary maximum mismatch')
        for event in [*d['top_events'][:5],*[v['worst'] for v in d['groups'].values()],*d['phases'].values()]:event['forcing_context']=forcing_context(event,bd[house],nd[house],models)
        reports[house]=d
        print(house,'max',d['all']['max_abs_K'],'K',flush=True)
        for group,v in d['groups'].items():
            e=v['worst'];print(f"  {group}: max {v['max_abs_K']:.4f} K, RMS {v['rms_K']:.4f} K, P95 {v['p95_abs_K']:.4f} K; surface {e['id']} {e['part']} {e['room']} {e['interval_end']}",flush=True)
        e=d['top_events'][0];print('  Worst event:',json.dumps(e),flush=True)
    out=r/'audit/Annex58_EP07E3C_surface_resolution_audit.json';legacy.write(out,dict(status='PASS_surface_resolution_diagnostic_not_empirical_validation',source_summary_sha256=legacy.sha(new/'summary_resolution.json'),source_mesh_sha256=legacy.sha(old/'summary_mesh.json'),script_sha256=legacy.sha(Path(__file__)),reports=reports,notes=['Endpoint comparisons: last ten-minute boundary versus original hourly boundary; no observed surface temperatures consumed.','Effective glazing/blind nodes are not resolved individual physical surface temperatures.','Boundary contrasts provide diagnostic context, not causal decomposition; stored fabric states unavailable.']));print('PASS_surface_resolution_diagnostic_not_empirical_validation');print('Saved:',out)
if __name__=='__main__':main()
