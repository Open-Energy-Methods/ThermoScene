#!/usr/bin/env python3
"""EP07-G4: audited model comparison and restartable same-input numerical qualification."""
import argparse, csv, gzip, hashlib, json, math, os, sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay
import assess_ep07f_empirical as f1
import assess_ep07f2b_coupled_wall as f2b
import assess_ep07g3b_coupled_windows as g3b
import assess_ep07g1_bridges as g1
import assess_ep07g2a_leakage as g2a
import assess_ep07g2b_convection as g2b
from assess_ep07g3b_coupled_windows import Transient, steady_window_check, SIGMA
check=legacy.check
HOUSES=f1.HOUSES
HOURS=888
# These are numerical screening criteria, not measurement accuracy requirements.
LIMITS={'mesh':dict(air_mean_max_K=.05,air_end_max_K=.05,surface_end_max_K=.1,window_state_max_K=.1,wall_mean_max_K=.05,wall_flux_mean_max_W_m2=.25,heating_relative=.005),
        'tight':dict(air_mean_max_K=.002,air_end_max_K=.002,surface_end_max_K=.005,window_state_max_K=.005,wall_mean_max_K=.002,wall_flux_mean_max_W_m2=.02,heating_relative=.0005)}
WINDOW_KEYS=[f'window_{i}_{k}_{v}_end_C' for i in range(1,8) for k in ('glass','frame') for v in ('outer','inner','blind')]
EXPOSED_KEYS=[f'window_{i}_{k}_exposed_end_C' for i in range(1,8) for k in ('glass','frame')]
MODEL_ATTRS=('max_surface','max_instant','max_rad','max_window_residual')
PRESSURE_ATTRS=('max_balance','max_pressure_residual')


def inputs(r):
    return SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')},frame_cap=15000.,blind_cap=2700.)


def verified_summary(path,ident,status):
    d=legacy.read(path);check(d['status']==status and d['hours']==HOURS,'Incomplete report '+str(path));i=d['identity']
    check(all(i[k]==ident[k] for k in ('inputs','consumed_tables','environment')),'Input/environment mismatch '+str(path))
    check(all(i['scripts'].get(k)==v for k,v in ident['scripts'].items()),'Core script mismatch')
    check(all(legacy.sha(Path(__file__).with_name(k))==v for k,v in i['scripts'].items()),'Script provenance mismatch '+str(path))
    return d


def load_g3(r,ident):
    out={m:verified_summary(r/'audit'/f'Annex58_EP07G3B_{m}min.json',ident,g3b.STATUS) for m in (60,10)}
    check(out[60]['identity']==out[10]['identity'] and all(out[m]['minutes']==m for m in out),'G3B resolution lineage mismatch')
    i=out[60]['identity'];check(i['integration']=='G3B_dynamic_surface_states_v1' and i['frame_capacity_J_m2K']==15000. and i['blind_capacity_J_m2K']==2700. and i['blind_gap_W_m2K']==5.,'Unexpected G3B model')
    check(legacy.sha(r/'audit/Annex58_EP07G3A_transient_windows.json')==i['G3A_manifest_sha256'],'G3A manifest mismatch')
    return out


def case(r,folder,summary,h,m,report_key=None):
    cm,rows=legacy.read_case(r/folder/h,summary['identity'],legacy.settings(16,m),h,HOURS)
    expected=summary['reports'][h] if report_key is None else summary['reports'][h][report_key]
    check(cm['report']==expected,'Case report mismatch '+str(folder));return cm,rows


def g3check(cm,rows):
    rep=cm['report'];check(rep['window_state_count']==42 and rep['max_wall_residual_J_m2']<.02 and rep['max_window_instant_energy_residual_W']<1e-7 and rep['max_mass_residual_m3_h']<1e-6 and rep['max_group_residual_m3_h']<1e-6,'G3B numerical integrity')
    g3b.verify_window_outputs(rows,rep)


def same_input_compare(base,other,minutes):
    """No hourly aggregation: preserve every native interval and peak."""
    check(len(base)==len(other)>0,'Same-input grid count')
    for x,y in zip(base,other):
        check(all(x[k]==y[k] for k in ('house','interval_start','interval_end','phase','blind','heating_mode','outage_review')) and int(x['dt_s'])==int(y['dt_s'])==60*minutes,'Same-input grid mismatch')
    groups={'air_mean':[q+'_mean_C' for q in legacy.ROOMS],'air_end':[q+'_end_C' for q in legacy.ROOMS],'surface_end':[f'surface_{i:03d}_end_C' for i in range(123)],'window_state':WINDOW_KEYS,'wall_mean':list(f2b.KEYS[:3]),'wall_flux_mean':list(f2b.KEYS[3:])}
    result={}
    for phase in ['all',*dict.fromkeys(r['phase'] for r in base)]:
        pairs=[(x,y) for x,y in zip(base,other) if phase=='all' or x['phase']==phase];p={ 'intervals':len(pairs),'hours':len(pairs)*minutes/60}
        for group,keys in groups.items():
            v=np.array([[float(y[k])-float(x[k]) for k in keys] for x,y in pairs]);check(np.isfinite(v).all(),'Nonfinite difference')
            unit='W_m2' if group=='wall_flux_mean' else 'K';ii,jj=np.unravel_index(np.argmax(abs(v)),v.shape)
            p[f'{group}_max_{unit}']=float(abs(v).max());p[f'{group}_rms_{unit}']=float(np.sqrt(np.mean(v*v)));p[group+'_worst']=dict(column=keys[jj],interval_end=pairs[ii][0]['interval_end'],signed_delta=float(v[ii,jj]))
        e0=math.fsum(float(x['heater_kWh']) for x,y in pairs);e1=math.fsum(float(y['heater_kWh']) for x,y in pairs)
        p.update(base_heating_kWh=e0,refined_heating_kWh=e1,heating_delta_kWh=e1-e0,heating_relative=abs(e1-e0)/max(abs(e1),1.));result[phase]=p
    return result


def gates(result,kind):
    return {ph:{k:v[k]<=lim for k,lim in LIMITS[kind].items()} for ph,v in result.items()}


def passed(g):return all(all(v.values()) for v in g.values())


def window_resolution(hourly,native):
    end=native[5::6];check(len(hourly)==len(end),'Hourly window alignment')
    check(all(x['interval_end']==y['interval_end'] and x['blind']==y['blind'] and x['phase']==y['phase'] for x,y in zip(hourly,end)),'Window time or blind mismatch')
    out={}
    for k in EXPOSED_KEYS:
        d=np.array([float(y[k])-float(x[k]) for x,y in zip(hourly,end)]);i=int(np.argmax(abs(d)))
        out[k]=dict(max_K=float(abs(d).max()),RMS_K=float(np.sqrt(np.mean(d*d))),p95_abs_K=float(np.quantile(abs(d),.95)),worst_interval_end=hourly[i]['interval_end'],hourly_C=float(hourly[i][k]),native_C=float(end[i][k]),signed_delta_K=float(d[i]),blind=hourly[i]['blind'],phase=hourly[i]['phase'])
    return out


def consolidation(r,o,ident,g3):
    audit=r/'audit';mesh=verified_summary(r/'replay_full/summary_mesh.json',ident,'PASS_hourly_numerical_screen_not_empirical_validation');check(all(mesh['gates'][h]=={'mesh':True,'tight':True} for h in HOUSES),'Frozen baseline qualification')
    specs=[('baseline','replay_full/hourly_n16',mesh,'hourly_n16',60),('G1','bridges_g1/hourly_n16_mapped',verified_summary(audit/'Annex58_EP07G1_mapped.json',ident,'PASS_G1_bridge_sensitivity_scoring_accuracy_not_qualified'),None,60),('G2A','leakage_g2a/hourly_n16_wind_stack',verified_summary(audit/'Annex58_EP07G2A_wind_stack.json',ident,g2a.STATUS),None,60),('G2B','convection_g2b/hourly_n16_emmel_natural3',verified_summary(audit/'Annex58_EP07G2B_emmel_natural3.json',ident,g2b.STATUS),None,60),('G3B_hourly','windows_g3b/hourly_n16_transient',g3[60],None,60),('G3B_native','windows_g3b/native10_n16_transient',g3[10],None,10)]
    wall=verified_summary(audit/'Annex58_EP07F2B_coupled_wall_assessment.json',ident,f2b.STATUS);man=legacy.read(o.prepared/'manifest.json');obs={};obsh={};all_scores={};paired={};hashes={};pred_final={};report_final={}
    for m in (60,10):
        obs[m]={}
        for h in HOUSES:obs[m][h],obsh[f'{h}_{m}min']=f1.read_observations(o.prepared,man,h,m)
    for name,folder,s,repkey,m in specs:
        preds={};all_scores[name]={};hashes[name]={}
        for h in HOUSES:
            cm,rows=case(r,folder,s,h,m,repkey);hashes[name][h]=cm['report']['sha256'];preds[h]=rows
            if name.startswith('G3B'):g3check(cm,rows)
            if name=='baseline':
                wm,wr=case(r,'wall_coupled/hourly_n16_probe',wall,h,60);check(wall['baseline_sha256'][h]==hashes[name][h] and wall['observation_sha256'][h]==obsh[f'{h}_60min'],'F2B baseline/observation mismatch');check(legacy.gate(legacy.compare(rows,wr,60,60),'tight'),'F2B trajectory mismatch');wallrows=wr
            else:wallrows=rows;check(s['observation_sha256'][h]==obsh[f'{h}_{m}min'],'Observation lineage')
            sc=f1.score(rows,obs[m][h],m,h);ws=f2b.score(wallrows,obs[m][h],h,m);all_scores[name][h]=dict(air_energy=sc,wall=ws,report=cm['report']);
            print(f"{name} {h}: heat error {sc['constant_30']['heating']['relative_error_pct']:+.3f}%; ROLBS {sc['ROLBS']['temperature_K_equal_room_weight']['RMSE']:.4f} K; free float {sc['free_float_to_logged_end']['temperature_K_equal_room_weight']['RMSE']:.4f} K",flush=True)
        paired[name]=f1.paired(preds,obs[m],m)
        if name.startswith('G3B'):pred_final[m]=preds;report_final[m]=s
    for h in HOUSES:
        check(specs[1][2]['baseline_sha256'][h]==hashes['baseline'][h] and specs[2][2]['G1_sha256'][h]==hashes['G1'][h] and specs[3][2]['G2A_sha256'][h]==hashes['G2A'][h] and all(g3[m]['G2B_sha256'][h]==hashes['G2B'][h] for m in (10,60)),'Physical candidate lineage mismatch')
    common={h:f1.common_hourly_temperature(pred_final[60][h],pred_final[10][h],obs[60][h],h) for h in HOUSES};resolution={h:legacy.compare(pred_final[60][h],pred_final[10][h],60,10) for h in HOUSES};windows={h:window_resolution(pred_final[60][h],pred_final[10][h]) for h in HOUSES}
    for h in HOUSES:
        check(common[h]==g3[10]['common_hourly_temperature'][h],'Stored common-hourly scores mismatch')
        for k,v in windows[h].items():
            old=g3[10]['G3B_resolution'][h]['exposed_window_endpoint_diagnostics'][k];check(abs(v['max_K']-old['max_K'])<1e-10 and abs(v['RMS_K']-old['RMS_K'])<1e-10,'Stored window metric mismatch')
        k=max(windows[h],key=lambda k:windows[h][k]['max_K']);v=windows[h][k];print(f"{h} common-hourly ROLBS RMSE {common[h]['ROLBS']['hourly']['RMSE']:.4f} -> {common[h]['ROLBS']['native_aggregated']['RMSE']:.4f} K; worst exposed window {k}: {v['max_K']:.4f} K at {v['worst_interval_end']}",flush=True)
    result=dict(status='PASS_G4A_consolidation_accuracy_not_qualified',hours=HOURS,identity=g3[60]['identity'],scoring_script_sha256=legacy.sha(Path(__file__)),prediction_sha256=hashes,observation_sha256=obsh,scores=all_scores,paired=paired,common_hourly_temperature=common,resolution=resolution,exposed_windows=windows,notes=['Original hourly baseline numerically screened; corrected candidates require fresh numerical checks.','Both houses inspected during development, not blind validation. No parameter fitting or empirical acceptance threshold.','Constant-30 heating demand and ROLBS/free-floating room temperatures are primary targets. Measured heater powers in dynamic phases are prescribed.','Surface heat flux targets provisional; no independent glazing/frame/blind temperature measurements. Window output is a lumped thermal proxy, not spectral LWIR radiance.','Thermal bridge path allocation, infiltration distribution and wind pressure, convection, glazing effective resistance, frame/blind masses remain uncertain.','Hourly/native comparisons differ in boundary input averaging; not pure time discretization error.'])
    path=audit/'Annex58_EP07G4A_consolidated.json';legacy.write(path,result);print(result['status']);print('Saved:',path)
    return result


def checkpoint_save(path,identity,payload):
    raw=json.dumps(dict(identity=identity,payload=payload),allow_nan=False,separators=(',',':')).encode('utf-8');envelope=hashlib.sha256(raw).hexdigest().encode('ascii')+b'\n'+raw
    path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as f:
        with gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as z:z.write(envelope)
        f.flush();os.fsync(f.fileno())
    os.replace(tmp,path)


def checkpoint_load(path,identity):
    with gzip.open(path,'rb') as f:digest,raw=f.read().split(b'\n',1)
    check(hashlib.sha256(raw).hexdigest().encode('ascii')==digest,'Checkpoint integrity mismatch');d=json.loads(raw);check(d['identity']==identity,'Checkpoint identity/settings mismatch');return d['payload']


def snapshot(models,y,energy,rows,phases,t,last,switch,retry,maxerr,maxwall,maxheat):
    return dict(y=y.tolist(),energy=energy.tolist(),rows=rows,phases=phases,t=t,last=last,switch=switch,retry=retry,maxerr=maxerr,maxwall=maxwall,maxheat=maxheat,diagnostics={str(shut):{**{k:float(getattr(m,k)) for k in MODEL_ATTRS},**{k:float(getattr(m.pressure,k)) for k in PRESSURE_ATTRS}} for shut,m in models.items()})


def restore(payload,models,N,data,a,house):
    p=payload;rows=p['rows'];n=len(rows);check(0<n<=a.hours*60//a.minutes and p['t']==n*a.minutes*60,'Checkpoint interval/time mismatch')
    legacy.expected_grid(rows,n*a.minutes/60,a.minutes,house)
    check(all(x['interval_end']==d[0]['interval_end'] and x['phase']==d[0]['phase'] and x['blind']==d[0]['south_blind'] for x,d in zip(rows,data)),'Checkpoint input prefix mismatch')
    y=np.asarray(p['y']);e=np.asarray(p['energy']);check(y.shape==(N+25,) and e.shape==(5,) and np.isfinite(y).all() and np.isfinite(e).all() and min(y[:N])>200 and max(y[:N])<400,'Invalid checkpoint state')
    check(all(abs(y[i]-273.15-float(rows[-1][q+'_end_C']))<1e-10 for i,q in enumerate(legacy.ROOMS)),'Checkpoint air endpoint mismatch')
    m=models[p['last']];check(p['last']==(rows[-1]['blind']=='down'),'Checkpoint blind mismatch')
    for w in m.components:
        prefix=f"window_{w['window_id']}_{w['kind']}";check(all(abs(y[w[k]]-273.15-float(rows[-1][prefix+'_'+v+'_end_C']))<1e-10 for k,v in [('pane_outer_state','outer'),('pane_inner_state','inner'),('blind_state','blind')]),'Checkpoint window state mismatch')
    keys=('heater_kWh','airflow_and_cellar_duct_kWh','boundary_convection_kWh','exterior_longwave_kWh','absorbed_and_transmitted_solar_kWh');check(max(abs(e-np.array([math.fsum(float(r[k]) for r in rows) for k in keys])))<1e-8,'Checkpoint energy ledger mismatch')
    check(set(p['phases'])=={r['phase'] for r in rows} and all(abs(v-math.fsum(float(r['heater_kWh']) for r in rows if r['phase']==k))<1e-8 for k,v in p['phases'].items()),'Checkpoint phase ledger mismatch')
    check(all(math.isfinite(p[k]) and p[k]>=0 for k in ('maxerr','maxwall','maxheat')) and isinstance(p['retry'],int) and p['retry']>=0,'Checkpoint conservation diagnostics')
    residual=float(m.C@(y[:N]-(a.initial_C+273.15))-3.6e6*e.sum());check(abs(residual-float(rows[-1]['energy_residual_J']))<.01 and abs(residual)<.2,'Checkpoint thermal storage ledger mismatch')
    check(p['switch']==sum(x['blind']!=z['blind'] for x,z in zip(rows,rows[1:])),'Checkpoint blind switch count')
    for shut,m in models.items():
        d=p['diagnostics'][str(shut)]
        for obj,attrs in ((m,MODEL_ATTRS),(m.pressure,PRESSURE_ATTRS)):
            for k in attrs:check(math.isfinite(d[k]) and d[k]>=0,'Invalid checkpoint diagnostic');setattr(obj,k,max(getattr(obj,k),d[k]))
    print(f'RESUME {house} from {n} intervals ({p["t"]/3600:g} simulated hours)',flush=True)
    return y,e,rows,p['phases'],p['t'],p['last'],p['switch'],p['retry'],p['maxerr'],p['maxwall'],p['maxheat']


def simulate_checkpointed(g,c,l,data,a,house):
    g2a.add_weather(data,g2a.weather_data(a,a.minutes));Transient.config=g2a.register(g,house,'wind_stack');Transient.instances=[];Transient.frame_cap=a.frame_cap;Transient.blind_cap=a.blind_cap
    models={v:Transient(g,c,l,a.cells,v) for v in (False,True)};m=models[True];N=len(m.C);check(np.array_equal(m.C,models[False].C) and m.mapping==models[False].mapping,'Switch state topology')
    check(all({k:v for k,v in x.items() if k!='closed'}=={k:v for k,v in z.items() if k!='closed'} for x,z in zip(m.components,models[False].components)),'Switch component mapping')
    steady=max(v.verify_steady_probe(c['assemblies']['extwall_Ws']['layers']) for v in models.values());y=np.r_[np.full(N,a.initial_C+273.15),np.zeros(25)];T0=y[:N].copy();energy=np.zeros(5);rows=[];phases={};t=0.;last=None;switch=retry=0;maxerr=maxwall=maxheat=jacerr=0.
    # Check Jacobian on the actual first boundary with a nonsaturated controller and nonuniform window states.
    r,b,w=data[0];bb=dict(b,setpoint=303.15);m=models[r['south_blind']=='down'];ff=m.measured_forcing(bb,w);z=y.copy();z[:7]=303.15-np.linspace(.25,.55,7)*a.cap/a.kp;z[m.oldN:N]=np.linspace(290.,302.,N-m.oldN);v=np.zeros_like(z);v[:7]=np.linspace(-.8,.8,7);v[m.wallcells]=np.linspace(-.3,.3,m.wallcells.stop-m.wallcells.start);v[m.oldN:N]=np.linspace(-.9,.8,N-m.oldN);eps=1e-4;jacerr=float(max(abs(m.jac_probe(0,z,bb,ff)@v-(m.rhs_probe(0,z+eps*v,bb,ff)-m.rhs_probe(0,z-eps*v,bb,ff))/(2*eps))));check(jacerr<1e-5,'G3B Jacobian')
    equilibrium={};steady_reduction={}
    for shut,model in models.items():
        match=next((x for x in data if (x[0]['south_blind']=='down')==shut),None)
        if match is None:continue
        rr,bb,ww=match;bb=dict(bb,outside=293.15,cellar=293.15,attic=293.15,raw=293.15,supply=120.,exhaust=120.,wind_m_s=0.,wind_direction_deg=0.,setpoint=None,power=np.zeros(7),sun=dict.fromkeys(replay.DIR,0.),lw_face=dict.fromkeys(replay.DIR,SIGMA*293.15**4));ww=[{k:('0' if k.endswith('_W') else v) for k,v in x.items()} for x in ww];ff=model.measured_forcing(bb,ww);eq=float(max(abs(model.rhs_probe(0,np.r_[np.full(N,293.15),np.zeros(25)],bb,ff)[:N])));check(eq<1e-8,'Isothermal equilibrium');equilibrium[str(shut)]=eq
        g2b.Convection.config=Transient.config;g2b.Convection.convection_variant='emmel_natural3';base=g2b.Convection(g,c,l,a.cells,shut);steady_reduction[str(shut)]=steady_window_check(model,base,match[1],match[2])
    if a.checkpoint_path.exists():
        y,energy,rows,phases,t,last,switch,retry,maxerr,maxwall,maxheat=restore(checkpoint_load(a.checkpoint_path,a.checkpoint_identity),models,N,data,a,house)
    for r,b,w in data[len(rows):a.hours*60//a.minutes]:
        shut=r['south_blind']=='down';check(r['south_blind'] in ('up','down'),'Blind schedule');switch+=int(last is not None and last!=shut);last=shut;m=models[shut];f=m.measured_forcing(b,w);step=int(r['dt_s']);old=y.copy();sol,heat,nretry,ledger=f2b.advance(m,y,b,f,t,step,a.rtol,house+' '+r['interval_end']);y=sol.y[:,-1].copy();d=y[N:];avg=d[19:25]*3600/step;s=m.surf(y[:N],m.with_heat(y,b,f)[0]);err=m.C@(sol.y[:N]-T0[:,None])-3.6e6*(sol.y[N:N+5]+energy[:,None]).sum(axis=0);energy+=d[:5];maxerr=max(maxerr,float(max(abs(err))));retry+=nretry;maxheat=max(maxheat,ledger)
        wallstore=float(m.C[m.wallcells]@(y[m.wallcells]-old[m.wallcells])/m.wallarea);wallerr=wallstore-step*(avg[5]-avg[3]);maxwall=max(maxwall,abs(wallerr));check(abs(wallerr)<.02 and min(y[:N])>200 and max(y[:N])<400,'Wall or temperature gate')
        row={k:r[k] for k in replay.META};row.update(house=house,blind=r['south_blind'],heating_mode=r['heating_mode'],outage_review=r['outage_review'],**{rr+'_mean_C':float(d[5+i]*3600/step) for i,rr in enumerate(replay.ROOMS)},**{rr+'_end_C':float(y[i]-273.15) for i,rr in enumerate(replay.ROOMS)},**{rr+'_heater_mean_W':float(heat[i]) for i,rr in enumerate(replay.ROOMS)},**{f'surface_{i:03d}_end_C':float(x-273.15) for i,x in enumerate(s)},heater_kWh=float(d[0]),storage_change_kWh=float(m.C@(y[:N]-old[:N])/3.6e6),energy_residual_J=float(err[-1]),**{k+'_kWh':float(x) for k,x in zip(('airflow_and_cellar_duct','boundary_convection','exterior_longwave','absorbed_and_transmitted_solar'),d[1:5])},**dict(zip(f2b.KEYS,map(float,avg))),wall_storage_change_J_m2=wallstore,wall_energy_residual_J_m2=wallerr,window_storage_change_kWh=float(m.C[m.oldN:]@(y[m.oldN:N]-old[m.oldN:N])/3.6e6))
        for p in m.components:
            prefix=f"window_{p['window_id']}_{p['kind']}";row.update({prefix+'_'+k+'_end_C':float(y[p[key]]-273.15) for k,key in [('outer','pane_outer_state'),('inner','pane_inner_state'),('blind','blind_state')]});row[prefix+'_exposed_end_C']=float(s[p['outer_surface']]-273.15)
            if not p['closed']:check(abs(y[p['blind_state']]-old[p['blind_state']])<1e-9,'Stowed blind state changed')
        bridge=float(g1.flow(m.bridge_H,np.array([row[k+'_mean_C']+273.15 for k in replay.ROOMS]),b).sum()*step/3.6e6);row['bridge_signed_kWh']=bridge;row['ordinary_boundary_convection_kWh']=float(d[2])-bridge
        rows.append(row);phases[r['phase']]=phases.get(r['phase'],0.)+float(d[0]);t+=step
        if len(rows)%24==0:print(f'{house}: {len(rows)} intervals; living {y[2]-273.15:.3f} C; heater {energy[0]:.3f} kWh',flush=True)
        if len(rows)%a.checkpoint_every==0 or len(rows)==a.hours*60//a.minutes:
            checkpoint_save(a.checkpoint_path,a.checkpoint_identity,snapshot(models,y,energy,rows,phases,t,last,switch,retry,maxerr,maxwall,maxheat))
            print(f'CHECKPOINT {house}: {len(rows)} intervals',flush=True)
        if getattr(a,'stop_after',None)==len(rows):raise KeyboardInterrupt('Test interruption after checkpoint')
    maxsurf=max(v.max_surface for v in models.values());maxinstant=max(v.max_instant for v in models.values());maxwindow=max(v.max_window_residual for v in models.values());mass=max(v.pressure.max_balance for v in models.values());groupmass=max(v.pressure.max_pressure_residual for v in models.values());check(maxerr<.2 and maxsurf<1e-6 and maxinstant<1e-5 and maxheat<1e-5 and maxwindow<1e-7 and mass<1e-6 and groupmass<1e-6,'G3B conservation gate')
    p=a.output_dir/f'{house}_replay_{a.minutes}min.csv'
    with p.open('w',newline='',encoding='utf-8') as fp:wr=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    return dict(intervals=len(rows),blind_switches=switch,heater_kWh=float(energy[0]),phase_heater_kWh=phases,final_air_C=(y[:7]-273.15).tolist(),max_integrated_energy_J=maxerr,max_surface_W=maxsurf,max_instant_energy_W=maxinstant,max_heater_ledger_W=maxheat,max_wall_residual_J_m2=maxwall,probe_jacobian_max_abs_delta=jacerr,steady_probe_max_abs_delta=steady,retries=retry,wall_mapping=m.mapping,window_mapping_open=models[False].components,window_mapping_closed=models[True].components,window_state_count=N-m.oldN,isothermal_max_derivative_K_s=equilibrium,dark_steady_reduction_max_K=steady_reduction,max_window_instant_energy_residual_W=maxwindow,max_mass_residual_m3_h=mass,max_group_residual_m3_h=groupmass,file=p.name,sha256=legacy.sha(p))


def run_refinement(r,o,source_identity,minutes,kind,house,checkpoint_hours):
    cfg=legacy.settings(32 if kind=='mesh' else 16,minutes,rtol=2e-8 if kind=='tight' else 2e-7)
    name=f'{minutes}min_{kind}';dest=r/'qualification_g4';dest.mkdir(exist_ok=True)
    identity={**source_identity,'scripts':{**source_identity['scripts'],Path(__file__).name:legacy.sha(Path(__file__))},'integration':'G4_G3B_interval_checkpoint_v1','parent_integration':source_identity['integration']}
    q=SimpleNamespace(**vars(o));q.output_dir=dest;q.checkpoint_path=dest/'checkpoints'/name/(house+'.json.gz');q.checkpoint_identity=dict(identity=identity,settings=cfg,house=house,hours=HOURS);q.checkpoint_every=checkpoint_hours*60//minutes
    orig=replay.simulate;replay.simulate=simulate_checkpointed
    try:cm,rows=legacy.run_case(q,identity,name,cfg,house,HOURS)
    finally:replay.simulate=orig
    g3check(cm,rows)
    if q.checkpoint_path.exists():q.checkpoint_path.unlink()
    return cm,rows


def numerical(r,o,g3,minutes,selected_houses,selected_kinds,checkpoint_hours):
    src=g3[minutes];name=('hourly' if minutes==60 else 'native10')+'_n16_transient';reports={};comparisons={};allgates={};predhash={};man=legacy.read(o.prepared/'manifest.json');scores={};obs={}
    dest=r/'qualification_g4'
    for h in HOUSES:
        bm,br=case(r,'windows_g3b/'+name,src,h,minutes);g3check(bm,br);reports[h]={'reference':bm['report']};comparisons[h]={};allgates[h]={};predhash[h]={'reference':bm['report']['sha256']};scores[h]={};obs[h],oh=f1.read_observations(o.prepared,man,h,minutes);check(oh==src['observation_sha256'][h],'G3B observation lineage')
        for kind in ('mesh','tight'):
            if not (h in selected_houses and kind in selected_kinds) and not (dest/f'{minutes}min_{kind}'/h).exists():continue
            cm,rows=run_refinement(r,o,src['identity'],minutes,kind,h,checkpoint_hours);reports[h][kind]=cm['report'];predhash[h][kind]=cm['report']['sha256'];v=same_input_compare(br,rows,minutes);gg=gates(v,kind);comparisons[h][kind]=v;allgates[h][kind]=gg;scores[h][kind]=dict(air_energy=f1.score(rows,obs[h],minutes,h),wall=f2b.score(rows,obs[h],h,minutes));print(f'{h} {minutes}min {kind}: {"PASS" if passed(gg) else "FAIL"}');print(json.dumps({k:v['all'][k] for k in LIMITS[kind]},indent=2),flush=True)
            if not passed(gg):print('Failed phase metrics:',{ph:[k for k,ok in g.items() if not ok] for ph,g in gg.items() if not all(g.values())},flush=True)
    complete=all(set(allgates[h])=={'mesh','tight'} for h in HOUSES);ok=complete and all(passed(gg) for h in HOUSES for gg in allgates[h].values());status='PASS_G4_same_input_numerical_screen_accuracy_not_qualified' if ok else 'FAIL_G4_same_input_numerical_screen' if complete else 'PARTIAL_G4_numerical_screen'
    result=dict(status=status,hours=HOURS,minutes=minutes,reference_identity=src['identity'],qualification_script_sha256=legacy.sha(Path(__file__)),limits=LIMITS,reports=reports,comparisons=comparisons,gates=allgates,prediction_sha256=predhash,refinement_scores=scores,notes=['Same forcing at same resolution; all intervals retained, including ten-minute peaks.','Compare 16 vs 32 cells per material layer and 2e-7 vs 2e-8 relative integration tolerance independently. Wall flux means and all window states included.','Numerical gates are analyst-selected engineering screens, not empirical accuracy acceptance. No continuum extrapolation.','Checkpoint contains entire thermal state, integrated ledger, output prefix, and diagnostic maxima; interval-local integration restarts at exactly the same timestamp.'])
    path=r/'audit'/f'Annex58_EP07G4_{minutes}min_numerical.json';legacy.write(path,result);print(status);print('Saved:',path)
    return 2 if complete and not ok else 0


def self_test():
    import tempfile
    legacy.self_test();f1.self_test()
    # Native differences must not vanish by aggregation. Include internal (stowed) window states.
    def make():
        rows=[]
        for i in range(6):
            import datetime as dt
            start=legacy.START+dt.timedelta(minutes=10*i);r=dict(house='N2',interval_start=start.isoformat(),interval_end=(start+dt.timedelta(minutes=10)).isoformat(),phase='initialization',blind='down',heating_mode='heating_only_setpoint',outage_review='0',dt_s='600',heater_kWh=.1)
            r.update({k:20. for k in [*[q+'_mean_C' for q in legacy.ROOMS],*[q+'_end_C' for q in legacy.ROOMS],*[f'surface_{i:03d}_end_C' for i in range(123)],*WINDOW_KEYS,*EXPOSED_KEYS,*f2b.KEYS]});rows.append(r)
        return rows
    a=make();b=make();check(passed(gates(same_input_compare(a,b,10),'tight')),'Identical case gate');b[0]['living_mean_C']+=.2;b[1]['window_1_glass_blind_end_C']+=.2;b[2][f2b.KEYS[3]]+=.3;v=same_input_compare(a,b,10);check(not passed(gates(v,'mesh')) and abs(v['all']['air_mean_max_K']-.2)<1e-12 and abs(v['all']['window_state_max_K']-.2)<1e-12 and abs(v['all']['wall_flux_mean_max_W_m2']-.3)<1e-12,'Native peak gate')
    b[0]['interval_end']='wrong'
    try:same_input_compare(a,b,10)
    except ValueError:pass
    else:raise ValueError('Bad alignment accepted')
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'checkpoint.json.gz';identity={'case':'fixture'};payload={'y':[1.,2.],'rows':a};checkpoint_save(p,identity,payload);check(checkpoint_load(p,identity)==payload,'Checkpoint round-trip')
        try:checkpoint_load(p,{'case':'wrong'})
        except ValueError:pass
        else:raise ValueError('Wrong checkpoint identity accepted')
        with gzip.open(p,'wb') as f:f.write(b'0'*64+b'\n{}')
        try:checkpoint_load(p,identity)
        except ValueError:pass
        else:raise ValueError('Corrupt checkpoint accepted')
    print('PASS_G4_native_peak_and_checkpoint_integrity_self_tests',flush=True)


def restart_test(o):
    """Run actual-input short tests; temporary outputs, no existing caches touched."""
    import tempfile,copy
    cases=[('N2',60,16,2e-7,False),('O5',10,16,2e-7,False),('N2',60,32,2e-7,False),('O5',60,16,2e-8,True)]
    result={}
    for house,minutes,cells,rtol,switch in cases:
        with tempfile.TemporaryDirectory() as td:
            td=Path(td);a=SimpleNamespace(**vars(o),**legacy.settings(cells,minutes,rtol=rtol),houses=[house],hours=3 if switch else 2,start_hour=0,output_dir=td,checkpoint_path=td/'checkpoint.json.gz',checkpoint_identity=dict(development=True,house=house,minutes=minutes,cells=cells,rtol=rtol,switch_fixture=switch),checkpoint_every=60//minutes)
            gg,cc,ll,dd=replay.load_inputs(a);data=dd[house]
            if switch:
                # Controlled down/up/down test across the saved first interval. Use real open optics with first-hour thermal/weather inputs; not a replay of the actual schedule.
                r,b,w=data[1];r['south_blind']='up';data[1]=(r,b,copy.deepcopy(next(x[2] for x in data if x[0]['south_blind']=='up' and x[0] is not r)))
            a.output_dir=td/'original';a.output_dir.mkdir();old=g3b.simulate(gg,cc,ll,copy.deepcopy(data),a,house);a.output_dir=td/'resumed';a.output_dir.mkdir();a.stop_after=60//minutes
            try:simulate_checkpointed(gg,cc,ll,copy.deepcopy(data),a,house)
            except KeyboardInterrupt:pass
            else:raise ValueError('Expected test interruption')
            a.stop_after=None;resumed=simulate_checkpointed(gg,cc,ll,copy.deepcopy(data),a,house);check(old==resumed and (td/'original'/old['file']).read_bytes()==(td/'resumed'/resumed['file']).read_bytes(),'Restart is not identical to G3B');g3b.verify_window_outputs(f1.csv_rows(td/'resumed'/resumed['file']),resumed)
            result[f'{house}_{minutes}min_n{cells}'+('_tight_switch' if switch else '')]=dict(original_sha256=old['sha256'],resumed_sha256=resumed['sha256'],identical_report=True,intervals=old['intervals'],blind_switches=old['blind_switches'],energy_residual_J=resumed['max_integrated_energy_J'],wall_residual_J_m2=resumed['max_wall_residual_J_m2'],window_residual_W=resumed['max_window_instant_energy_residual_W'])
            print('PASS byte-identical restart',house,minutes,cells,'switch fixture' if switch else '',flush=True)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--archive',type=Path);p.add_argument('--stage',choices=('report','hourly','native'),default='report');p.add_argument('--houses',nargs='+',choices=HOUSES,default=list(HOUSES));p.add_argument('--kind',choices=('both','mesh','tight'),default='both');p.add_argument('--checkpoint-hours',type=int,default=24);p.add_argument('--self-test',action='store_true');p.add_argument('--restart-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return 0
    check(a.root is not None and a.archive is not None,'--root and --archive required');check(legacy.sha(a.archive)==f1.ARCHIVE,'Source archive mismatch');check(a.checkpoint_hours>=1 and len(a.houses)==len(set(a.houses)),'Invalid options');r=a.root;o=inputs(r);ident=legacy.identities(o);g3=load_g3(r,ident)
    if a.restart_test:
        print(json.dumps(restart_test(o),indent=2));return 0
    if a.stage=='report':consolidation(r,o,ident,g3);return 0
    return numerical(r,o,g3,60 if a.stage=='hourly' else 10,a.houses,('mesh','tight') if a.kind=='both' else (a.kind,),a.checkpoint_hours)

if __name__=='__main__':sys.exit(main())
