#!/usr/bin/env python3
"""EP07-F1: read-only empirical scoring of frozen Annex 58 Experiment 1 predictions."""
import argparse, csv, datetime as dt, math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import qualify_ep07e3c_full as legacy

ROOMS=legacy.ROOMS
OBS_ROOM={r:('bathroom' if r=='bath' else r)+'_C' for r in ROOMS}
HEATED=tuple(r for r in ROOMS if r!='corridor')
OBS_HEAT={r:'heater_'+('bathroom' if r=='bath' else r)+'_W' for r in HEATED}
PHASES={**legacy.PHASES,'post_logged_end':96}
CONTROL={'initialization','constant_30','reinitialization'}
DYNAMIC={'ROLBS','free_float_to_logged_end'}
HOUSES=('N2','O5')
STATUS='PASS_empirical_scoring_execution_accuracy_not_qualified'
ARCHIVE='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
check=legacy.check


def expected_role(phase,flag):
    if phase in ('initialization','reinitialization'):return 'exclude_initialization'
    if phase=='post_logged_end':return 'exclude_post_logged_end'
    if flag:return 'exclude_O5_outage_review'
    return 'heating_energy' if phase=='constant_30' else 'room_temperature'


def flag_at(house,minutes,t):
    return int(house=='O5' and dt.datetime.fromisoformat('2013-09-03T04:00:00+01:00')<=t<=dt.datetime.fromisoformat('2013-09-03T'+('08:30' if minutes==10 else '09:00')+':00+01:00'))


def csv_rows(p):
    with p.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))


def read_observations(prepared,man,house,minutes):
    name=f'{house}_observations_{minutes}min.csv';p=prepared/name
    spec=man['files'][name];check(legacy.sha(p)==spec['sha256'],'Observation checksum mismatch: '+name)
    rows=csv_rows(p);check(len(rows)==spec['rows']==984*60//minutes,'Observation count')
    phases=[ph for ph,h in PHASES.items() for _ in range(h*60//minutes)]
    for i,(r,phase) in enumerate(zip(rows,phases)):
        start=legacy.START+dt.timedelta(minutes=i*minutes);end=start+dt.timedelta(minutes=minutes);flag=flag_at(house,minutes,end)
        check(r['interval_start']==start.isoformat() and r['interval_end']==end.isoformat() and int(r['dt_s'])==60*minutes and r['phase']==phase,'Observation time/phase mismatch')
        check(int(r['outage_review'])==flag and r['evaluation_role']==expected_role(phase,flag),'Observation exclusion role mismatch')
        check(all(math.isfinite(float(r[k])) for k in (*OBS_ROOM.values(),*OBS_HEAT.values(),'living_67cm_C','living_187cm_C')),'Nonfinite measured target')
    for phase in PHASES:
        e=math.fsum(float(r[k])*minutes/60000 for r in rows if r['phase']==phase for k in OBS_HEAT.values())
        check(abs(e-man['phase_statistics'][f'{house}_{minutes}min'][phase]['heater_kWh'])<1e-8,'Measured phase energy provenance mismatch')
    return rows[:888*60//minutes],spec['sha256']


def verify_alignment(pred,obs,minutes,house):
    check(len(pred)==len(obs),'Prediction/observation count mismatch')
    for p,o in zip(pred,obs):
        check(all(p[k]==o[k] for k in ('interval_start','interval_end','phase')) and int(p['dt_s'])==int(o['dt_s'])==minutes*60 and int(p['outage_review'])==int(o['outage_review']),'Prediction/observation alignment mismatch')
        check(p['house']==house,'House mismatch')
        expected='heating_only_setpoint' if o['phase'] in CONTROL else 'measured_power'
        check(p['heating_mode']==expected,'Heating input role mismatch')
        check(p['blind']==('down' if house=='N2' or o['phase'] in ('initialization','reinitialization') else 'up'),'Blind schedule mismatch')


def stats(pred,obs):
    p=np.asarray(pred,dtype=float);o=np.asarray(obs,dtype=float)
    check(p.shape==o.shape and p.size>0 and np.isfinite(p).all() and np.isfinite(o).all(),'Invalid metric arrays')
    d=p-o;a=abs(d)
    return dict(samples=int(d.size),predicted_mean=float(p.mean()),observed_mean=float(o.mean()),bias=float(d.mean()),MAE=float(a.mean()),RMSE=float(np.sqrt(np.mean(d*d))),p95_abs=float(np.quantile(a,.95)),max_abs=float(a.max()))


def energy(pred,obs,minutes):
    p=math.fsum(pred)*minutes/60000;o=math.fsum(obs)*minutes/60000;d=p-o
    return dict(predicted_kWh=p,observed_kWh=o,delta_kWh=d,relative_error_pct=100*d/o if abs(o)>=1 else None)


def score(pred,obs,minutes,house,common_mask=None):
    verify_alignment(pred,obs,minutes,house)
    if common_mask is not None:check(len(common_mask)==len(obs),'Mask count')
    out={}
    for phase in legacy.PHASES:
        ids=[i for i,o in enumerate(obs) if o['phase']==phase];ii=[i for i in ids if not int(obs[i]['outage_review']) and (common_mask is None or common_mask[i])]
        if not ids:continue
        check(bool(ii),'Entire phase excluded')
        x=np.array([[float(pred[i][r+'_mean_C']) for r in ROOMS] for i in ii]);y=np.array([[float(obs[i][OBS_ROOM[r]]) for r in ROOMS] for i in ii])
        px=np.array([[float(pred[i][r+'_heater_mean_W']) for r in HEATED] for i in ii]);oy=np.array([[float(obs[i][OBS_HEAT[r]]) for r in HEATED] for i in ii]);
        e=energy(px.sum(axis=1),oy.sum(axis=1),minutes)
        check(abs(e['predicted_kWh']-math.fsum(float(pred[i]['heater_kWh']) for i in ii))<1e-6,'Scoring heater ledger mismatch')
        if phase in DYNAMIC:
            # This is forcing agreement, not predictive accuracy. Do not compute percent accuracy.
            heat=dict(role='prescribed_input_consistency_only',predicted_kWh=e['predicted_kWh'],observed_kWh=e['observed_kWh'],delta_kWh=e['delta_kWh'],max_abs_W=float(abs(px-oy).max()))
            check(heat['max_abs_W']<1e-4,'Prescribed heater input differs from measured channel')
        else:
            heat=dict(role='primary_heating_demand' if phase=='constant_30' else 'diagnostic_excluded_initialization',**e,per_heater={r:energy(px[:,j],oy[:,j],minutes) for j,r in enumerate(HEATED)},total_power_W=stats(px.sum(axis=1),oy.sum(axis=1)))
        living=ROOMS.index('living');lo=np.array([float(obs[i]['living_67cm_C']) for i in ii]);hi=np.array([float(obs[i]['living_187cm_C']) for i in ii]);mid=y[:,living]
        out[phase]=dict(intervals_available=len(ids),intervals_scored=len(ii),excluded_intervals=len(ids)-len(ii),scored_hours=len(ii)*minutes/60,temperature_role='primary_temperature' if phase in DYNAMIC else 'diagnostic_controlled_or_initialization',temperature_K_equal_room_weight=stats(x,y),per_room_K={r:stats(x[:,j],y[:,j]) for j,r in enumerate(ROOMS)},living_sensor_height_diagnostic=dict(sensor_67_vs_125cm_K=stats(lo,mid),sensor_187_vs_125cm_K=stats(hi,mid),prediction_vs_67cm_K=stats(x[:,living],lo),prediction_vs_187cm_K=stats(x[:,living],hi)),heating=heat)
    return out


def paired(preds,obs,minutes):
    # O5 minus N2, on the same valid intervals. This is a paired-house contrast,
    # not an isolation of blinds: the buildings and measured inputs are not identical.
    a,b=(preds[h] for h in HOUSES);u,v=(obs[h] for h in HOUSES)
    check(len(a)==len(b)==len(u)==len(v),'Paired interval count')
    check(all(x['interval_end']==y['interval_end'] and x['phase']==y['phase'] for x,y in zip(u,v)),'Paired timing')
    out={}
    for phase in ('constant_30','ROLBS','free_float_to_logged_end'):
        ii=[i for i,o in enumerate(u) if o['phase']==phase and not int(o['outage_review']) and not int(v[i]['outage_review'])]
        if not ii:continue
        p=np.array([[float(b[i][r+'_mean_C'])-float(a[i][r+'_mean_C']) for r in ROOMS] for i in ii]);o=np.array([[float(v[i][OBS_ROOM[r]])-float(u[i][OBS_ROOM[r]]) for r in ROOMS] for i in ii]);d=dict(intervals=len(ii),hours=len(ii)*minutes/60,role='primary_paired_temperature' if phase in DYNAMIC else 'diagnostic_controlled_temperature',per_room_K={r:stats(p[:,j],o[:,j]) for j,r in enumerate(ROOMS)},pooled_K=stats(p,o))
        if phase=='constant_30':
            ph=math.fsum(float(b[i]['heater_kWh'])-float(a[i]['heater_kWh']) for i in ii);oh=math.fsum((float(v[i][k])-float(u[i][k]))*minutes/60000 for i in ii for k in OBS_HEAT.values());d['O5_minus_N2_heating_kWh']=dict(predicted=ph,observed=oh,delta=ph-oh)
        out[phase]=d
    return out


def aggregate_native(rows):
    check(len(rows)%6==0,'Native aggregation bins');out=[]
    for i in range(0,len(rows),6):
        block=rows[i:i+6];check(all(x['phase']==block[0]['phase'] and x['blind']==block[0]['blind'] and x['heating_mode']==block[0]['heating_mode'] and x['house']==block[0]['house'] for x in block),'Native phase/house mismatch');check(all(x['interval_end']==y['interval_start'] for x,y in zip(block,block[1:])),'Native discontinuity')
        r={k:block[0][k] for k in ('house','phase','blind','heating_mode','interval_start')};r.update(interval_end=block[-1]['interval_end'],dt_s='3600',outage_review=str(int(any(int(x['outage_review']) for x in block))),heater_kWh=math.fsum(float(x['heater_kWh']) for x in block));r.update({k:math.fsum(float(x[k]) for x in block)/6 for k in [*[q+'_mean_C' for q in ROOMS],*[q+'_heater_mean_W' for q in ROOMS]]});out.append(r)
    return out


def common_hourly_temperature(hourly,native,obs,house):
    # Compare predictions on identical original-hourly target records, not native targets.
    # Use union of outage flags; avoid comparing prescribed power across distinct forcing series.
    ag=aggregate_native(native);check(len(ag)==len(hourly)==len(obs),'Hourly aggregation count')
    for a,h,o in zip(ag,hourly,obs):check(all(a[k]==h[k]==o[k] for k in ('interval_start','interval_end','phase')) and a['house']==h['house']==house,'Common hourly time mismatch')
    out={}
    for phase in ('ROLBS','free_float_to_logged_end'):
        ii=[i for i,r in enumerate(obs) if r['phase']==phase and not int(r['outage_review']) and not int(ag[i]['outage_review'])]
        p=np.array([[float(hourly[i][r+'_mean_C']) for r in ROOMS] for i in ii]);n=np.array([[float(ag[i][r+'_mean_C']) for r in ROOMS] for i in ii]);o=np.array([[float(obs[i][OBS_ROOM[r]]) for r in ROOMS] for i in ii]);out[phase]=dict(hours=len(ii),hourly=stats(p,o),native_aggregated=stats(n,o),per_room={r:dict(hourly=stats(p[:,j],o[:,j]),native_aggregated=stats(n[:,j],o[:,j])) for j,r in enumerate(ROOMS)})
    return out


def self_test():
    s=stats([2,4],[1,6]);check(s['bias']==-.5 and s['MAE']==1.5 and abs(s['RMSE']-math.sqrt(2.5))<1e-14,'Metric sign and denominator')
    check(energy([2000],[1000],60)['relative_error_pct']==100,'Energy conversion');check(energy([0],[0],60)['relative_error_pct'] is None,'Near-zero denominator')
    check(expected_role('ROLBS',1)=='exclude_O5_outage_review' and expected_role('reinitialization',0)=='exclude_initialization','Evaluation roles')
    check(flag_at('O5',10,dt.datetime.fromisoformat('2013-09-03T08:30:00+01:00'))==1 and flag_at('O5',10,dt.datetime.fromisoformat('2013-09-03T08:40:00+01:00'))==0,'Outage boundaries')
    p=[];o=[]
    for i in range(6):
        start=legacy.START+dt.timedelta(minutes=10*i);r=dict(interval_start=start.isoformat(),interval_end=(start+dt.timedelta(minutes=10)).isoformat(),dt_s='600',phase='ROLBS',outage_review='0');z=dict(r,house='N2',heating_mode='measured_power',blind='down',heater_kWh=.1);z.update({r+'_mean_C':21. for r in ROOMS});z.update({r+'_heater_mean_W':100. for r in HEATED});z['corridor_heater_mean_W']=0.;p.append(z);q=dict(r,living_67cm_C=20.,living_187cm_C=20.);q.update({v:20. for v in OBS_ROOM.values()});q.update({v:100. for v in OBS_HEAT.values()});o.append(q)
    p[0]['living_mean_C']=100.;p[0]['outage_review']=o[0]['outage_review']='1';d=score(p,o,10,'N2')['ROLBS'];check(d['intervals_scored']==5 and d['temperature_K_equal_room_weight']['RMSE']==1 and d['heating']['role']=='prescribed_input_consistency_only','Mask and forcing-role fixture')
    ag=aggregate_native(p);check(len(ag)==1 and abs(ag[0]['heater_kWh']-.6)<1e-12 and ag[0]['outage_review']=='1','Aggregation fixture')
    p[1]['living_heater_mean_W']=101.;p[1]['heater_kWh']+=1/6000
    try:score(p,o,10,'N2')
    except ValueError:pass
    else:raise ValueError('Altered prescribed power accepted')
    p[1]['living_heater_mean_W']=100.;p[1]['heater_kWh']-=1/6000
    p[0]['interval_end']='invalid'
    try:score(p,o,10,'N2')
    except ValueError:pass
    else:raise ValueError('Misaligned fixture accepted')
    print('PASS_EP07F_metric_and_exclusion_self_tests')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    check(a.root is not None,'--root required');r=a.root;old=r/'replay_full';new=r/'replay_resolution_v2';prepared=r/'prepared'
    mesh=legacy.read(old/'summary_mesh.json');sens=legacy.read(old/'summary_sensitivity.json');native=legacy.read(new/'summary_resolution.json');man=legacy.read(prepared/'manifest.json')
    check(man['status']=='PASS_interval_inputs_and_targets_not_solver_ready' and man['archive_sha256']==ARCHIVE and man['revision']=='EP07-C parser correction 1','Observation provenance')
    args=SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')})
    ident=legacy.identities(args);nid={**ident,'scripts':{**ident['scripts'],'qualify_ep07e3c_resolution_fix.py':legacy.sha(Path(__file__).with_name('qualify_ep07e3c_resolution_fix.py'))},'integration':'interval_local_ledger_retry_v1'}
    check(mesh['status']=='PASS_hourly_numerical_screen_not_empirical_validation' and mesh['hours']==888 and all(mesh['gates'][h]=={'mesh':True,'tight':True} for h in HOUSES),'Hourly gate not passed')
    check(sens['status']=='PASS_replay_execution_only_not_qualified' and sens['stage']=='sensitivity' and sens['hours']==888,'Sensitivity execution incomplete')
    check(native['status']=='PASS_corrected_native_replay_execution_only_not_qualified' and native['hours']==888,'Native execution incomplete')
    check(ident==mesh['identity']==sens['identity']==native['legacy_identity'] and nid==native['native_identity'],'Execution provenance mismatch')
    obs={};obs_hash={};pred={};reports={};pred_hash={}
    cases=['hourly_n16','hourly_n16_init25','hourly_n16_kp4000','native10_n16_local']
    for h in HOUSES:
        obs[h]={}
        for m in (60,10):obs[h][m],obs_hash[f'{h}_{m}min']=read_observations(prepared,man,h,m)
        pred[h]={};reports[h]={}
        for case in cases:
            is_native=case=='native10_n16_local';minutes=10 if is_native else 60;directory=new if is_native else old;cfg=legacy.CASES['native10_n16' if is_native else case];summary=native if is_native else sens
            cm,rows=legacy.read_case(directory/case/h,nid if is_native else ident,cfg,h,888)
            check(cm['status']=='PASS_continuous_replay_numerics_not_empirical_validation' and cm['room_order']==list(ROOMS) and cm['report']==summary['reports'][h][case],'Prediction case manifest mismatch')
            if case=='hourly_n16':check(cm['report']==mesh['reports'][h][case]==native['reports'][h][case],'Frozen baseline mismatch')
            pred[h][case]=rows;pred_hash[h+'/'+case]=cm['report']['sha256'];d=score(rows,obs[h][minutes],minutes,h);reports[h][case]=d
            heat=d['constant_30']['heating'];print(f"{h} {case}: constant_30 heat {heat['predicted_kWh']:.3f}/{heat['observed_kWh']:.3f} kWh, bias {heat['relative_error_pct']:+.2f}%")
            for phase in ('ROLBS','free_float_to_logged_end'):
                x=d[phase];l=x['per_room_K']['living'];z=x['temperature_K_equal_room_weight'];print(f"  {phase}: {x['intervals_scored']}/{x['intervals_available']} intervals; living bias {l['bias']:+.3f} K, RMSE {l['RMSE']:.3f} K; all-room RMSE {z['RMSE']:.3f} K")
    contrasts={case:paired({h:pred[h][case] for h in HOUSES},{h:obs[h][10 if case=='native10_n16_local' else 60] for h in HOUSES},10 if case=='native10_n16_local' else 60) for case in cases}
    common={h:common_hourly_temperature(pred[h]['hourly_n16'],pred[h]['native10_n16_local'],obs[h][60],h) for h in HOUSES}
    result=dict(status=STATUS,source=man['source'],archive_sha256=ARCHIVE,source_summaries={str(v.relative_to(r)):legacy.sha(v) for v in (old/'summary_mesh.json',old/'summary_sensitivity.json',new/'summary_resolution.json',prepared/'manifest.json')},scoring_script_sha256=legacy.sha(Path(__file__)),prediction_sha256=pred_hash,observation_sha256=obs_hash,room_order=list(ROOMS),reports=reports,paired_house_contrasts=contrasts,common_hourly_temperature_reference=common,notes=['Signed errors are predicted minus observed; relative heating error uses measured energy, null if magnitude <1 kWh. Pooled temperature metrics weight each room/interval equally.','Primary roles: constant_30 heating demand; ROLBS and free-floating interval-average room temperatures. Initialization/reinitialization and setpoint-phase air metrics diagnostic only. All flagged O5 targets excluded. Final 96 hours omitted.','Measured heater powers in ROLBS/free-floating are inputs: agreement is input consistency, not a prediction score.','Measured attic/cellar/weather/ventilation are boundary inputs; comparisons are conditional on these inputs. Original hourly and ten-minute observations are distinct series; common hourly temperature comparison aligns both predictions to the same hourly observations.','Living 125cm sensor is primary, other heights diagnostic; no measurement uncertainty propagation or calibration. Houses already inspected; not blind validation.','No surface/heat-flux empirical score: model outputs are interval-end lumped surface temperatures; measured wall channels are interval averages at specific locations, with unresolved mapping.','Hourly baseline numerically screened; native and sensitivity configurations not independently mesh-qualified. No empirical acceptance thresholds imposed. PASS means scoring completed, not empirical accuracy qualified.'])
    path=r/'audit/Annex58_EP07F1_empirical_assessment.json';legacy.write(path,result);print(STATUS);print('Saved:',path)

if __name__=='__main__':main()
