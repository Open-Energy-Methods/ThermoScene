"""Read-only annual civilian building sensible-energy archive comparison.

Uses Stage 7 schema 1 exports; no numerical model or EnergyPlus execution.
Temperatures are endpoint samples, and heating powers are interval means.
"""
import argparse
import calendar
import csv
from datetime import datetime, timedelta
import hashlib
import io
import json
from pathlib import Path
import tempfile
import zipfile

import numpy as np
from .building_results import verify_archive
from .building_simulation import ENERGY_FIELDS

KWH = 3.6e6
FIELDS = tuple(x[:-2] + '_kWh' for x in ENERGY_FIELDS)
IH = ('interval_index','start_local_standard','end_local_standard','duration_s',
      'envelope_outdoor_C','ventilation_outdoor_C','heating_mean_W',*ENERGY_FIELDS)
ZH = ('interval_index','zone_id','air_endpoint_C','target_endpoint_C',
      'endpoint_deficit_K','heating_mean_W','heating_J')
MH = ('month',*FIELDS)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(a, b, msg, atol=1e-6, rtol=1e-9):
    require(np.allclose(a,b,atol=atol,rtol=rtol),msg)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def csv_rows(z, name, headers):
    reader = csv.DictReader(io.StringIO(z.read(name).decode('utf-8')))
    require(tuple(reader.fieldnames or ()) == headers, f'Unexpected {name} schema')
    result = list(reader)
    require(all(None not in x and all(v is not None for v in x.values()) for x in result), f'Malformed {name}')
    return result


def numeric(rows, keys):
    a = np.array([[float(r[k]) for k in keys] for r in rows], dtype=float)
    require(np.isfinite(a).all(), 'Nonfinite archive values')
    return a


def read_annual(path):
    """Verify bytes and recompute key semantic ledgers. Annual periods only."""
    path = Path(path)
    # The input is read only; retain a digest of the bytes analysed.
    raw = path.read_bytes()
    meta = verify_archive(io.BytesIO(raw))
    require(meta.get('schema_version') == 1, 'Expected schema 1 summary')
    dt = meta['config']['dt_s']; ids = tuple(meta['zone_ids']); n = len(ids)
    require(type(dt) is int and dt > 0 and 3600 % dt == 0, 'Invalid timestep')
    k = 8760 * (3600//dt)
    require(meta['interval_count'] == k and n > 0 and len(set(ids)) == n, 'Expected complete annual archive and unique zones')
    vol = np.array(meta['zone_volume_m3'], dtype=float)
    require(vol.shape == (n,) and np.isfinite(vol).all() and (vol>0).all(), 'Invalid zone volumes')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ir = csv_rows(z,'intervals.csv',IH); zr = csv_rows(z,'zones.csv',ZH); mr = csv_rows(z,'monthly.csv',MH)
    require(len(ir)==k and len(zr)==k*n and len(mr)==12, 'Invalid annual row counts')
    t0=datetime(2001,1,1)
    month=np.empty(k,dtype=int)
    for i,r in enumerate(ir):
        start=t0+timedelta(seconds=i*dt); end=start+timedelta(seconds=dt)
        require(int(r['interval_index'])==i and int(r['duration_s'])==dt and r['start_local_standard']==start.isoformat() and r['end_local_standard']==end.isoformat(), 'Invalid interval calendar or ordering')
        month[i]=start.month
    for i,r in enumerate(zr):
        require(int(r['interval_index'])==i//n and r['zone_id']==ids[i%n], 'Invalid zone row ordering or identity')
    require([int(r['month']) for r in mr]==list(range(1,13)), 'Invalid monthly ordering')
    iv=numeric(ir, IH[4:]); zv=numeric(zr,ZH[2:]).reshape(k,n,5); mv=numeric(mr,FIELDS)
    energy=iv[:,3:]; heating=iv[:,2]; air,target,deficit,zheat,zjoule=np.moveaxis(zv,2,0)
    require((heating>=-1e-8).all() and (zheat>=-1e-8).all(), 'Negative delivered heating')
    close(deficit,np.maximum(target-air,0),'Endpoint deficit mismatch',atol=1e-8,rtol=0)
    close(zjoule,zheat*dt,'Zone energy mismatch',atol=.01)
    close(zheat.sum(1),heating,'Zone heating sum mismatch',atol=1e-6)
    close(heating*dt,energy[:,0],'Building heating energy mismatch',atol=.01)
    require((np.abs(energy[:,2:].sum(1)-energy[:,:2].sum(1))<=np.maximum(.01,1e-9*np.abs(energy).sum(1))).all(),'Energy ledger does not close')
    monthly=np.array([energy[month==m].sum(0)/KWH for m in range(1,13)])
    close(monthly,mv,'Monthly CSV ledger mismatch')
    s=meta['summary']; annual=energy.sum(0)/KWH
    close(annual,[s[f] for f in FIELDS],'Annual summary ledger mismatch')
    sm=s['monthly']; require([m['month'] for m in sm]==list(range(1,13)), 'Invalid summary monthly ordering')
    close(monthly,[[m[f] for f in FIELDS] for m in sm],'Monthly summary ledger mismatch')
    close(zjoule.sum(0)/KWH,[s['zone_heating_kWh'][z] for z in ids],'Zone annual summary mismatch')
    hourly=heating.reshape(8760,-1).mean(1)
    close([heating.max(),hourly.max(),air.max(),deficit.max(),k*dt/3600],
          [s['peak_interval_W'],s['peak_hourly_W'],s['max_air_endpoint_C'],s['max_endpoint_deficit_K'],s['hours']], 'Summary extrema mismatch')
    hot=np.maximum(air-26,0).sum(0)*dt/3600
    cold=deficit.sum(0)*dt/3600
    close([hot@vol/vol.sum(),cold@vol/vol.sum()],
          [s['volume_weighted_endpoint_exceedance_26C_Kh'],s['volume_weighted_endpoint_deficit_Kh']], 'Endpoint degree-hour summary mismatch')
    return dict(meta=meta,sha256=digest(raw),ids=ids,vol=vol,dt=dt,month=month,
                outdoor=iv[:,0],vent_outdoor=iv[:,1],energy=energy,monthly=monthly,
                hourly=hourly,heating=heating,air=air,target=target,deficit=deficit,
                zheat=zheat,zone_kWh=zjoule.sum(0)/KWH,hot_Kh=hot,deficit_Kh=cold)


def compatible(a,b):
    require(a['ids']==b['ids'] and a['dt']==b['dt'] and np.array_equal(a['vol'],b['vol']), 'Incompatible zone identity, volume or timestep')
    pa,pb=a['meta']['provenance'],b['meta']['provenance']
    for field,x,y in [('contract',pa.get('contract_sha256'),pb.get('contract_sha256')),
                      ('EPW',pa.get('weather',{}).get('epw_sha256'),pb.get('weather',{}).get('epw_sha256'))]:
        require(isinstance(x,str) and len(x)==64 and all(c in '0123456789abcdef' for c in x) and x==y, f'Missing or inconsistent {field} provenance')
    require(np.array_equal(a['outdoor'],b['outdoor']), 'Different envelope weather forcing')
    # Ventilation forcing may differ by configuration; explicitly report it.


def zone_labels(a,contract=None):
    if contract is None:
        return [f'Z{i+1:02d}' for i in range(len(a['ids']))]
    raw=Path(contract).read_bytes()
    require(digest(raw)==a['meta']['provenance'].get('contract_sha256'), 'Zone-label contract checksum mismatch')
    zones=json.loads(raw.decode('utf-8-sig'))['zones']; names={z['id']:z.get('name',z['id']) for z in zones}
    require(len(names)==len(zones) and set(names)==set(a['ids']), 'Zone-label IDs mismatch')
    return [f'Z{i+1:02d} {names[z]}' for i,z in enumerate(a['ids'])]


def compare(a,b,labels):
    compatible(a,b)
    ca,cb=a['meta']['config'],b['meta']['config']
    sa,sb=a['meta']['summary'],b['meta']['summary']
    def per_case(x):
        return {k:x['meta']['summary'][k] for k in (*FIELDS,'peak_hourly_W','max_air_endpoint_C','volume_weighted_endpoint_exceedance_26C_Kh','volume_weighted_endpoint_deficit_Kh','periodic_converged','closure_K')}
    # Upward target transitions at interval starts, including periodic year boundary only for periodic initialization.
    previous=np.roll(b['target'],1,axis=0)
    transitions=np.any(b['target']>previous+1e-8,axis=1)
    if not sb['periodic_converged']: transitions[0]=False
    recovery_hours=np.unique(np.flatnonzero(transitions)//(3600//b['dt']))
    recovery=None
    if recovery_hours.size:
        delta=b['hourly'][recovery_hours]-a['hourly'][recovery_hours]
        recovery=dict(hour_count=int(len(delta)),baseline_mean_W=float(a['hourly'][recovery_hours].mean()),candidate_mean_W=float(b['hourly'][recovery_hours].mean()),mean_candidate_minus_baseline_W=float(delta.mean()),max_abs_difference_W=float(np.abs(delta).max()),worst_hour_index=int(recovery_hours[np.argmax(np.abs(delta))]))
    peak_day=int(np.argmax(b['hourly'])//24)
    zones=[dict(zone_id=z,label=labels[i],volume_m3=float(a['vol'][i]),baseline_heating_kWh=float(a['zone_kWh'][i]),candidate_heating_kWh=float(b['zone_kWh'][i]),baseline_endpoint_exceedance_26C_Kh=float(a['hot_Kh'][i]),candidate_endpoint_exceedance_26C_Kh=float(b['hot_Kh'][i]),baseline_endpoint_deficit_Kh=float(a['deficit_Kh'][i]),candidate_endpoint_deficit_Kh=float(b['deficit_Kh'][i])) for i,z in enumerate(a['ids'])]
    return dict(schema_version=1, scope='Civilian equivalent building scenario comparison; not measured energy, operative comfort or equipment sizing', time_basis='Nominal non-leap local standard year 2001; temperatures at interval end; powers are interval means',input_archive_sha256={'baseline':a['sha256'],'candidate':b['sha256']},input_provenance={'baseline':a['meta']['provenance'],'candidate':b['meta']['provenance']},configurations={'baseline':ca,'candidate':cb},config_changes={k:{'baseline':ca.get(k),'candidate':cb.get(k)} for k in sorted(set(ca)|set(cb)) if ca.get(k)!=cb.get(k)},baseline=per_case(a),candidate=per_case(b),heating_candidate_minus_baseline_kWh=sb['heating_kWh']-sa['heating_kWh'],heating_reduction_pct=None if sa['heating_kWh']==0 else 100*(1-sb['heating_kWh']/sa['heating_kWh']),candidate_peak_day_of_year=peak_day+1,recovery=recovery,zones=zones)


def plots(a,b,labels,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    def save(fig,name):
        fig.tight_layout(); fig.savefig(out/name,dpi=150); plt.close(fig)
    x=np.arange(12); width=.38
    fig,ax=plt.subplots(figsize=(9,4)); ax.bar(x-width/2,a['monthly'][:,0],width,label='Baseline'); ax.bar(x+width/2,b['monthly'][:,0],width,label='Candidate'); ax.set_xticks(x,calendar.month_abbr[1:]); ax.set_ylabel('Delivered heating (kWh)'); ax.set_title('Monthly heating — nominal TMY calendar'); ax.legend(); save(fig,'monthly_heating.png')
    fig,ax=plt.subplots(figsize=(9,4)); ax.plot(np.arange(1,8761),np.sort(a['hourly'])[::-1]/1000,label='Baseline'); ax.plot(np.arange(1,8761),np.sort(b['hourly'])[::-1]/1000,label='Candidate'); ax.set(xlabel='Ranked hour (h)',ylabel='Mean hourly heating (kW)',title='Heating load duration (not instantaneous equipment power)'); ax.legend(); save(fig,'load_duration.png')
    y=np.arange(len(labels))
    fig,ax=plt.subplots(figsize=(9,max(3,0.5*len(labels)+1.4))); ax.barh(y-width/2,a['zone_kWh'],width,label='Baseline'); ax.barh(y+width/2,b['zone_kWh'],width,label='Candidate'); ax.set_yticks(y,labels); ax.invert_yaxis(); ax.set_xlabel('Annual heating (kWh)'); ax.legend(); save(fig,'zone_heating.png')
    for key,name,title in [('hot_Kh','zone_exceedance.png','Endpoint exceedance above 26°C'),('deficit_Kh','zone_deficit.png','Endpoint deficit below heating target')]:
        fig,ax=plt.subplots(figsize=(9,max(3,.5*len(labels)+1.4))); ax.barh(y-width/2,a[key],width,label='Baseline'); ax.barh(y+width/2,b[key],width,label='Candidate'); ax.set_yticks(y,labels); ax.invert_yaxis(); ax.set_xlabel('Endpoint degree-hours (K·h; discrete indicator)'); ax.set_title(title); ax.set_xlim(left=0);
        if max(a[key].max(),b[key].max())<1e-6:
            ax.set_xlim(0,1e-6); ax.text(.5,.5,'All values below 10⁻⁶ K·h',transform=ax.transAxes,ha='center',va='center')
        ax.legend(); save(fig,name)
    day=int(np.argmax(b['hourly'])//24); step=3600//b['dt']; start=day*24*step; stop=start+24*step; t=np.arange(24*step+1)/step
    fig,ax=plt.subplots(figsize=(9,4)); ax.stairs(a['heating'][start:stop]/1000,t,baseline=None,label='Baseline'); ax.stairs(b['heating'][start:stop]/1000,t,baseline=None,label='Candidate'); ax.set(xlabel='Hour of day (local standard time)',ylabel='Interval mean heating (kW)',title=f'Candidate peak-heating day — day {day+1}'); ax.set_xlim(0,24); ax.legend(); save(fig,'peak_day_heating.png')
    fig,ax=plt.subplots(figsize=(9,4)); ax.plot(t[1:],b['air'][start:stop]); ax.plot(t[1:],b['target'][start:stop,0],'k--',label='Target (first zone)'); ax.set(xlabel='Interval-end hour (local standard time)',ylabel='Zone air endpoint (°C)',title=f'Candidate zone temperatures — day {day+1}'); ax.set_xlim(0,24); ax.legend([*labels,'Target (first zone)'],fontsize='small',ncol=2); save(fig,'peak_day_temperatures.png')


def export_comparison(baseline,candidate,output,contract=None):
    output=Path(output)
    if output.exists(): raise FileExistsError(output)
    a,b=read_annual(baseline),read_annual(candidate); compatible(a,b); labels=zone_labels(a,contract); report=compare(a,b,labels)
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        root=Path(tmp); plots(a,b,labels,root)
        report['analysis_source_sha256']=digest(Path(__file__).read_bytes())
        (root/'comparison.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        with (root/'zone_comparison.csv').open('w',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(report['zones'][0])); w.writeheader(); w.writerows(report['zones'])
        with (root/'monthly_comparison.csv').open('w',encoding='utf-8',newline='') as f:
            w=csv.writer(f); w.writerow(['month',*(f'{case}_{field}' for case in ('baseline','candidate') for field in FIELDS)])
            for m in range(12): w.writerow([m+1,*a['monthly'][m],*b['monthly'][m]])
        (root/'README.md').write_text('# Annual building performance comparison\n\nBaseline and candidate refer to the first and second input archives. See comparison.json for configuration changes and provenance. Scenario differences are not isolated causal effects if multiple inputs change. The nominal calendar is not an observation year. Endpoint degree-hours are sampled indicators, not operative comfort or continuous exceedance. Heating is ideal sensible heat, not electricity or equipment capacity. Recovery comparison reports mean hourly heating in hours with upward candidate target transitions; it does not qualify transient recovery. The EP06 setback transient failures remain unchanged.\n',encoding='utf-8')
        payload={p.name:p.read_bytes() for p in root.iterdir()}
        manifest={k:{'sha256':digest(v),'bytes':len(v)} for k,v in payload.items()}
        staged=root/'comparison.zip'
        with zipfile.ZipFile(staged,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for name,data in payload.items(): z.writestr(name,data)
            z.writestr('manifest.json',json.dumps({'schema_version':1,'files':manifest},indent=2))
        with zipfile.ZipFile(staged) as z:
            require(z.testzip() is None and set(z.namelist())==set(payload)|{'manifest.json'},'Output archive corruption')
            for name,expected in manifest.items(): require(digest(z.read(name))==expected['sha256'],'Output hash mismatch')
        with output.open('xb') as f: f.write(staged.read_bytes())
    return report


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('baseline','candidate','output'): p.add_argument('--'+x,type=Path,required=True)
    p.add_argument('--contract',type=Path)
    a=p.parse_args(argv)
    r=export_comparison(a.baseline,a.candidate,a.output,a.contract)
    print(json.dumps({k:r[k] for k in ('baseline','candidate','heating_reduction_pct','config_changes','recovery')},indent=2,allow_nan=False))
    print('Saved verified comparison:',a.output)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
