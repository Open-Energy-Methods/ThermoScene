"""Civilian building-energy dry-bulb sensitivity; not validated demand."""
import argparse, csv, datetime as dt, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from benchmark_fzk_zone_rc import read, sha, require
from benchmark_fzk_coupled_fvm import coupled
from benchmark_fzk_environment import propagator, ventilation
from benchmark_fzk_heating import ideal_load
SOURCE='https://climate.onebuilding.org/WMO_Region_6_Europe/DEU_Germany/BW_Baden-Wurttemberg/DEU_BW_Karlsruhe.107270_TMYx.2011-2025.zip'
CAL=[dt.datetime(2001,1,1)+dt.timedelta(hours=i) for i in range(8760)]

def parse_epw(data):
    rows=list(csv.reader(io.StringIO(data.decode('utf-8-sig'))))
    require(len(rows)==8768,'Expected eight headers and 8760 hourly records')
    require(rows[0][0]=='LOCATION' and len(rows[0])>=10,'Invalid location header')
    require(rows[7][0]=='DATA PERIODS' and int(rows[7][1])==1 and int(rows[7][2])==1,'Expected one hourly data period')
    temps=[]; years=set()
    for r,t in zip(rows[8:],CAL):
        require(len(r)>=35 and (tuple(map(int,r[1:4]))==(t.month,t.day,t.hour+1) and int(r[4]) in (0,60)),f'Invalid calendar record: {t}')
        v=float(r[6]); require(np.isfinite(v) and -70<v<70,'Missing or invalid dry bulb'); temps.append(v); years.add(int(r[0]))
    loc=rows[0]; nums=list(map(float,loc[6:10])); require(np.all(np.isfinite(nums)),'Invalid location metadata')
    return np.array(temps),dict(city=loc[1],region=loc[2],country=loc[3],source=loc[4],station=loc[5],latitude=nums[0],longitude=nums[1],utc_offset_hours=nums[2],elevation_m=nums[3],record_years=sorted(years),comments=rows[5:7])

def load_weather(path):
    raw=Path(path).read_bytes(); member=None
    if zipfile.is_zipfile(io.BytesIO(raw)):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            entries=[x for x in z.namelist() if x.lower().endswith('.epw')]; require(len(entries)==1,'Expected exactly one EPW'); member=entries[0]; data=z.read(member)
    else: data=raw
    T,meta=parse_epw(data); meta.update(filename=Path(path).name,archive_sha256=hashlib.sha256(raw).hexdigest(),epw_member=member,epw_sha256=hashlib.sha256(data).hexdigest()); return T,meta

def annual(model,weather,night=False):
    ids,names,vol,C,K,O,G,ro,rg,_=model; n=len(ids); seconds=3600.; ground=10.; ach=.6
    require(len(weather)==8760 and np.all(np.isfinite(weather)),'Expected complete annual forcing')
    Hv=np.zeros_like(C); Hv[:n]=ventilation(vol,ach); A=K+np.diag(Hv)
    step=propagator(C,A,seconds); z=np.zeros_like(C); unit=np.eye(len(C))
    state_maps=[step(unit[:,i],z) for i in range(len(C))]; P=np.column_stack([v[0] for v in state_maps]); J=np.column_stack([v[1] for v in state_maps])
    B=np.column_stack([O+Hv,G,unit[:,:n]]); maps=[step(z,B[:,i]) for i in range(B.shape[1])]; F=np.column_stack([v[0] for v in maps]); L=np.column_stack([v[1] for v in maps]); R=F[:n,2:]
    require(np.allclose(R,R.T,atol=1e-12) and np.linalg.eigvalsh(R).min()>0,'Invalid heating response')
    sink=np.stack([O,G,Hv]); Ji=sink@J; Li=sink@L; sinktot=sink.sum(axis=1)
    T=np.full(len(C),20.); T[n:]=np.linalg.solve(K[n:,n:],10*G[n:]-K[n:,:n]@T[:n])
    for cycle in range(1,7):
        initial=T.copy(); monthly=np.zeros((12,4)); peak=max_res=max_def=throughput=heat=0.; zoneheat=np.zeros(n); loss=np.zeros(3)
        for i,to in enumerate(weather):
            target=17. if night and (CAL[i].hour<6 or CAL[i].hour>=22) else 20.
            free=P@T+F[:,:2]@np.array([to,ground]); q=ideal_load(free[:n],R,np.full(n,target)); inputs=np.r_[to,ground,q]; new=free+F[:,2:]@q
            e=Ji@T+Li@inputs-seconds*sinktot*np.array([to,ground,to]); delivered=seconds*q.sum(); storage=float(C@(new-T)); res=storage+e.sum()-delivered
            require(np.isfinite(res) and abs(res)<max(.01,1e-9*(abs(storage)+np.abs(e).sum()+delivered)),'Interval energy conservation failed')
            T=new; heat+=delivered; zoneheat+=q*seconds; loss+=e; peak=max(peak,float(q.sum())); throughput+=delivered+np.abs(e).sum(); max_res=max(max_res,abs(res)); max_def=max(max_def,float(np.max(target-T[:n]))); monthly[CAL[i].month-1]+=np.r_[delivered,e]
        cycle_error=float(np.max(np.abs(T-initial)))
        if cycle_error<1e-3: break
    require(cycle_error<1e-3,'Repeated-year warmup did not converge'); require(max_def<1e-7,'Ideal heating endpoint target violated')
    stored=float(C@(T-initial)); residual=stored+loss.sum()-heat; require(abs(residual)<max(.05,1e-9*throughput),'Annual conservation failed')
    return dict(heating_kWh=heat/3.6e6,peak_interval_W=peak,net_heat_out_kWh=dict(zip(['fabric','ground_proxy','ventilation'],(loss/3.6e6).tolist())),storage_change_kWh=stored/3.6e6,annual_energy_residual_J=residual,max_interval_residual_J=max_res,max_endpoint_deficit_K=max_def,warmup_cycles_including_reported_year=cycle,max_year_end_start_difference_K=cycle_error,zone_heating_kWh=dict(zip(ids,(zoneheat/3.6e6).tolist())),monthly=[dict(month=i+1,**dict(zip(['heating_kWh','fabric_net_out_kWh','ground_proxy_net_out_kWh','ventilation_net_out_kWh'],(row/3.6e6).tolist()))) for i,row in enumerate(monthly)])

def tests():
    h=['LOCATION,Test,Test,DEU,Synthetic,000000,49,8,1,100']+['X']*6+['DATA PERIODS,1,1,Data,Monday,1/1,12/31']; rows=[','.join(map(str,[2001,t.month,t.day,t.hour+1,60,'?',0]+[0]*28)) for t in CAL]; data=('\n'.join(h+rows)+'\n').encode(); T,_=parse_epw(data); require(len(T)==8760 and np.all(T==0),'Full calendar parse')
    for bad in [data.replace(b'2001,1,1,1,60,?,0,',b'2001,1,1,1,60,?,99.9,',1),data.replace(b'2001,1,1,1,60,',b'2001,1,1,2,60,',1),b'\n'.join(data.splitlines()[:-1])]:
        try: parse_epw(bad)
        except ValueError: pass
        else: raise ValueError('Malformed weather accepted')
    return 4

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('bim','transmission','materials','weather','output'): p.add_argument(k)
    p.add_argument('--synthetic-test',action='store_true'); a=p.parse_args(); bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]); require(sha(a.bim)==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch'); require(bim['sha256']==mat['source_ifc_sha256'],'Source mismatch')
    nt=tests(); model=coupled(bim,tr,mat,'lightweight_cast',16,'matched_U')
    if a.synthetic_test: weather=np.zeros(8760); meta={'source':'synthetic constant zero C, not Karlsruhe weather'}
    else: weather,meta=load_weather(a.weather); require(meta['station']=='107270','Expected Karlsruhe WMO 107270; check EPW LOCATION'); meta['expected_download_source']=SOURCE
    result=dict(status='synthetic_regression' if a.synthetic_test else 'civilian_annual_dry_bulb_sensitivity_not_validated_demand',input_sha256={k:sha(getattr(a,k)) for k in ('bim','transmission','materials')},weather=meta,weather_stats_C=dict(min=float(weather.min()),max=float(weather.max()),mean=float(weather.mean())),assumptions=dict(model='matched_U/lightweight_cast/N16',time='hourly local standard time; EPW endpoint sample held over hour; no DST',ground_C=10,ach=.6,control='unlimited endpoint heating, no cooling',schedule='constant 20 or 17 from 22:00 to 06:00, otherwise 20',warmup='repeat year until max state mismatch < 0.001 K',omissions='solar, internal gains, unresolved geometry, thermal bridges, heat recovery, humidity; ground proxy; not electricity or fuel'),parser_tests=nt,cases={})
    print('Weather:',result['weather_stats_C'],flush=True)
    for night in (False,True):
        label='night_setback_17' if night else 'constant_20'; s=annual(model,weather,night); result['cases'][label]=s; print(f'{label}: heat={s["heating_kWh"]:.3f} kWh | peak={s["peak_interval_W"]:.2f} W | warmup cycles={s["warmup_cycles_including_reported_year"]} | year mismatch={s["max_year_end_start_difference_K"]:.3e} K | residual={s["annual_energy_residual_J"]:.3e} J',flush=True)
    if a.synthetic_test:
        ids,names,vol,C,K,O,G,ro,rg,_=model; expected=(20*(ro.sum()+ventilation(vol,.6).sum())+10*rg.sum())*8760/1000; require(abs(result['cases']['constant_20']['heating_kWh']-expected)<1e-5,'Annual constant hold regression'); result['constant_hold_expected_kWh']=float(expected); print('Annual constant hold regression: PASS')
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8');print('Parser tests:',nt);print('Saved:',out)
if __name__=='__main__': main()
