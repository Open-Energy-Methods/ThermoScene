"""Civilian building-energy internal-gain sensitivity; not validated demand."""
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
    temps=[]; years=set(); minutes=set()
    for r,t in zip(rows[8:],CAL):
        require(len(r)==35 and tuple(map(int,r[1:4]))==(t.month,t.day,t.hour+1),f'Invalid calendar record: {t}'); minutes.add(int(r[4]))
        v=float(r[6]); require(np.isfinite(v) and -70<v<70,'Missing or invalid dry bulb'); temps.append(v); years.add(int(r[0]))
    require(minutes in ({0},{60}),'Mixed or invalid minute convention'); loc=rows[0]; nums=list(map(float,loc[6:10])); require(np.all(np.isfinite(nums)),'Invalid location metadata')
    return np.array(temps),dict(minute_convention=next(iter(minutes)),city=loc[1],region=loc[2],country=loc[3],source=loc[4],station=loc[5],latitude=nums[0],longitude=nums[1],utc_offset_hours=nums[2],elevation_m=nums[3],record_years=sorted(years),comments=rows[5:7])

def load_weather(path):
    raw=Path(path).read_bytes(); member=None
    if zipfile.is_zipfile(io.BytesIO(raw)):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            entries=[x for x in z.namelist() if x.lower().endswith('.epw')]; require(len(entries)==1,'Expected exactly one EPW'); member=entries[0]; data=z.read(member)
    else: data=raw
    T,meta=parse_epw(data); meta.update(filename=Path(path).name,archive_sha256=hashlib.sha256(raw).hexdigest(),epw_member=member,epw_sha256=hashlib.sha256(data).hexdigest()); return T,meta

def annual(model,weather,gain,night=False):
    ids,names,vol,C,K,O,G,ro,rg,_=model; n=len(ids); seconds=3600.; ground=10.; ach=.6
    require(len(weather)==8760 and np.all(np.isfinite(weather)),'Expected complete annual forcing')
    gain=np.asarray(gain,float); require(gain.shape==(n,) and np.all(np.isfinite(gain)) and np.all(gain>=0),"Invalid sensible gains"); gain_J=float(seconds*gain.sum())
    Hv=np.zeros_like(C); Hv[:n]=ventilation(vol,ach); A=K+np.diag(Hv)
    step=propagator(C,A,seconds); z=np.zeros_like(C); unit=np.eye(len(C))
    state_maps=[step(unit[:,i],z) for i in range(len(C))]; P=np.column_stack([v[0] for v in state_maps]); J=np.column_stack([v[1] for v in state_maps])
    B=np.column_stack([O+Hv,G,unit[:,:n]]); maps=[step(z,B[:,i]) for i in range(B.shape[1])]; F=np.column_stack([v[0] for v in maps]); L=np.column_stack([v[1] for v in maps]); R=F[:n,2:]
    require(np.allclose(R,R.T,atol=1e-12) and np.linalg.eigvalsh(R).min()>0,'Invalid heating response')
    sink=np.stack([O,G,Hv]); Ji=sink@J; Li=sink@L; sinktot=sink.sum(axis=1)
    T=np.full(len(C),20.); T[n:]=np.linalg.solve(K[n:,n:],10*G[n:]-K[n:,:n]@T[:n])
    for cycle in range(1,7):
        initial=T.copy(); monthly=np.zeros((12,5)); exceed=0.; peak=max_res=max_def=throughput=heat=0.; zoneheat=np.zeros(n); loss=np.zeros(3)
        for i,to in enumerate(weather):
            target=17. if night and (CAL[i].hour<6 or CAL[i].hour>=22) else 20.
            free=P@T+F[:,:2]@np.array([to,ground])+F[:,2:]@gain; q=ideal_load(free[:n],R,np.full(n,target)); inputs=np.r_[to,ground,q+gain]; new=free+F[:,2:]@q
            e=Ji@T+Li@inputs-seconds*sinktot*np.array([to,ground,to]); delivered=seconds*q.sum(); storage=float(C@(new-T)); res=storage+e.sum()-delivered-gain_J
            require(np.isfinite(res) and abs(res)<max(.01,1e-9*(abs(storage)+np.abs(e).sum()+delivered)),'Interval energy conservation failed')
            T=new; heat+=delivered; zoneheat+=q*seconds; loss+=e; peak=max(peak,float(q.sum())); throughput+=delivered+gain_J+np.abs(e).sum(); max_res=max(max_res,abs(res)); max_def=max(max_def,float(np.max(target-T[:n]))); monthly[CAL[i].month-1]+=np.r_[delivered,gain_J,e]; exceed+=float(vol@np.maximum(T[:n]-26.,0)/vol.sum())
        cycle_error=float(np.max(np.abs(T-initial)))
        if cycle_error<1e-3: break
    require(cycle_error<1e-3,'Repeated-year warmup did not converge'); require(max_def<1e-7,'Ideal heating endpoint target violated')
    stored=float(C@(T-initial)); residual=stored+loss.sum()-heat-gain_J*8760; require(abs(residual)<max(.05,1e-9*throughput),'Annual conservation failed')
    return dict(heating_kWh=heat/3.6e6,internal_gains_kWh=gain_J*8760/3.6e6,volume_weighted_endpoint_exceedance_26C_Kh=exceed,peak_interval_W=peak,net_heat_out_kWh=dict(zip(['fabric','ground_proxy','ventilation'],(loss/3.6e6).tolist())),storage_change_kWh=stored/3.6e6,annual_energy_residual_J=residual,max_interval_residual_J=max_res,max_endpoint_deficit_K=max_def,warmup_cycles_including_reported_year=cycle,max_year_end_start_difference_K=cycle_error,monthly=[dict(month=i+1,**dict(zip(['heating_kWh','internal_gains_kWh','fabric_net_out_kWh','ground_proxy_net_out_kWh','ventilation_net_out_kWh'],(row/3.6e6).tolist()))) for i,row in enumerate(monthly)])

def tests():
    h=['LOCATION,Test,Test,DEU,Synthetic,000000,49,8,1,100']+['X']*6+['DATA PERIODS,1,1,Data,Monday,1/1,12/31']; rows=[','.join(map(str,[2001,t.month,t.day,t.hour+1,60,'?',0]+[0]*28)) for t in CAL]; data=('\n'.join(h+rows)+'\n').encode(); T,_=parse_epw(data); require(len(T)==8760 and np.all(T==0),'Full calendar parse')
    for bad in [data.replace(b'2001,1,1,1,60,?,0,',b'2001,1,1,1,60,?,99.9,',1),data.replace(b'2001,1,1,1,60,',b'2001,1,1,2,60,',1),b'\n'.join(data.splitlines()[:-1])]:
        try: parse_epw(bad)
        except ValueError: pass
        else: raise ValueError('Malformed weather accepted')
    zero=data.replace(b',60,?,',b',0,?,'); T,meta=parse_epw(zero); require(len(T)==8760 and meta['minute_convention']==0,'Zero minute test')
    try: parse_epw(zero.replace(b',0,?,',b',60,?,',1))
    except ValueError: pass
    else: raise ValueError('Mixed minute convention accepted')
    return 6

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('bim','transmission','materials','weather','baseline','output'): p.add_argument(k)
    p.add_argument('--synthetic-test',action='store_true'); a=p.parse_args()
    bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]); require(sha(a.bim)==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch'); require(bim['sha256']==mat['source_ifc_sha256'],'Source mismatch')
    hashes={k:sha(getattr(a,k)) for k in ('bim','transmission','materials')}; baseline=read(a.baseline); require(baseline['input_sha256']==hashes,'Baseline input hash mismatch')
    nt=tests(); model=coupled(bim,tr,mat,'lightweight_cast',16,'matched_U'); ids=model[0]
    spaces={e['global_id']:e for e in bim['elements'] if e['ifc_class']=='IfcSpace'}
    area=np.array([spaces[g]['properties_raw']['BaseQuantities']['NetFloorArea'] for g in ids],float); require(np.all(np.isfinite(area)) and np.all(area>0),'Invalid area')
    if a.synthetic_test: weather=np.zeros(8760); meta={'source':'synthetic constant zero C'}; require(baseline['status']=='synthetic_regression','Wrong baseline')
    else:
        weather,meta=load_weather(a.weather); require(meta['station']=='107270','Wrong weather station'); require(meta['epw_sha256']==baseline['weather']['epw_sha256'],'Baseline weather mismatch'); meta['expected_download_source']=SOURCE
    result=dict(status='synthetic_regression' if a.synthetic_test else 'civilian_annual_internal_gains_sensitivity_not_validated_demand',input_sha256=hashes,baseline_sha256=sha(a.baseline),weather=meta,net_floor_area_m2=float(area.sum()),parser_tests=nt,assumptions=dict(model='matched_U/lightweight_cast/N16',ach=.6,ground_C=10,gain_W_m2=[0,2,4],gain_schedule='constant every hour; sensible convective to zone air',controller='unlimited endpoint heating, no cooling',exceedance='volume-weighted positive endpoint temperature above 26 C times one hour; not comfort compliance',omissions='solar, radiant gain split, actual occupancy, heat recovery, thermal bridges, unresolved boundaries, humidity, ground dynamics; no electricity or fuel prediction'),cases={})
    print(f'BIM floor area: {area.sum():.6f} m2 | parser tests: {nt}',flush=True)
    for night in (False,True):
        strategy='night_setback_17' if night else 'constant_20'
        for intensity in (0.,2.,4.):
            v=annual(model,weather,area*intensity,night); key=f'{strategy}/{intensity:g}W_m2'; result['cases'][key]=v
            if intensity==0:
                err=abs(v['heating_kWh']-baseline['cases'][strategy]['heating_kWh']); require(err<1e-5,'Zero gains annual regression failed'); v['zero_gains_baseline_error_kWh']=err
            else:
                saving=result['cases'][f'{strategy}/0W_m2']['heating_kWh']-v['heating_kWh']; require(-1e-5<=saving<=v['internal_gains_kWh']+1e-5,'Heating reduction outside gain bounds'); v['heating_reduction_kWh']=saving
                if a.synthetic_test and not night: require(abs(saving-v['internal_gains_kWh'])<1e-5,'Constant hold analytical gain offset failed')
            print(f'{key}: heat={v["heating_kWh"]:.3f} kWh | gains={v["internal_gains_kWh"]:.3f} kWh | peak={v["peak_interval_W"]:.2f} W | >26C endpoint Kh={v["volume_weighted_endpoint_exceedance_26C_Kh"]:.3f} | residual={v["annual_energy_residual_J"]:.3e} J',flush=True)
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8');print('Saved:',out)
if __name__=='__main__': main()
