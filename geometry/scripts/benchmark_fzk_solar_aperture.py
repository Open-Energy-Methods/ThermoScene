"""Civilian indoor effective solar aperture sensitivity; not validated demand."""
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
    gain=np.asarray(gain,float); require(gain.shape==(8760,n) and np.all(np.isfinite(gain)) and np.all(gain>=0),"Invalid sensible gains"); total_gain_J=float(seconds*gain.sum())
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
            g=gain[i]; gain_J=float(seconds*g.sum())
            target=17. if night and (CAL[i].hour<6 or CAL[i].hour>=22) else 20.
            free=P@T+F[:,:2]@np.array([to,ground])+F[:,2:]@g; q=ideal_load(free[:n],R,np.full(n,target)); inputs=np.r_[to,ground,q+g]; new=free+F[:,2:]@q
            e=Ji@T+Li@inputs-seconds*sinktot*np.array([to,ground,to]); delivered=seconds*q.sum(); storage=float(C@(new-T)); res=storage+e.sum()-delivered-gain_J
            require(np.isfinite(res) and abs(res)<max(.01,1e-9*(abs(storage)+np.abs(e).sum()+delivered)),'Interval energy conservation failed')
            T=new; heat+=delivered; zoneheat+=q*seconds; loss+=e; peak=max(peak,float(q.sum())); throughput+=delivered+gain_J+np.abs(e).sum(); max_res=max(max_res,abs(res)); max_def=max(max_def,float(np.max(target-T[:n]))); monthly[CAL[i].month-1]+=np.r_[delivered,gain_J,e]; exceed+=float(vol@np.maximum(T[:n]-26.,0)/vol.sum())
        cycle_error=float(np.max(np.abs(T-initial)))
        if cycle_error<1e-3: break
    require(cycle_error<1e-3,'Repeated-year warmup did not converge'); require(max_def<1e-7,'Ideal heating endpoint target violated')
    stored=float(C@(T-initial)); residual=stored+loss.sum()-heat-total_gain_J; require(abs(residual)<max(.05,1e-9*throughput),'Annual conservation failed')
    return dict(heating_kWh=heat/3.6e6,total_gains_kWh=total_gain_J/3.6e6,volume_weighted_endpoint_exceedance_26C_Kh=exceed,peak_interval_W=peak,net_heat_out_kWh=dict(zip(['fabric','ground_proxy','ventilation'],(loss/3.6e6).tolist())),storage_change_kWh=stored/3.6e6,annual_energy_residual_J=residual,max_interval_residual_J=max_res,max_endpoint_deficit_K=max_def,warmup_cycles_including_reported_year=cycle,max_year_end_start_difference_K=cycle_error,monthly=[dict(month=i+1,**dict(zip(['heating_kWh','total_gains_kWh','fabric_net_out_kWh','ground_proxy_net_out_kWh','ventilation_net_out_kWh'],(row/3.6e6).tolist()))) for i,row in enumerate(monthly)])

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

def radiation(data):
    rows=list(csv.reader(io.StringIO(data.decode('utf-8-sig'))))
    require(len(rows)==8768,'Expected complete hourly EPW')
    g=np.array([float(r[13]) for r in rows[8:]],float)
    require(np.all(np.isfinite(g)) and np.all((g>=0)&(g<9999)), 'Missing or invalid global horizontal radiation')
    return g

def solar_gains(ghi,area,aperture):
    ghi=np.asarray(ghi,float); area=np.asarray(area,float)
    require(ghi.shape==(8760,) and np.all(np.isfinite(ghi)) and np.all(ghi>=0),'Invalid irradiance')
    require(np.all(np.isfinite(area)) and np.all(area>0) and np.isfinite(aperture) and aperture>=0,'Invalid area or aperture')
    return ghi[:,None]*aperture*(area/area.sum())[None,:]

def gain_tests():
    g=np.zeros(8760); g[10]=500.; a=np.array([1.,3.]); q=solar_gains(g,a,4.)
    require(np.allclose(q[10],[500,1500]) and q.sum()==2000,'Aperture allocation and units')
    require(np.all(solar_gains(g,a,0)==0),'Zero aperture')
    try: solar_gains(g,a,-1)
    except ValueError: pass
    else: raise ValueError('Negative aperture accepted')
    data=('\n'.join(['X']*8+[','.join(map(str,[0]*13+[500]+[0]*21))]*8760)).encode()
    require(np.all(radiation(data)==500),'GHI field test')
    try: radiation(data.replace(b',500,',b',9999,',1))
    except ValueError: pass
    else: raise ValueError('Missing radiation accepted')
    return 5

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('bim','transmission','materials','weather','baseline','output'): p.add_argument(k)
    p.add_argument('--synthetic-test',action='store_true'); a=p.parse_args()
    bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]); hashes={k:sha(getattr(a,k)) for k in ('bim','transmission','materials')}
    require(hashes['bim']==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch')
    require(bim['sha256']==mat['source_ifc_sha256'],'Source mismatch')
    base=read(a.baseline); require(base['input_sha256']==hashes,'Baseline hash mismatch')
    nt=tests()+gain_tests(); model=coupled(bim,tr,mat,'lightweight_cast',16,'matched_U')
    spaces={e['global_id']:e for e in bim['elements'] if e['ifc_class']=='IfcSpace'}
    area=np.array([spaces[g]['properties_raw']['BaseQuantities']['NetFloorArea'] for g in model[0]],float)
    if a.synthetic_test:
        require(base['status']=='synthetic_regression','Wrong baseline'); weather=np.zeros(8760); ghi=np.array([200. if 8<=t.hour<16 else 0. for t in CAL]); meta={'source':'synthetic constant zero C and eight hours of 200 Wh/m2 per day'}
    else:
        weather,meta=load_weather(a.weather); require(meta['station']=='107270','Wrong weather station'); require(meta['epw_sha256']==base['weather']['epw_sha256'],'Weather hash mismatch')
        raw=Path(a.weather).read_bytes()
        if meta['epw_member'] is not None:
            with zipfile.ZipFile(io.BytesIO(raw)) as z: raw=z.read(meta['epw_member'])
        require(hashlib.sha256(raw).hexdigest()==meta['epw_sha256'],'Radiation source mismatch'); ghi=radiation(raw)
    result=dict(status='synthetic_regression' if a.synthetic_test else 'civilian_indoor_solar_gain_sensitivity_not_validated_demand',input_sha256=hashes,baseline_sha256=sha(a.baseline),weather=meta,tests=nt,annual_ghi_kWh_m2=float(ghi.sum()/1000),assumptions=dict(aperture_m2=[0,3,6],internal_gain_W_m2=2,allocation='floor-area shares; effective horizontal aperture is hypothetical, not actual glazing area',model='matched_U/lightweight_cast/N16, 0.6 ACH, 10 C ground, unlimited endpoint heating',omissions='orientation, glazing optics, shading, radiant storage of solar gains, cooling, exterior surface irradiation; all gains convective to indoor air'),cases={})
    print(f'Annual GHI: {ghi.sum()/1000:.3f} kWh/m2 | tests: {nt}',flush=True)
    for night in (False,True):
        strategy='night_setback_17' if night else 'constant_20'
        for aperture in (0.,3.,6.):
            solar=solar_gains(ghi,area,aperture); v=annual(model,weather,area[None,:]*2+solar,night); result['cases'][f'{strategy}/{aperture:g}m2']=v
            v['solar_gains_kWh']=float(solar.sum()/1000); v['internal_gains_kWh']=float(area.sum()*2*8760/1000)
            require(abs(v['solar_gains_kWh']-ghi.sum()*aperture/1000)<1e-8,'Solar energy input mismatch')
            require(abs(v['total_gains_kWh']-v['solar_gains_kWh']-v['internal_gains_kWh'])<1e-8,'Total gains mismatch')
            if aperture==0:
                err=abs(v['heating_kWh']-base['cases'][f'{strategy}/2W_m2']['heating_kWh']); require(err<1e-5,'Zero aperture regression failed'); v['baseline_error_kWh']=err
            else:
                saving=result['cases'][f'{strategy}/0m2']['heating_kWh']-v['heating_kWh']; require(-1e-5<=saving<=v['solar_gains_kWh']+1e-5,'Heating offset outside solar energy bounds'); v['heating_reduction_kWh']=saving
            print(f'{strategy}/{aperture:g}m2: heat={v["heating_kWh"]:.3f} kWh | solar={v["solar_gains_kWh"]:.3f} kWh | >26C endpoint Kh={v["volume_weighted_endpoint_exceedance_26C_Kh"]:.3f} | residual={v["annual_energy_residual_J"]:.3e} J',flush=True)
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8');print('Saved:',out)
if __name__=='__main__': main()
