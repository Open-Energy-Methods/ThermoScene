#!/usr/bin/env python3
"""EP07-D1: solar geometry and independent horizontal-to-vertical irradiance diagnostics."""
import argparse, calendar, csv, datetime as dt, hashlib, json, math, pathlib
from math import sin, cos, radians, degrees, atan2, asin, acos, pi

LAT=47.874; LON=11.728; ALBEDO=.23; DNI_CAP=1400.; TZ=dt.timezone(dt.timedelta(hours=1))
START=dt.datetime(2013,8,21,tzinfo=TZ); END=dt.datetime(2013,10,1,tzinfo=TZ)
ARCHIVE_SHA='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
FACES={'n':(0,1,0),'e':(1,0,0),'s':(0,-1,0),'w':(-1,0,0)}
PHASES=[('initialization',48),('constant_30',168),('ROLBS',360),('reinitialization',144),('free_float_to_logged_end',168),('post_logged_end',96)]
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def dot(a,b): return math.fsum(x*y for x,y in zip(a,b))
def clamp(x,a,b): return min(b,max(a,x))
def vector(t,lat=LAT,lon=LON):
    """NOAA fractional-year approximation; east/north/up, geometric, no refraction."""
    require(t.utcoffset() is not None,'Naive time')
    h=t.hour+t.minute/60+t.second/3600+t.microsecond/3.6e9
    g=2*pi/(366 if calendar.isleap(t.year) else 365)*(t.timetuple().tm_yday-1+(h-12)/24)
    eq=229.18*(.000075+.001868*cos(g)-.032077*sin(g)-.014615*cos(2*g)-.040849*sin(2*g))
    d=.006918-.399912*cos(g)+.070257*sin(g)-.006758*cos(2*g)+.000907*sin(2*g)-.002697*cos(3*g)+.00148*sin(3*g)
    H=radians((h*60+eq+4*lon-t.utcoffset().total_seconds()/60)/4-180)
    p=radians(lat)
    return (-cos(d)*sin(H),cos(p)*sin(d)-sin(p)*cos(d)*cos(H),sin(p)*sin(d)+cos(p)*cos(d)*cos(H))
def angles(v): return degrees(asin(clamp(v[2],-1,1))),degrees(atan2(v[0],v[1]))%360

def projection(a,b,step=60):
    duration=(b-a).total_seconds(); require(duration>0 and duration%step==0,'Invalid quadrature interval')
    # Integrate the positive projection of a piecewise-linear ENU vector.
    # Split each segment at horizon and face crossings, rather than counting a
    # whole sample as daylight or darkness. This removes dawn/dusk step jumps.
    n=int(duration/step); prev=vector(a); up=0.; sun_seconds=0.
    mu={f:0. for f in FACES}; angle_sum={f:0. for f in FACES}
    for i in range(1,n+1):
        cur=vector(a+dt.timedelta(seconds=i*step))
        u0,u1=prev[2],cur[2]
        if max(u0,u1)>0:
            lo=0. if u0>=0 else -u0/(u1-u0)
            hi=1. if u1>=0 else -u0/(u1-u0)
            span=hi-lo; sun_seconds+=span*step
            up+=span*step*(u0+(u1-u0)*(lo+hi)/2)
            for f,normal in FACES.items():
                x0=dot(prev,normal); x1=dot(cur,normal); slope=x1-x0
                l,h=lo,hi; xl=x0+slope*l; xh=x0+slope*h
                if max(xl,xh)<=0: continue
                if xl<0: l=-x0/slope
                if xh<0: h=-x0/slope
                x=x0+slope*(l+h)/2; weight=(h-l)*step*x
                mu[f]+=weight; angle_sum[f]+=weight*degrees(acos(clamp(x,-1,1)))
        prev=cur
    aoi={f:angle_sum[f]/mu[f] if mu[f]>0 else None for f in FACES}
    return up/duration,{f:mu[f]/duration for f in FACES},aoi,sun_seconds/duration

def components(ghi,dhi,up,mu,albedo=ALBEDO):
    require(0<=albedo<=1 and 0<=up<=1 and all(0<=x<=1 for x in mu.values()),'Invalid geometry or albedo')
    require(math.isfinite(ghi) and math.isfinite(dhi),'Nonfinite horizontal input')
    g=max(0,ghi); d=clamp(dhi,0,g); bh=g-d
    raw=bh/up if up>0 else None
    dni=min(DNI_CAP,raw) if raw is not None else 0.
    # Keep unresolved beam energy explicit; never relabel it diffuse to force closure.
    residual=bh-dni*up
    iso={f:{'beam':dni*x,'sky':d/2,'ground':albedo*g/2,'total':dni*x+d/2+albedo*g/2} for f,x in mu.items()}
    return {'ghi_used':g,'dhi_used':d,'dni':dni,'dni_uncapped':raw,'horizontal_residual':residual,'dhi_adjustment':d-dhi,'ghi_adjustment':g-ghi,'capped':raw is not None and raw>DNI_CAP,'no_sun_beam':up==0 and bh>0,'faces':iso}

def hay_faces(c,up,mu,t):
    # Hay-Davies diagnostic; avoid ill-conditioned circumsolar ratio below 5 degrees effective solar elevation.
    e0=1367*(1+.033*cos(2*pi*t.timetuple().tm_yday/365))
    ai=clamp(c['dni']/e0,0,1) if up>=sin(radians(5)) else 0.
    return {f: c['faces'][f]['beam']+c['dhi_used']*((1-ai)/2+(ai*x/up if ai else 0))+c['faces'][f]['ground'] for f,x in mu.items()},ai

def close(a,b,tol=1e-10): return abs(a-b)<=tol

def selftest():
    zero={f:0. for f in FACES}; south={**zero,'s':.8}
    c=components(500,100,.5,south)
    require(close(c['dni'],800) and close(c['faces']['s']['total'],747.5) and close(c['faces']['n']['total'],107.5),'Synthetic sunny test')
    c=components(200,200,.5,south); require(c['dni']==0 and all(close(v['total'],123) for v in c['faces'].values()),'Diffuse-only test')
    c=components(100,120,.5,south);require(c['dni']==0 and c['dhi_adjustment']==-20,'DHI mismatch test')
    c=components(100,10,0,zero); require(c['dni']==0 and c['horizontal_residual']==90,'Night residual test')
    c=components(100,10,.01,south); require(c['capped'] and close(c['horizontal_residual'],76),'Low-sun cap test')
    c=components(-1,-2,.1,south);require(c['ghi_used']==0 and c['dhi_used']==0,'Negative measurement test')
    for h in (6,9,12,15,18):
        t=dt.datetime(2013,9,10,h,tzinfo=TZ);v=vector(t);require(close(dot(v,v),1),'Unit vector test')
        if h!=12: require((v[0]>0)==(h<12),'East/west direction test')
    require(vector(dt.datetime(2013,9,10,12,tzinfo=TZ))[1]<0,'Noon south test')
    # Independently calculated synthetic projection from elevation and azimuth.
    elev,az=30,135; v=(cos(radians(elev))*sin(radians(az)),cos(radians(elev))*cos(radians(az)),sin(radians(elev)))
    require(close(dot(v,FACES['e']),math.sqrt(6)/4) and close(dot(v,FACES['s']),math.sqrt(6)/4),'ENU incidence test')
    return 9

def ephemeris_fixture_test():
    # Development references: Swiss Ephemeris Moshier, geocentric apparent RA/Dec,
    # geometric horizontal altitude, azimuth converted from south/west to north/east.
    fixtures=[('2013-08-21T06:30:00+01:00',11.199379883714,84.353383060137),('2013-08-21T12:30:00+01:00',53.977701898132,185.755517696775),('2013-08-21T18:30:00+01:00',6.487619143739,280.559974186999),('2013-08-31T06:30:00+01:00',9.122254905059,87.272930945477),('2013-08-31T12:30:00+01:00',50.452263913345,186.479767504596),('2013-08-31T18:30:00+01:00',3.430158293994,278.728003589193),('2013-09-10T18:30:00+01:00',.113262545227,276.857437610721),('2013-09-11T00:30:00+01:00',-37.356258524634,6.328622856300),('2013-09-11T06:30:00+01:00',6.723017232691,90.737879822192),('2013-09-30T06:30:00+01:00',2.372748936968,96.916786332812),('2013-09-30T12:30:00+01:00',38.820620812338,188.663120645118),('2013-09-30T18:30:00+01:00',-6.807854439899,272.971899800668)]
    errors=[]
    for t,el,az in fixtures:
        v=(cos(radians(el))*sin(radians(az)),cos(radians(el))*cos(radians(az)),sin(radians(el)))
        errors.append(degrees(acos(clamp(dot(v,vector(dt.datetime.fromisoformat(t))),-1,1))))
    require(max(errors)<.6,'Solar position regression exceeds 0.6 degree approximate-model tolerance')
    return {'fixtures':len(errors),'max_direction_error_deg':max(errors),'tolerance_deg':.6}

def read_weather(prepared,minutes,manifest):
    name=f'weather_{minutes}min.csv'; p=prepared/name
    require(sha(p)==manifest['files'][name]['sha256'],'Weather CSV hash differs from EP07-C manifest')
    with p.open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f))
    require(len(rows)==984*60//minutes and manifest['files'][name]['rows']==len(rows),'Incorrect row count')
    phases=[p for p,h in PHASES for _ in range(h*60//minutes)]
    for i,r in enumerate(rows):
        a=dt.datetime.fromisoformat(r['interval_start']);b=dt.datetime.fromisoformat(r['interval_end']); step=dt.timedelta(minutes=minutes)
        require(a.utcoffset()==TZ.utcoffset(None) and b.utcoffset()==TZ.utcoffset(None) and a==START+i*step and b==a+step and int(r['dt_s'])==minutes*60 and r['phase']==phases[i],'Time/phase grid mismatch')
        for k in ('ghi_W_m2','dhi_W_m2',*(f'vertical_{f}_W_m2' for f in FACES)): require(math.isfinite(float(r[k])),'Invalid measured irradiance')
    return rows

def metrics(rows,measured,model,minutes):
    a=[float(r[measured]) for r in rows]; b=[float(r[model]) for r in rows]; e=[y-x for x,y in zip(a,b)]; n=len(e); scale=minutes/60000
    return {'n':n,'measured_kWh_m2':math.fsum(a)*scale,'model_kWh_m2':math.fsum(b)*scale,'bias_W_m2':math.fsum(e)/n,'MAE_W_m2':math.fsum(map(abs,e))/n,'RMSE_W_m2':math.sqrt(math.fsum(x*x for x in e)/n),'relative_energy_bias_pct':100*math.fsum(e)/math.fsum(a) if math.fsum(a)>0 else None}

def run(prepared,out):
    m=json.loads((prepared/'manifest.json').read_text(encoding='utf-8'));require(m['archive_sha256']==ARCHIVE_SHA and m['status']=='PASS_interval_inputs_and_targets_not_solver_ready' and m['revision']=='EP07-C parser correction 1','Unexpected EP07-C manifest')
    out.mkdir(parents=True,exist_ok=True)
    report={'status':'PASS_solar_geometry_and_transposition_diagnostics_not_building_validation','source_doi':'10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228','source_license':'CC BY 4.0','source_archive_sha256':ARCHIVE_SHA,'EP07C_manifest_sha256':sha(prepared/'manifest.json'),'site':{'lat_deg':LAT,'lon_deg':LON,'elevation_m':680,'timezone':'+01:00 fixed','albedo':ALBEDO,'azimuth_convention':'clockwise from north; cardinal vertical surfaces'},'assumptions':{'position':'NOAA fractional year; geometric, no refraction','beam':'constant equivalent DNI during interval; geometric projection integrated with 60s piecewise-linear segments split at horizon and face crossings; no horizon obstructions','DNI_cap_W_m2':DNI_CAP,'horizontal':'nonnegative GHI; DHI clipped to [0,GHI]; unresolved horizontal beam residual explicit; retain diffuse even at night (twilight/sensor offsets not separated)','diffuse':'isotropic baseline; Hay-Davies sensitivity, circumsolar suppressed when mean positive horizontal projection < sin(5 deg)','measured_vertical':'unchanged; never used to fit either reconstruction; measured totals and model components are alternative pathways, not additive','albedo_sensitivity':[.17,.23,.45]},'checks':{'synthetic_check_groups':selftest(),'independent_ephemeris_fixtures':ephemeris_fixture_test()},'resolutions':{}}
    for minutes in (10,60):
        source=read_weather(prepared,minutes,m); rows=[]; closure=0.; refdelta=0.; max_norm=0.
        for r in source:
            a=dt.datetime.fromisoformat(r['interval_start']);b=dt.datetime.fromisoformat(r['interval_end']);mid=a+(b-a)/2
            v=vector(mid);el,az=angles(v);max_norm=max(max_norm,abs(dot(v,v)-1))
            up,mu,aoi,day=projection(a,b); up2,mu2,_,_=projection(a,b,30)
            g=float(r['ghi_W_m2']);d=float(r['dhi_W_m2']);c=components(g,d,up,mu);c2=components(g,d,up2,mu2);hay,ai=hay_faces(c,up,mu,mid)
            z={k:r[k] for k in ('interval_start','interval_end','dt_s','phase','ghi_W_m2','dhi_W_m2',*(f'vertical_{f}_W_m2' for f in FACES))}
            z.update({'mid_elevation_deg':el,'mid_azimuth_deg':az,'sunlit_fraction':day,'mean_positive_cos_zenith':up,'ghi_used_W_m2':c['ghi_used'],'dhi_used_W_m2':c['dhi_used'],'dni_equivalent_W_m2':c['dni'],'dni_uncapped_W_m2':c['dni_uncapped'],'ghi_adjustment_W_m2':c['ghi_adjustment'],'dhi_adjustment_W_m2':c['dhi_adjustment'],'unresolved_horizontal_beam_W_m2':c['horizontal_residual'],'dni_cap_flag':int(c['capped']),'no_sun_beam_flag':int(c['no_sun_beam']),'hay_anisotropy_index':ai})
            closure=max(closure,abs(c['ghi_used']-c['dhi_used']-c['dni']*up-c['horizontal_residual']))
            for f in FACES:
                x=c['faces'][f]; z.update({f'{f}_mean_positive_projection':mu[f],f'{f}_beam_weighted_aoi_deg':aoi[f],**{f'{f}_iso_{k}_W_m2':value for k,value in x.items()},f'{f}_hay_total_W_m2':hay[f]})
                closure=max(closure,abs(x['total']-x['beam']-x['sky']-x['ground']))
                refdelta=max(refdelta,abs(x['total']-c2['faces'][f]['total']))
                require(all(math.isfinite(y) and y>=-1e-10 for y in [*x.values(),hay[f]]),'Invalid projected irradiance')
            rows.append(z)
        require(closure<1e-9 and max_norm<1e-12,'Numerical closure failure')
        require(refdelta<.02,'Projection quadrature refinement exceeds 0.02 W/m2 for pinned dataset')
        path=out/f'solar_{minutes}min.csv'
        with path.open('w',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
        scale=minutes/60000; daylight=[r for r in rows if r['sunlit_fraction']>0]; core=[r for r in rows if r['phase']!='post_logged_end'];
        s={'rows':len(rows),'file_sha256':sha(path),'daylight_intervals':len(daylight),'DHI_above_GHI_count':sum(float(r['dhi_W_m2'])>float(r['ghi_W_m2']) for r in rows),'DHI_adjustment_kWh_m2':math.fsum(r['dhi_adjustment_W_m2'] for r in rows)*scale,'DNI_cap_count':sum(r['dni_cap_flag'] for r in rows),'no_sun_beam_count':sum(r['no_sun_beam_flag'] for r in rows),'unresolved_horizontal_beam_kWh_m2':math.fsum(r['unresolved_horizontal_beam_W_m2'] for r in rows)*scale,'horizontal_GHI_kWh_m2':math.fsum(float(r['ghi_W_m2']) for r in rows)*scale,'measured_night_GHI_kWh_m2':math.fsum(float(r['ghi_W_m2']) for r in rows if r['sunlit_fraction']==0)*scale,'max_energy_component_closure_W_m2':closure,'max_vector_norm_squared_error':max_norm,'max_iso_60s_vs_30s_projection_difference_W_m2':refdelta,'facades':{},'albedo_energy_delta_kWh_m2_per_vertical_face':{str(a):(a-ALBEDO)*math.fsum(r['ghi_used_W_m2'] for r in rows)*scale/2 for a in (.17,.45)}}
        for f in FACES:
            s['facades'][f]={model:{subset:metrics(rr,f'vertical_{f}_W_m2',f'{f}_{model}_total_W_m2',minutes) for subset,rr in [('all',rows),('daylight',daylight),('before_logged_end',core),*[(p,[r for r in rows if r['phase']==p]) for p,h in PHASES]]} for model in ('iso','hay')}
        report['resolutions'][str(minutes)]=s
        print(f'{minutes} min: {len(rows)} intervals; DHI>GHI {s["DHI_above_GHI_count"]}; capped {s["DNI_cap_count"]}; unresolved {s["unresolved_horizontal_beam_kWh_m2"]:.6f} kWh/m2; projection refinement max {refdelta:.4f} W/m2')
        for f in FACES:
            i=s['facades'][f]['iso']['all'];h=s['facades'][f]['hay']['all']; print(f'{f.upper()}: measured {i["measured_kWh_m2"]:.3f}, isotropic {i["model_kWh_m2"]:.3f}, Hay {h["model_kWh_m2"]:.3f} kWh/m2; RMSE {i["RMSE_W_m2"]:.3f}/{h["RMSE_W_m2"]:.3f} W/m2')
    (out/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(report['status']); return report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--output-dir',type=pathlib.Path,required=True);a=p.parse_args();run(a.prepared,a.output_dir)
if __name__=='__main__':main()
