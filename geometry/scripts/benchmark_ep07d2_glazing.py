#!/usr/bin/env python3
"""EP07-D2: interval glazing optics and controlled blind thermal sensitivity."""
import argparse,csv,datetime as dt,hashlib,json,math,pathlib

FACES='nesw'; KEYS=('solar_transmission','solar_reflectance_front','outer_absorptance','inner_absorptance','SHGC')
PHASES=(('initialization',48),('constant_30',168),('ROLBS',360),('reinitialization',144),('free_float_to_logged_end',168),('post_logged_end',96))
ARCHIVE='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
STATUS='PASS_glazing_optics_and_controlled_blind_thermal_diagnostics_not_building_validation'
def require(x,msg):
    if not x: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p): return json.loads(p.read_text(encoding='utf-8'))
def close(a,b,t=1e-8): return abs(a-b)<=t
def interp(opt,angle):
    require(math.isfinite(angle) and 0<=angle<=90,'Invalid AOI')
    i=min(8,int(angle//10)); w=(angle-i*10)/10
    return tuple(opt[k][i]*(1-w)+opt[k][i+1]*w for k in KEYS)
def diffuse(opt,n=900):
    # Exact angular bin weights for isotropic hemispherical radiance incident on a plane.
    # The upper and lower halves of a vertical plane's hemisphere give identical angular weights.
    accum=[0.]*5
    for i in range(n):
        a=i*90/n;b=(i+1)*90/n;w=math.sin(math.radians(b))**2-math.sin(math.radians(a))**2
        for j,v in enumerate(interp(opt,(a+b)/2)): accum[j]+=w*v
    return tuple(accum)
def components(r,f,path):
    beam=float(r[f'{f}_iso_beam_W_m2']); ground=float(r[f'{f}_iso_ground_W_m2']); ai=float(r['hay_anisotropy_index']); up=float(r['mean_positive_cos_zenith']); mu=float(r[f'{f}_mean_positive_projection']); dhi=float(r['dhi_used_W_m2'])
    circum=dhi*ai*mu/up if ai else 0.; sky=dhi*(1-ai)/2
    raw=[beam,circum,sky,ground]; total=math.fsum(raw)
    require(all(math.isfinite(x) and x>=0 for x in raw),'Invalid irradiance components')
    require(close(total,float(r[f'{f}_hay_total_W_m2']),1e-7),'D1 Hay closure failure')
    measured=float(r[f'vertical_{f}_W_m2']); require(math.isfinite(measured),'Nonfinite measured irradiance')
    if path=='hay': return raw,False,0.
    target=max(0.,measured)
    if total>0: return [x*target/total for x in raw],False,target-measured
    return [0.,0.,target,0.],target>0,target-measured

def optical(components_,angle,opt,diff,closed,alpha=.32,open_fraction=0.):
    require(0<=open_fraction<=1 and 0<=alpha<=1,'Invalid blind assumption')
    direct,circum,sky,ground=components_; directional=direct+circum; isotropic=sky+ground
    require(directional==0 or angle is not None,'Missing beam angle')
    p=interp(opt,angle) if angle is not None else (0.,)*5
    incident=directional+isotropic; exposed=open_fraction if closed else 1.
    t,r,a1,a2,g=[exposed*(directional*x+isotropic*y) for x,y in zip(p,diff)]
    blind_abs=(1-exposed)*incident*alpha; blind_ref=(1-exposed)*incident*(1-alpha)
    residual=incident-math.fsum([t,r,a1,a2,blind_abs,blind_ref]); secondary=g-t
    require(all(math.isfinite(x) and x>=-1e-9 for x in [t,r,a1,a2,blind_abs,blind_ref,secondary]),'Negative optical component')
    require(abs(residual)<=.001000001*incident+1e-8,'Directional-table rounding residual excessive')
    return dict(incident=incident,transmitted=t,glass_reflected=r,outer_absorbed=a1,inner_absorbed=a2,blind_absorbed=blind_abs,blind_reflected=blind_ref,table_residual=residual,unshaded_path_SHGC_gain=g,unshaded_path_SHGC_secondary=secondary)

def thermal(tout,tin,outer_abs,inner_abs,blind_abs,closed,hout=25.,hin=7.7,hcavity=5.,U=1.1):
    # Steady 1-D center-glass *diagnostic*; coefficients are hypothetical except U.
    # Node order exterior to interior. Center-pane resistance includes effective gap and half-pane terms.
    require(min(hout,hin,hcavity,U)>0,'Nonpositive thermal coefficient')
    rmid=1/U-1/hout-1/hin; require(rmid>0,'Impossible reference U')
    r=[1/hout,1/hcavity,rmid,1/hin] if closed else [1/hout,rmid,1/hin]
    q=[blind_abs,outer_abs,inner_abs] if closed else [outer_abs,inner_abs]
    require(closed or blind_abs==0,'Open blind cannot absorb')
    # heat flux positive toward room; q_j increases outgoing flux by source q_j.
    cumulative=[0.]
    for x in q: cumulative.append(cumulative[-1]+x)
    f0=(tout-tin-math.fsum(a*b for a,b in zip(r,cumulative)))/math.fsum(r)
    flux=[f0+x for x in cumulative]; temp=tout; nodes=[]
    for j in range(len(q)): temp-=r[j]*flux[j];nodes.append(temp)
    require(close(temp-r[-1]*flux[-1],tin),'Thermal endpoint closure')
    residual=math.fsum(q)+flux[0]-flux[-1]
    require(abs(residual)<1e-8,'Thermal balance failure')
    return {'room_flux_W_m2':flux[-1],'outside_flux_into_system_W_m2':flux[0],'node_temperatures_C':nodes,'balance_W_m2':residual,'U_dark_W_m2K':1/math.fsum(r)}

def tests(opt,diff):
    z=optical([100,0,0,0],0,opt,diff,False);require(close(z['transmitted'],100*opt['solar_transmission'][0]),'Normal incidence')
    z=optical([100,0,0,0],90,opt,diff,False);require(close(z['glass_reflected'],100) and z['transmitted']==0,'Grazing incidence')
    z=optical([0,0,100,0],None,opt,diff,False);require(close(z['transmitted'],100*diff[0]),'Diffuse')
    z=optical([100,0,0,0],0,opt,diff,True);require(z['transmitted']==0 and close(z['blind_absorbed'],32) and close(z['blind_reflected'],68),'Opaque blind')
    z=optical([100,0,0,0],0,opt,diff,True,open_fraction=1);require(close(z['transmitted'],100*opt['solar_transmission'][0]),'Fully exposed limit')
    z=optical([100,0,0,0],0,opt,diff,True,open_fraction=.05);require(close(z['transmitted'],5*opt['solar_transmission'][0]) and close(z['blind_absorbed'],30.4),'Partial opening')
    a=thermal(0,20,0,0,0,False);require(close(a['room_flux_W_m2'],-22),'Open dark U')
    b=thermal(0,20,0,0,0,True);require(close(b['room_flux_W_m2'],-20/(1/1.1+.2)),'Closed dark U')
    for closed in (False,True):
        a=thermal(20,20,0,0,100 if closed else 0,closed); require(0<=a['room_flux_W_m2']<=100,'Solar heat direction')
        b=thermal(0,20,20,30,10 if closed else 0,closed);c=thermal(0,20,0,0,0,closed);d=thermal(20,20,20,30,10 if closed else 0,closed);require(close(b['room_flux_W_m2'],c['room_flux_W_m2']+d['room_flux_W_m2']),'Thermal superposition')
        # Independent current-divider expression for sources at each node.
        rl=[.04, .2, 1/1.1-.04-1/7.7] if closed else [.04,1/1.1-.04-1/7.7]
        q=[10,20,30] if closed else [20,30]; rt=math.fsum(rl)+1/7.7
        expected=math.fsum(v*math.fsum(rl[:j+1])/rt for j,v in enumerate(q))
        require(close(d['room_flux_W_m2'],expected),'Independent thermal current divider')
    return 11

def run(construction,solar,out):
    c=load(construction);m=load(solar/'manifest.json');require(c['status']=='PASS_construction_register_consistency_not_solver_ready' and c['source']['archive_sha256']==ARCHIVE,'Unexpected construction status or archive');require(m['status']=='PASS_solar_geometry_and_transposition_diagnostics_not_building_validation' and m['source_archive_sha256']==ARCHIVE,'Unexpected solar manifest')
    w=c['windows']; opts=w['optics']; windows=w['assemblies'];alpha=w['blind_measured_absorptance'];require(len(windows)==7 and close(sum(x['glass_area_m2'] for x in windows),12.4) and close(alpha,.32),'Window inventory mismatch')
    require(w['optical_angle_axis']==list(range(0,91,10))+['hemispherical'],'Unexpected angle axis')
    report={'status':STATUS,'source_doi':'10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228','source_license':'CC BY 4.0','construction_sha256':sha(construction),'solar_manifest_sha256':sha(solar/'manifest.json'),'assumptions':{'diffuse':'isotropic angular quadrature of directional data, same sky/ground angular distribution on vertical surfaces; published hemispherical deficits retained in diagnostics','beam':'D1 beam-weighted effective AOI also used for circumsolar; not exact subinterval optical integration','measured':'nonnegative measured totals apportioned by reconstructed Hay component ratios, fallback to diffuse when model zero; no addition of measured plus model','blind':'opaque closed (alpha=.32); separate 5% effective open-area sensitivity, no multiple reflections; not a measured optical transmission','schedule':'Table 5 + Table 8; post logged end extrapolated, exploratory','thermal':'steady center-glass illustrative network, U=1.1, h_out=25, h_in=7.7, h_cavity varied 2/5/10 W/m2K, no frame, gap airflow, thermal mass or explicit longwave; SHGC diagnostic alternative only'},'optics':{},'resolutions':{},'thermal_sensitivity':[]}
    diff={}
    for spectrum,opt in opts.items():
        for k in KEYS: require(len(opt[k])==11 and all(0<=x<=1 for x in opt[k]),'Invalid optical table')
        diff[spectrum]=diffuse(opt); fine=diffuse(opt,1800);delta=max(abs(x-y) for x,y in zip(diff[spectrum],fine));require(delta<1e-6,'Diffuse quadrature refinement')
        report['optics'][spectrum]={'integrated':dict(zip(KEYS,diff[spectrum])),'published':{k:opt[k][-1] for k in KEYS},'integrated_signed_residual':1-sum(diff[spectrum][:4]),'published_signed_residual':1-sum(opt[k][-1] for k in KEYS[:4]),'refinement_max':delta,'synthetic_groups':tests(opt,diff[spectrum])}
    for h in (2.,5.,10.):
        for closed in (False,True):
            o=optical([500,0,0,0],0,opts['NFRC'],diff['NFRC'],closed)
            result=thermal(0,20,o['outer_absorbed'],o['inner_absorbed'],o['blind_absorbed'],closed,hcavity=h)
            dark=thermal(0,20,0,0,0,closed,hcavity=h)
            result.update(closed=closed,h_cavity=h,transmitted_W_m2=o['transmitted'],solar_induced_room_flux_W_m2=result['room_flux_W_m2']-dark['room_flux_W_m2'],total_solar_gain_W_m2=o['transmitted']+result['room_flux_W_m2']-dark['room_flux_W_m2']);report['thermal_sensitivity'].append(result)
    out.mkdir(parents=True,exist_ok=True)
    for minutes in (10,60):
        path=solar/f'solar_{minutes}min.csv';require(sha(path)==m['resolutions'][str(minutes)]['file_sha256'],'Solar file hash mismatch')
        with path.open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f))
        require(len(rows)==984*60//minutes,'Solar row count')
        phases=[p for p,h in PHASES for _ in range(h*60//minutes)];start=dt.datetime.fromisoformat('2013-08-21T00:00:00+01:00'); step=dt.timedelta(minutes=minutes)
        stats={};fallback=0;fallback_energy=0.;clipping=0.;max_residual=0.;max_closure=0.;dest=out/f'glazing_{minutes}min.csv'
        with dest.open('w',encoding='utf-8',newline='') as f:
            writer=None
            for i,r in enumerate(rows):
                require(r['phase']==phases[i] and dt.datetime.fromisoformat(r['interval_start'])==start+i*step and dt.datetime.fromisoformat(r['interval_end'])==start+(i+1)*step and int(r['dt_s'])==minutes*60,'Solar time grid mismatch')
                face_data={}
                for face in FACES:
                    for pathway in ('measured','hay'):
                        v,flag,adj=components(r,face,pathway);face_data[face,pathway]=v;fallback+=int(flag);fallback_energy+=sum(v)*minutes/60000 if flag else 0.;clipping+=adj*minutes/60000
                for house in ('N2','O5'):
                    for spectrum,opt in opts.items():
                        for pathway in ('measured','hay'):
                            for opening in (0.,.05):
                                for idx,win in enumerate(windows):
                                    face=win['facade'].lower(); closed=face=='s' and (house=='N2' or r['phase'] in ('initialization','reinitialization')); angle=float(r[f'{face}_beam_weighted_aoi_deg']) if r[f'{face}_beam_weighted_aoi_deg'] else None
                                    powers=optical(face_data[face,pathway],angle,opt,diff[spectrum],closed,alpha,opening);area=win['glass_area_m2'];powers={k:v*area for k,v in powers.items()}
                                    closure=powers['incident']-math.fsum(powers[k] for k in ('transmitted','glass_reflected','outer_absorbed','inner_absorbed','blind_absorbed','blind_reflected','table_residual'));max_closure=max(max_closure,abs(closure));max_residual=max(max_residual,abs(powers['table_residual']))
                                    key=f'{house}/{spectrum}/{pathway}/opening_{opening:g}'; group=stats.setdefault(key,{'all':{},'phases':{},'south':{}})
                                    for target in (group['all'],group['phases'].setdefault(r['phase'],{}),*([group['south']] if face=='s' else [])):
                                        for k,v in powers.items():target[k]=target.get(k,0.)+v*minutes/60000
                                    # Only primary replay detailed outputs; sensitivities aggregated to keep files manageable.
                                    if spectrum=='NFRC' and pathway=='measured' and opening==0:
                                        record={'interval_start':r['interval_start'],'interval_end':r['interval_end'],'dt_s':r['dt_s'],'phase':r['phase'],'house':house,'window_id':idx+1,'room':win['room'],'facade':face.upper(),'glass_area_m2':area,'closed_blind':int(closed),'exploratory_post_end':int(r['phase']=='post_logged_end'),**{k+'_W':v for k,v in powers.items()}}
                                        if writer is None:writer=csv.DictWriter(f,fieldnames=list(record),lineterminator='\n');writer.writeheader()
                                        writer.writerow(record)
        require(max_closure<1e-8,'Optical closure failure')
        report['resolutions'][str(minutes)]={'source_rows':len(rows),'output_rows':len(rows)*14,'file_sha256':sha(dest),'measured_diffuse_fallback_face_intervals':fallback,'measured_diffuse_fallback_kWh_m2_sum_faces':fallback_energy,'measured_negative_clip_kWh_m2_sum_faces':clipping,'max_signed_table_residual_abs_W':max_residual,'max_explicit_closure_W':max_closure,'energy_kWh':stats}
        print(f'{minutes} min: {len(rows)} intervals; fallback {fallback}; closure {max_closure:.3e} W')
        for house in ('N2','O5'):
            g=stats[f'{house}/NFRC/measured/opening_0'];print(f'{house}: glass incident {g["all"]["incident"]:.3f}; transmitted {g["all"]["transmitted"]:.3f}; blind absorbed {g["all"]["blind_absorbed"]:.3f}; south transmitted {g["south"]["transmitted"]:.3f} kWh')
    (out/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(STATUS);return report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--construction',type=pathlib.Path,required=True);p.add_argument('--solar',type=pathlib.Path,required=True);p.add_argument('--output-dir',type=pathlib.Path,required=True);a=p.parse_args();run(a.construction,a.solar,a.output_dir)
if __name__=='__main__':main()
