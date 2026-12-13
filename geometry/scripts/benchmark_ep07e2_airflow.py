#!/usr/bin/env python3
"""Conservative directed airflow and duct diagnostics; not empirical building validation."""
import argparse, csv, hashlib, json, math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.linalg import expm

ROOMS=('kitchen','lobby','living','bedroom','corridor','bath','child')
IDX={r:i for i,r in enumerate(ROOMS)}
RHO=1.2; CP=1005.; RCP=RHO*CP; GRAV=9.81
OPEN=(('living','corridor'),('corridor','bath'),('corridor','child'))
ARCHIVE='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
STATUS='PASS_conservative_airflow_and_duct_diagnostics_not_building_validation'
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def finite(*v): return all(math.isfinite(x) for x in v)

def mechanical(supply,exhaust,policy='makeup_living'):
    """Volumetric flows in m3/h. Exterior endpoints denote reservoirs."""
    require(finite(supply,exhaust) and min(supply,exhaust)>=0,'Invalid measured flow')
    require(policy in ('makeup_living','scale_exhaust'),'Unknown policy')
    e=exhaust if policy=='makeup_living' else supply
    d=e-supply
    edges=[('supply','living',supply),('living','corridor',e),('corridor','bath',e/2),('corridor','child',e/2),('bath','outdoor',e/2),('child','outdoor',e/2)]
    if d>0: edges.append(('outdoor','living',d))
    if d<0: edges.append(('living','outdoor',-d))
    return edges

def balance(edges):
    q=np.zeros(7)
    for i,j,v in edges:
        require(math.isfinite(v) and v>=0,'Invalid edge flow')
        if i in IDX: q[IDX[i]]-=v
        if j in IDX: q[IDX[j]]+=v
    return q

def doorway(ti,tj,width,height,cd=.65):
    """Each direction, m3/h, neutral plane at mid-height, Boussinesq approximation."""
    require(finite(ti,tj,width,height,cd) and min(ti,tj)>-273.15 and width>0 and height>0 and 0<=cd<=1,'Invalid doorway input')
    return 3600*cd*width*height**1.5/3*math.sqrt(GRAV*abs(ti-tj)/((ti+tj)/2+273.15))

def exchange_edges(T,dimensions,cd):
    out=[]
    for i,j in OPEN:
        w,h=dimensions[(i,j)]; v=doorway(T[IDX[i]],T[IDX[j]],w,h,cd)
        out.extend(((i,j,v),(j,i,v)))
    return out

def energy(T,edges,supply_T,outdoor_T):
    """Conservative sensible enthalpy flux relative to 0 C, in W."""
    q=np.zeros(7); external=0.
    for i,j,v in edges:
        ti=T[IDX[i]] if i in IDX else supply_T if i=='supply' else outdoor_T
        p=RCP*v/3600*ti
        if i in IDX: q[IDX[i]]-=p
        else: external+=p
        if j in IDX: q[IDX[j]]+=p
        else: external-=p
    return q,external

def duct_stage(tin,troom,flow,ua):
    require(finite(tin,troom,flow,ua) and flow>=0 and ua>=0,'Invalid duct input')
    if flow==0: return tin,0.
    cap=RCP*flow/3600
    dq=cap*(troom-tin)*(-math.expm1(-ua/cap))
    return tin+dq/cap,-dq # heat to surrounding room, not air in duct

def duct(raw,cellar,kitchen,flow,ua_cellar,ua_kitchen):
    t1,qc=duct_stage(raw,cellar,flow,ua_cellar); t2,qk=duct_stage(t1,kitchen,flow,ua_kitchen)
    return t2,qc,qk

def dims_and_volumes(g):
    require(g['status']=='PASS_drawing_geometry_consistency_not_solver_ready' and g['source']['archive_sha256']==ARCHIVE,'Geometry provenance mismatch')
    require(set(g['rooms'])==set(ROOMS),'Unexpected room inventory')
    vol=np.array([g['rooms'][r]['air_volume_candidate_m3'] for r in ROOMS]); require(np.all(np.isfinite(vol)) and np.all(vol>0),'Invalid volumes')
    openings={tuple(p['rooms']):p['nominal_plan_opening_m2'] for p in g['partitions'] if p['opening_kind']=='open_doorway'}
    require(set(openings)==set(OPEN),'Unexpected open-door topology')
    require(sum(p['opening_kind']=='sealed_door' for p in g['partitions'])==3,'Unexpected sealed-door inventory')
    h=1.95; return {k:(a/h,h) for k,a in openings.items()},vol

def checks(dim,vol):
    tests={}; T=np.array([21.,22.,24.,23.,20.,18.,19.]); C=RCP*vol
    for s,e in ((120,120),(118,120),(122,120),(0,0),(0,120),(120,0)):
        for p in ('makeup_living','scale_exhaust'):
            edges=mechanical(s,e,p); require(np.max(np.abs(balance(edges)))<1e-10,'Flow closure failure')
            q,b=energy(T,edges,15.,10.); require(abs(q.sum()-b)<1e-9,'Energy closure failure')
            q,b=energy(np.full(7,20.),edges,20.,20.); require(np.max(abs(q))<1e-9,'Isothermal flow failure')
    tests['mechanical_mass_enthalpy_isothermal']=True
    w,h=dim[OPEN[0]]; ti,tj=25.,20.
    v=doorway(ti,tj,w,h)
    ref=3600*.65*w*quad(lambda z:math.sqrt(2*GRAV*abs(ti-tj)/((ti+tj)/2+273.15)*z),0,h/2,epsabs=1e-12)[0]
    require(abs(v-ref)<1e-8 and v==doorway(tj,ti,w,h) and doorway(ti,ti,w,h)==0,'Door analytical comparison failed')
    ed=exchange_edges(T,dim,.65); q,b=energy(T,ed,0.,0.); require(np.max(abs(balance(ed)))<1e-10 and abs(q.sum())<1e-9 and b==0,'Door energy closure failure')
    require(np.dot(T,q)<=0,'Door exchange violates dissipative limit'); tests['doorway_quadrature_symmetry_dissipation']=True
    for f in (0.,10.,120.):
        for ua in (0.,5.,20.):
            t,qc,qk=duct(10.,15.,25.,f,ua,ua)
            require(abs(RCP*f/3600*(t-10)+qc+qk)<1e-9,'Duct conservation failure')
            require(10<=t<=25,'Duct temperature outside physical bounds')
    tests['duct_zero_flow_zero_ua_energy']=True
    for args in ((-1,120),(120,float('nan'))):
        try: mechanical(*args)
        except ValueError: pass
        else: raise ValueError('Invalid flow accepted')
    tests['invalid_flow_rejection']=True
    # Linear air-only reference with no buoyancy, constant boundary and heater.
    edges=mechanical(120,120); heat=np.array([0,0,500,0,0,0,0.]); b=energy(np.zeros(7),edges,15,10)[0]+heat
    M=np.column_stack([(energy(np.eye(7)[i],edges,15,10)[0]+heat-b)/C for i in range(7)])
    aug=np.zeros((8,8)); aug[:7,:7]=M; aug[:7,7]=b/C
    initial=np.full(7,20.); duration=3600.
    exact=(expm(aug*duration)@np.r_[initial,1])[:7]
    sol=solve_ivp(lambda t,y:(energy(y,edges,15,10)[0]+heat)/C,(0,duration),initial,method='Radau',rtol=1e-10,atol=1e-11)
    err=float(max(abs(exact-sol.y[:,-1]))); require(sol.success and err<1e-7,'Matrix exponential reference failed')
    tests['matrix_exponential_max_K']=err
    return tests

def controlled(dim,vol,cd,method):
    C=RCP*vol; y=np.r_[np.full(7,20.),0.]; endpoints=[]; max_balance=0.
    # Artificial air-only benchmark; no fabric, leakage or solar.
    for h,s,e,raw,cellar,outdoor,heat_W in ((1,118,120,15,17,10,500),(1,122,120,12,16,8,0),(1,120,120,18,18,12,300)):
        ed=mechanical(s,e); heater=np.zeros(7); heater[IDX['living']]=heat_W
        def rhs(t,state):
            T=state[:7]; ts,qc,qk=duct(raw,cellar,T[IDX['kitchen']],s,1.,6.)
            q,b=energy(T,ed+exchange_edges(T,dim,cd),ts,outdoor); q[IDX['kitchen']]+=qk; q+=heater
            # Raw supply plus cellar heat to duct, exterior exhaust/makeup, heater.
            _,braw=energy(T,ed,raw,outdoor); external=braw-qc+heat_W
            require(abs(q.sum()-external)<1e-8,'Instantaneous coupled energy imbalance')
            return np.r_[q/C,external]
        sol=solve_ivp(rhs,(0,h*3600),y,method=method,rtol=2e-10,atol=1e-9,max_step=60.)
        require(sol.success,'Transient integration failed'); y=sol.y[:,-1]
        residual=float(abs(C@(y[:7]-20)-y[7])); max_balance=max(max_balance,residual)
        endpoints.append(y[:7].tolist())
    require(max_balance<1e-3,'Integrated energy balance failed')
    return {'endpoints_C':endpoints,'max_energy_residual_J':max_balance,'external_energy_J':float(y[7])}

def measured(prepared,dim,out):
    m=read(prepared/'manifest.json'); require(m['archive_sha256']==ARCHIVE and m['status']=='PASS_interval_inputs_and_targets_not_solver_ready','Prepared manifest provenance mismatch')
    stats={}; files={}
    for minutes in (10,60):
        wn=f'weather_{minutes}min.csv'; wp=prepared/wn
        require(sha(wp)==m['files'][wn]['sha256'],'Weather checksum mismatch')
        with wp.open(encoding='utf-8',newline='') as f: weather=list(csv.DictReader(f))
        for house in ('N2','O5'):
            name=f'{house}_inputs_{minutes}min.csv'; p=prepared/name
            require(sha(p)==m['files'][name]['sha256'],'Input checksum mismatch')
            with p.open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f))
            require(len(rows)==len(weather)==984*60//minutes,'Interval count mismatch')
            cols=['interval_start','interval_end','phase','outage_review','supply_m3_h','exhaust_m3_h','makeup_m3_h','exfil_m3_h','living_to_corridor_m3_h','corridor_to_bath_m3_h','corridor_to_child_m3_h','scale_exhaust_each_m3_h','supply_raw_C','supply_corrected_C','kitchen_replay_W','implied_cellar_to_duct_W']
            target=out/f'{house}_airflow_{minutes}min.csv'; makeup=[]; exfil=[]; inferred=[]; kitchen=[]; max_mass=0.
            with target.open('w',encoding='utf-8',newline='') as f:
                writer=csv.writer(f,lineterminator='\n'); writer.writerow(cols)
                for r,w in zip(rows,weather):
                    require(all(r[k]==w[k] for k in ('interval_start','interval_end','dt_s','phase')),'Weather alignment mismatch')
                    s,e,raw,corr,qk=(float(r[k]) for k in ('supply_m3_h','exhaust_m3_h','supply_raw_C','supply_corrected_C','duct_kitchen_signed_W'))
                    require(finite(s,e,raw,corr,qk),'Nonfinite boundary')
                    max_mass=max(max_mass,float(max(abs(balance(mechanical(s,e))))),float(max(abs(balance(mechanical(s,e,'scale_exhaust'))))))
                    a,b=max(0,e-s),max(0,s-e); qc=RCP*s/3600*(corr-raw)+qk # inferred gain from cellar to duct, not measured
                    makeup.append(a); exfil.append(b); inferred.append(qc); kitchen.append(qk)
                    writer.writerow([r[k] for k in cols[:4]]+[format(v,'.12g') for v in (s,e,a,b,e,e/2,e/2,s/2,raw,corr,qk,qc)])
            require(max_mass<1e-10,'Measured flow mass closure failed')
            dt=minutes/60
            stats[f'{house}_{minutes}min']={'intervals':len(rows),'makeup_m3':math.fsum(makeup)*dt,'exfil_m3':math.fsum(exfil)*dt,'max_makeup_m3_h':max(makeup),'max_exfil_m3_h':max(exfil),'max_flow_residual_m3_h':max_mass,'kitchen_replay_kWh':math.fsum(kitchen)*dt/1000,'implied_cellar_to_duct_kWh':math.fsum(inferred)*dt/1000}
            files[target.name]={'sha256':sha(target),'rows':len(rows)}
    return stats,files

def run(geometry,prepared,out):
    dim,vol=dims_and_volumes(read(geometry)); out.mkdir(parents=True,exist_ok=True)
    test=checks(dim,vol); scenarios={}
    for cd in (0.,.325,.65):
        a=controlled(dim,vol,cd,'DOP853'); b=controlled(dim,vol,cd,'Radau')
        delta=float(np.max(np.abs(np.array(a['endpoints_C'])-b['endpoints_C']))); require(delta<2e-5,'Temporal integration comparison failed')
        scenarios[str(cd)]={'DOP853':a,'Radau':b,'max_endpoint_delta_K':delta}
    stat,files=measured(prepared,dim,out)
    report={'status':STATUS,'source':{'archive_sha256':ARCHIVE,'doi':'10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228','attribution':'Paul Strachan and Ingo Heusler, Twin_House_1 modelling specification v6, sections 3.8 and 3.10; University of Strathclyde, CC BY 4.0 dataset; derived airflow diagnostics.','geometry_sha256':sha(geometry),'prepared_manifest_sha256':sha(prepared/'manifest.json')},'assumptions':{'rho_kg_m3':RHO,'cp_J_kgK':CP,'mechanical':'Supply living; equal exhaust bath and child; inferred transfer through corridor. Makeup/exfil allocated to living as explicit assumption. Alternative scales exhaust to supply. Neither estimates pressure or leakage.','door':'Plan opening dimensions; Boussinesq neutral-plane bidirectional exchange superposed on directed net flow, Cd sensitivity; not pressure-coupled. Sealed doors zero airflow.','duct':'Corrected replay or raw physical model, never both. UA cellar=1 and kitchen=6 W/K are hypothetical, not fitted. Duct zero flow ignores stagnant heat transfer. Implied cellar gain is algebraic diagnostic using assumed constant air properties.','transient':'Air-only artificial three-hour forcing, excludes fabric, solar, leakage, moisture. No empirical temperature scoring.'},'rooms':list(ROOMS),'volumes_m3':vol.tolist(),'opening_dimensions_m':{':'.join(k):v for k,v in dim.items()},'checks':test,'doorway_flow_each_direction_m3_h':{str(d):doorway(20+d,20,*dim[OPEN[0]]) for d in (0,.1,1,5,10)},'controlled':scenarios,'measured_diagnostics':stat,'files':files}
    (out/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for k,v in stat.items(): print(f"{k}: makeup {v['makeup_m3']:.3f}, exfil {v['exfil_m3']:.3f} m3; implied cellar gain {v['implied_cellar_to_duct_kWh']:.3f} kWh; mass residual {v['max_flow_residual_m3_h']:.3e} m3/h")
    for k,v in scenarios.items(): print(f"Cd={k}: final air C {np.round(v['DOP853']['endpoints_C'][-1],6).tolist()}; temporal delta {v['max_endpoint_delta_K']:.3e} K; energy residual {v['DOP853']['max_energy_residual_J']:.3e} J")
    print(STATUS)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--geometry',type=Path,required=True); p.add_argument('--prepared',type=Path,required=True); p.add_argument('--output-dir',type=Path,required=True); a=p.parse_args(); run(a.geometry,a.prepared,a.output_dir)
