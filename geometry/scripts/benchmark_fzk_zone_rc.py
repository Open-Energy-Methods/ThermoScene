"""Civilian building-energy numerical benchmark: seven well-mixed air nodes.
No fabric storage, airflow, solar gains, surface temperatures or HVAC control.
Usage: python benchmark_fzk_zone_rc.py BIM.json TRANSMISSION.json OUTPUT.json
Requires NumPy. Constant boundary conditions and prescribed heat inputs only.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

RHO, CP = 1.2, 1005.0  # illustrative constant air properties, not measured

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

def network(bim, benchmark):
    require(bim['sha256'] == benchmark['source_sha256'], 'Source mismatch')
    zones = {e['global_id']:e for e in bim['elements'] if e['ifc_class']=='IfcSpace'}
    ids = list(benchmark['zone_names'])
    require(set(ids)==set(zones) and len(ids)==7, 'Zone mismatch')
    names = [benchmark['zone_names'][g] for g in ids]
    volumes = np.array([zones[g]['properties_raw']['BaseQuantities']['NetVolume'] for g in ids],float)
    require(np.all(np.isfinite(volumes)) and np.all(volumes>0), 'Invalid volumes')
    ix = {g:i for i,g in enumerate(ids)}
    n=len(ids); ho=np.zeros(n); hg=np.zeros(n); L=np.zeros((n,n)); seen=set()
    for key, arr in [('outdoor_records',ho),('ground_records',hg)]:
        for r in benchmark[key]:
            h=float(r['H_W_K']); require(np.isfinite(h) and h>0 and np.isclose(h,r['area_m2']*r['U_W_m2K'],rtol=1e-10,atol=1e-10),'Invalid conductance')
            require(r['id'] not in seen,'Duplicate boundary'); seen.add(r['id']); arr[ix[r['zone']]]+=h
    for r in benchmark['internal_links']:
        a,b=ix[r['zone_a']],ix[r['zone_b']]; h=float(r['H_W_K'])
        require(a!=b and np.isfinite(h) and h>0 and np.isclose(h,r['area_m2']*r['U_W_m2K'],rtol=1e-10,atol=1e-10),'Invalid link')
        pair=r['ids']; require(len(pair)==2 and len(set(pair))==2 and not seen.intersection(pair),'Duplicate paired boundary'); seen.update(pair)
        L[a,a]+=h; L[b,b]+=h; L[a,b]-=h; L[b,a]-=h
    for r in benchmark['excluded_records']:
        require(r['id'] not in seen,'Duplicate excluded boundary'); seen.add(r['id'])
    require(seen=={r['step_id'] for r in bim['space_boundaries']},'Incomplete boundary accounting')
    require(np.isclose(ho.sum(),benchmark['outdoor_H_W_K']) and np.isclose(hg.sum(),benchmark['ground_proxy_H_W_K']) and np.isclose(np.trace(L)/2,benchmark['internal_H_W_K_once']),'Aggregate H mismatch')
    return ids,names,volumes,ho,hg,L

def exact(C,K,b,T0,times):
    """Symmetric eigensolution of C*dT/dt=b-K*T; returns T and integral T dt."""
    C=np.asarray(C,float); K=np.asarray(K,float); b=np.asarray(b,float); T0=np.asarray(T0,float)
    require(np.all(C>0) and np.all(np.isfinite(C)) and np.allclose(K,K.T),'Invalid RC matrix')
    s=np.sqrt(C); A=K/s[:,None]/s[None,:]; w,V=np.linalg.eigh(A)
    require(w.min()>=-1e-12,'Non-passive RC matrix'); w=np.maximum(w,0)
    y0=V.T@(s*T0); f=V.T@(b/s)
    ts=[]; ints=[]
    for t in times:
        x=w*t; E=np.exp(-x); F=np.empty_like(x); G=np.empty_like(x)
        small=x<1e-4; z=x[small]
        F[small]=t*(1-z/2+z*z/6-z**3/24+z**4/120)
        G[small]=t*t*(.5-z/6+z*z/24-z**3/120+z**4/720)
        F[~small]=-np.expm1(-x[~small])/w[~small]
        G[~small]=(t-F[~small])/w[~small]
        ts.append((V@(E*y0+F*f))/s); ints.append((V@(F*y0+G*f))/s)
    return np.array(ts),np.array(ints)

def backward_euler(C,K,b,T0,duration,dt):
    steps=round(duration/dt); require(np.isclose(steps*dt,duration),'Invalid timestep')
    M=np.diag(C/dt)+K; T=np.array(T0,float); integ=np.zeros_like(T)
    for _ in range(steps):
        T=np.linalg.solve(M,b+C*T/dt); integ+=dt*T
    return T,integ

def self_test():
    # Single node analytic decay and integral.
    t=20.; C=np.array([100.]); K=np.array([[5.]]); b=np.array([50.]); T0=np.array([20.])
    T,I=exact(C,K,b,T0,[0,t]); require(np.allclose(T[-1],10+10*np.exp(-1)) and np.allclose(I[-1],200+200*(1-np.exp(-1))), 'Single node')
    # Insulated two-node system, including zero eigenmode, conserves energy.
    C=np.array([100.,200.]); K=np.array([[4.,-4.],[-4.,4.]])
    T,I=exact(C,K,np.zeros(2),np.array([30.,10.]),[0,100,10000]); require(np.allclose(T@C,5000) and np.allclose(T[-1],5000/300),'Insulated pair')
    # Constant input, zero conductance: linear temperature rise.
    T,I=exact([100.],[[0.]],[10.],[20.],[30.]); require(np.allclose(T,23) and np.allclose(I,645),'Zero conductance')
    # Maintained equilibrium.
    T,I=exact([100.],[[5.]],[100.],[20.],[0,3600]); require(np.allclose(T,20),'Equilibrium')
    # Backward Euler refinement against exact one-node solution.
    T0=np.array([20.]); C=np.array([100.]); K=np.array([[5.]]); b=np.array([0.]); ref=20*np.exp(-1)
    errors=[abs(backward_euler(C,K,b,T0,20,dt)[0][0]-ref) for dt in [2,1,.5]]
    require(errors[0]>errors[1]>errors[2] and 1.8<errors[1]/errors[2]<2.2,'Timestep refinement')
    return 5

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('bim'); p.add_argument('transmission'); p.add_argument('output'); a=p.parse_args()
    tests=self_test(); bim=read(a.bim); tr=read(a.transmission)
    require(sha(a.bim)==tr['input_sha256']['bim'],'BIM file hash differs from transmission benchmark; rerun benchmark')
    ids,names,vol,ho,hg,L=network(bim,tr); C=RHO*CP*vol; K=L+np.diag(ho+hg)
    require(np.allclose(L.sum(axis=1),0,atol=1e-10) and np.linalg.eigvalsh(K).min()>0,'Invalid connected loss network')
    T0=np.full(len(ids),20.); outdoor=0.; ground=10.; b=ho*outdoor+hg*ground; duration=86400.; times=np.arange(25)*3600.
    T,I=exact(C,K,b,T0,times); Teq=np.linalg.solve(K,b)
    # Independent first-law check based on the integrated boundary heat flows.
    dE=(T-T0)@C; Qout=I@ho-times*outdoor*ho.sum(); Qground=I@hg-times*ground*hg.sum()
    residual=dE+Qout+Qground
    require(np.max(np.abs(residual))<1e-6*max(1.,np.max(np.abs(dE))),'Energy residual too high')
    hold=K@T0-b; Ht,_=exact(C,K,b+hold,T0,times)
    require(np.max(np.abs(Ht-T0))<1e-9 and np.isclose(hold.sum(),tr['cases']['reference_20_0_10']['partial_transmission_total_W']),'Hold benchmark mismatch')
    require(np.all(T>=-1e-9) and np.all(T<=20+1e-9),'Passive bound violation')
    # Compare numerical integrator at 6 h (24 h is near equilibrium for air-only).
    ref,_=exact(C,K,b,T0,[21600.]); conv=[]
    for dt in [600,300,150,75]:
        end,integral=backward_euler(C,K,b,T0,21600.,dt)
        res=float((end-T0)@C+integral@(ho+hg)-21600.*(outdoor*ho.sum()+ground*hg.sum()))
        conv.append({'dt_s':dt,'max_abs_temperature_error_K':float(np.max(np.abs(end-ref[0]))),'energy_residual_J':res})
    require(all(x['max_abs_temperature_error_K']>y['max_abs_temperature_error_K'] for x,y in zip(conv,conv[1:])), 'Refinement failed')
    result={'status':'air_only_partial_envelope_numerical_benchmark_not_building_prediction','source_sha256':bim['sha256'],'input_sha256':{'bim':sha(a.bim),'transmission':sha(a.transmission)},'synthetic_tests':tests,'assumptions':{'air_density_kg_m3':RHO,'air_cp_J_kgK':CP,'initial_C':20.,'outdoor_C':outdoor,'ground_reference_C':ground,'free_decay_heat_input_W':0},'zones':[{'global_id':g,'name':n,'volume_m3':float(v),'air_capacity_J_K':float(c),'outdoor_H_W_K':float(o),'ground_H_W_K':float(h),'equilibrium_C':float(e),'constant_heat_to_hold_20C_W':float(q)} for g,n,v,c,o,h,e,q in zip(ids,names,vol,C,ho,hg,Teq,hold)],'internal_laplacian_W_K':L.tolist(),'total_air_capacity_J_K':float(C.sum()),'hold_power_W':float(hold.sum()),'max_hold_temperature_error_K':float(np.max(np.abs(Ht-T0))),'max_integrated_energy_residual_J':float(np.max(np.abs(residual))),'backward_euler_convergence_6h':conv,'hourly':[{'hour':float(t/3600),'zone_temperature_C':dict(zip(ids,map(float,row))),'stored_energy_change_J':float(e),'outdoor_heat_out_J':float(o),'ground_heat_out_J':float(g),'energy_residual_J':float(r)} for t,row,e,o,g,r in zip(times,T,dE,Qout,Qground,residual)],'limitations':['Air-only thermal capacitance; no fabric or furniture storage.','BIM U-values and provisional net areas; no ventilation, infiltration, solar gains, thermal bridges, or HVAC dynamics.','Prescribed constant ground proxy; unresolved boundaries omitted.','Constant air properties are illustrative assumptions, not measurements.','Temperatures are bulk air nodes for numerical verification, not surface temperatures or real building forecasts.']}
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
    print('Synthetic tests:',tests);print(f'Air volume: {vol.sum():.6f} m3 | air capacity: {C.sum():.3f} J/K');print(f'Hold power: {hold.sum():.6f} W | energy residual: {np.max(np.abs(residual)):.3e} J')
    for n,t6,t24,e in zip(names,T[6],T[24],Teq): print(f'{n}: 6h={t6:.4f} C | 24h={t24:.4f} C | equilibrium={e:.4f} C')
    for x in conv: print(f"dt={x['dt_s']} s | error={x['max_abs_temperature_error_K']:.6g} K")
    print('Saved:',out)
if __name__=='__main__': main()
