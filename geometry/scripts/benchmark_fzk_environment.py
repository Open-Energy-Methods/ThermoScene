"""Civilian building-energy sensitivity benchmark with synthetic hourly weather and ACH.
No measured weather, solar gains, humidity, actual ventilation design or HVAC.
Uses previous coupled FVM assembly; no modification to BIM or Unreal assets.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from benchmark_fzk_zone_rc import read, sha, require, RHO, CP, exact
from benchmark_fzk_coupled_fvm import coupled


def ventilation(vol, ach):
    vol=np.asarray(vol,float); ach=float(ach)
    require(np.isfinite(ach) and ach>=0 and np.all(np.isfinite(vol)) and np.all(vol>0),'Invalid ACH or volume')
    return RHO*CP*vol*ach/3600


def propagator(C,K,dt):
    """Exact piecewise-constant forcing map and time-integral map."""
    C=np.asarray(C,float); K=np.asarray(K,float)
    require(dt>0 and np.all(C>0) and np.allclose(K,K.T),'Invalid network')
    s=np.sqrt(C); w,V=np.linalg.eigh(K/s[:,None]/s[None,:])
    require(w.min()>=-1e-12,'Non-passive network'); w=np.maximum(w,0)
    x=w*dt; e=np.exp(-x); f=np.empty_like(x); g=np.empty_like(x); small=x<1e-4; z=x[small]
    f[small]=dt*(1-z/2+z*z/6-z**3/24+z**4/120)
    g[small]=dt**2*(.5-z/6+z*z/24-z**3/120+z**4/720)
    f[~small]=-np.expm1(-x[~small])/w[~small]; g[~small]=(dt-f[~small])/w[~small]
    def step(T,b):
        y=V.T@(s*T); q=V.T@(b/s)
        return (V@(e*y+f*q))/s, (V@(f*y+g*q))/s
    return step


def run(model, outdoor, ach, ground=10., dt=3600.):
    ids,names,vol,C,K,O,G,ro,rg,_=model; n=len(ids)
    Hv=np.zeros_like(C); Hv[:n]=ventilation(vol,ach)
    Knew=K+np.diag(Hv)
    require(np.allclose(Knew.sum(axis=1),O+G+Hv,atol=1e-10),'Network row sums')
    T0=np.full(len(C),20.); T0[n:]=np.linalg.solve(K[n:,n:],10*G[n:]-K[n:,:n]@T0[:n])
    step=propagator(C,Knew,dt); T=T0.copy(); E=np.zeros(3); records=[]; max_res=0.
    for i,to in enumerate(outdoor):
        to=float(to); b=(O+Hv)*to+G*ground
        T,I=step(T,b)
        E+=np.array([O@I-dt*to*O.sum(), G@I-dt*ground*G.sum(), Hv@I-dt*to*Hv.sum()])
        dE=float(C@(T-T0)); res=dE+E.sum(); max_res=max(max_res,abs(res))
        require(abs(res)<.01,'Energy conservation failed')
        require(T.min()>=min(20.,ground,min(outdoor[:i+1]))-1e-8 and T.max()<=max(20.,ground,max(outdoor[:i+1]))+1e-8,'Passive bound violation')
        records.append({'hour':(i+1)*dt/3600,'interval_outdoor_C':to,'mean_air_C':float(T[:n]@vol/vol.sum()),'zone_air_C':dict(zip(ids,map(float,T[:n]))),'stored_energy_change_J':dE,'cumulative_outdoor_fabric_heat_out_J':float(E[0]),'cumulative_ground_proxy_heat_out_J':float(E[1]),'cumulative_ventilation_heat_out_J':float(E[2]),'energy_residual_J':float(res)})
    # Separate steady-state design proxy, not heating energy from the free-decay run.
    hold=float((ro.sum()+Hv.sum())*20+rg.sum()*10)
    return {'ach_per_h':ach,'ventilation_H_W_K':float(Hv.sum()),'reference_hold_20_0_10_W':hold,'max_energy_residual_J':max_res,'hourly':records},T


def tests():
    # Unit check: 3600 m3 at 1 ACH = 1 m3/s.
    require(np.isclose(ventilation([3600],1)[0],RHO*CP),'ACH units')
    require(np.all(ventilation([1,2],0)==0),'Zero ACH')
    try: ventilation([10],-1)
    except ValueError: pass
    else: raise ValueError('Negative ACH accepted')
    # Piecewise forcing with independent scalar closed form.
    C=np.array([100.]); K=np.array([[5.]]); step=propagator(C,K,20.)
    T=np.array([20.]); expected=20.
    for reservoir in [0.,10.,30.]:
        old=T.copy(); T,I=step(T,np.array([5*reservoir])); expected=reservoir+(expected-reservoir)*np.exp(-1)
        require(np.allclose(T,expected) and np.allclose(C*(T-old)+5*(I-20*reservoir),0,atol=1e-10),'Scalar piecewise forcing')
    # Zero eigenmode, constant energy injection.
    step=propagator([100.],[[0.]],30.); T,I=step(np.array([20.]),np.array([10.]))
    require(np.allclose(T,23.) and np.allclose(I,645.),'Zero eigenmode')
    # Ventilation increases passive one-zone cooling for a colder reservoir.
    cold0,_=propagator([100.],[[5.]],20.)(np.array([20.]),np.array([0.])); cold1,_=propagator([100.],[[10.]],20.)(np.array([20.]),np.array([0.]))
    require(cold1[0]<cold0[0],'Ventilation cooling sign')
    return 6


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('bim','transmission','materials','output'): p.add_argument(key)
    a=p.parse_args(); bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]); require(sha(a.bim)==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch'); require(bim['sha256']==mat['source_ifc_sha256'],'Source mismatch')
    nt=tests(); model=coupled(bim,tr,mat,'lightweight_cast',16,'matched_U')
    ids,names,vol,C,K,O,G,*_=model
    constant,T=run(model,np.zeros(72),0.)
    T0=np.full(len(C),20.); n=len(ids); T0[n:]=np.linalg.solve(K[n:,n:],10*G[n:]-K[n:,:n]@T0[:n])
    ref,_=exact(C,K,10*G,T0,[72*3600.]); err=float(np.max(np.abs(T-ref[-1])))
    require(err<1e-8,'Constant forcing regression')
    # Synthetic schedule: piecewise-constant hourly values, not real weather.
    outdoor=5*np.sin(2*np.pi*np.arange(72)/24)
    cases={}
    for ach in (0.,.3,.6):
        s,end=run(model,outdoor,ach); key=f'ACH_{ach:g}'; cases[key]=s
        # Splitting an unchanged hourly forcing must preserve the solution.
        half,end2=run(model,np.repeat(outdoor,2),ach,dt=1800.)
        s['half_step_invariance_K']=float(np.max(np.abs(end-end2))); require(s['half_step_invariance_K']<1e-8,'Piecewise constant split mismatch')
        means=[s['hourly'][h-1]['mean_air_C'] for h in (6,24,72)]
        print(f'{key}: Hvent={s["ventilation_H_W_K"]:.6f} W/K | hold={s["reference_hold_20_0_10_W"]:.3f} W | mean 6/24/72h={means[0]:.3f}/{means[1]:.3f}/{means[2]:.3f} C | residual={s["max_energy_residual_J"]:.3e} J')
    result={'status':'civilian_building_energy_synthetic_sensitivity_not_prediction','source_sha256':bim['sha256'],'input_sha256':{k:sha(getattr(a,k)) for k in ('bim','transmission','materials')},'synthetic_tests':nt,'states':len(C),'zone_names':dict(zip(ids,names)),'assumptions':{'model':'matched_U/lightweight_cast/N16','initial_air_C':20,'initial_fabric':'steady at air 20 C, outside 0 C, ground 10 C','ground_C':10,'outdoor_schedule':'5*sin(2*pi*h/24) C, held constant over each hour h=0..71','ACH':'uniform prescribed balanced outdoor air exchange, no heat recovery','air_density_kg_m3':RHO,'air_cp_J_kgK':CP,'heating_W':0,'internal_gains_W':0},'constant_no_ventilation_regression_max_K':err,'constant_no_ventilation':constant,'cases':cases,'limitations':['Synthetic weather and ACH are sensitivity scenarios, not measurements or regulatory rates.','No solar, humidity, interzone air exchange, thermal bridges, HVAC, or unresolved boundary reconstruction.','Ground is a prescribed thermal proxy; unidentified constructions resistive only.','Reference hold power is a separate steady-state design calculation, not actual heating energy during free decay.','Exact integration applies only to piecewise constant inputs; half-step invariance does not establish weather sampling convergence.','N16 not demonstrated mesh independent.']}
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8');print('Synthetic tests:',nt);print(f'Constant forcing regression: {err:.3e} K');print('Saved:',out)
if __name__=='__main__': main()
