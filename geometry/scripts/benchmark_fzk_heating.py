"""Civilian building-energy benchmark: ideal nonnegative interval heating loads.
Synthetic weather and setpoints; no equipment sizing, actual HVAC or measured loads.
Endpoint control uses exact piecewise-constant integration, not continuous thermostat control.
"""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
from benchmark_fzk_zone_rc import read, sha, require
from benchmark_fzk_coupled_fvm import coupled
from benchmark_fzk_environment import propagator, ventilation


def ideal_load(free, response, target):
    """Solve q>=0, T_end-target>=0, q*(T_end-target)=0 for up to 7 zones."""
    free=np.asarray(free,float); target=np.asarray(target,float); n=len(free)
    require(n<=7 and response.shape==(n,n) and np.all(np.isfinite(response)), 'Invalid response')
    deficit=target-free
    # Try plausible active sets first; exhaustive fallback is small for seven zones.
    guess=tuple(np.flatnonzero(deficit>0)); candidates=itertools.chain([guess],(a for m in range(n,-1,-1) for a in itertools.combinations(range(n),m)))
    for active in candidates:
        q=np.zeros(n); idx=list(active)
        if idx: q[idx]=np.linalg.solve(response[np.ix_(idx,idx)],deficit[idx])
        if q.min() < -1e-7: continue
        q=np.maximum(q,0.); slack=free+response@q-target
        if slack.min()>=-1e-8 and np.max(np.abs(slack[q>1e-7]),initial=0.)<1e-8: return q
    raise ValueError('No feasible ideal heating solution')


def simulate(model, weather, targets, ach, dt=3600., ground=10.):
    ids,names,vol,C,K,O,G,ro,rg,_=model; n=len(ids)
    weather=np.asarray(weather,float); targets=np.asarray(targets,float)
    require(targets.shape==(len(weather),n) and np.all(np.isfinite(targets)) and np.all(np.isfinite(weather)),'Invalid schedule')
    Hv=np.zeros_like(C); Hv[:n]=ventilation(vol,ach); A=K+np.diag(Hv)
    step=propagator(C,A,dt); z=np.zeros_like(C); response=np.column_stack([step(z,np.eye(len(C))[:,i])[0][:n] for i in range(n)])
    require(np.allclose(response,response.T,atol=1e-12) and np.linalg.eigvalsh(response).min()>0,'Heating response not positive definite')
    T0=np.full(len(C),20.); T0[n:]=np.linalg.solve(K[n:,n:],10*G[n:]-K[n:,:n]@T0[:n]); T=T0.copy()
    heat=np.zeros(n); losses=np.zeros(3); records=[]; max_res=0.; max_deficit=0.; peak=0.
    for i,(to,target) in enumerate(zip(weather,targets)):
        b=(O+Hv)*to+G*ground; free,_=step(T,b); q=ideal_load(free[:n],response,target); b[:n]+=q
        T,I=step(T,b); heat+=q*dt; peak=max(peak,float(q.sum()))
        losses+=np.array([O@I-dt*to*O.sum(),G@I-dt*ground*G.sum(),Hv@I-dt*to*Hv.sum()])
        stored=float(C@(T-T0)); residual=stored+losses.sum()-heat.sum(); max_res=max(max_res,abs(residual))
        deficit=max(0.,float(np.max(target-T[:n]))); max_deficit=max(max_deficit,deficit)
        require(deficit<1e-7 and abs(residual)<.02,'Heating target or conservation failed')
        records.append({'hour':(i+1)*dt/3600,'outdoor_C':float(to),'target_C':dict(zip(ids,map(float,target))),'zone_end_C':dict(zip(ids,map(float,T[:n]))),'interval_mean_air_C':float(I[:n]@vol/(dt*vol.sum())),'zone_heating_W':dict(zip(ids,map(float,q))),'heating_kWh':float(heat.sum()/3.6e6),'energy_residual_J':residual})
    return {'ach_per_h':ach,'dt_s':dt,'heating_kWh':float(heat.sum()/3.6e6),'zone_heating_kWh':dict(zip(ids,map(float,heat/3.6e6))),'peak_interval_mean_heating_W':peak,'net_heat_out_kWh':dict(zip(['outdoor_fabric','ground_proxy','ventilation'],map(float,losses/3.6e6))),'stored_energy_change_kWh':float(C@(T-T0)/3.6e6),'max_energy_residual_J':max_res,'max_endpoint_deficit_K':max_deficit,'records':records}


def tests():
    r=np.array([[.2]])
    require(np.allclose(ideal_load([18],r,[20]),[10]),'Scalar load')
    require(np.allclose(ideal_load([22],r,[20]),[0]),'No cooling')
    r=np.array([[.2,.1],[.1,.2]])
    require(np.allclose(ideal_load([18,19.5],r,[20,20]),[10,0]),'Coupled active set')
    require(np.allclose(ideal_load([18,18],r,[20,20]),[20/3,20/3]),'Coupled both active')
    step=propagator([100.],[[5.]],20.); free,_=step(np.array([20.]),np.array([0.])); r=step(np.array([0.]),np.array([1.]))[0].reshape(1,1)
    require(np.allclose(ideal_load(free,r,[20]),[100]),'Exact hold power')
    return 5


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('bim','transmission','materials','output'): p.add_argument(k)
    a=p.parse_args(); bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]); require(sha(a.bim)==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch'); require(bim['sha256']==mat['source_ifc_sha256'],'Source mismatch')
    nt=tests(); model=coupled(bim,tr,mat,'lightweight_cast',16,'matched_U'); ids,names,vol,C,K,O,G,ro,rg,_=model; n=len(ids)
    hold=simulate(model,np.zeros(24),np.full((24,n),20.),.6)
    expected=(20*(ro.sum()+ventilation(vol,.6).sum())+10*rg.sum())*24/1000
    require(abs(hold['heating_kWh']-expected)<1e-7,'Constant hold regression')
    cases={}; h=np.arange(72); weather=5*np.sin(2*np.pi*h/24); fixed=np.full((72,n),20.); setback=np.repeat(np.where((h%24>=22)|(h%24<6),17.,20.)[:,None],n,axis=1)
    for label,targets in [('constant_20',fixed),('night_setback_17',setback)]:
        for parts in (1,2,4):
            s=simulate(model,np.repeat(weather,parts),np.repeat(targets,parts,axis=0),.6,3600/parts); key=f'{label}/{60//parts}min'; cases[key]=s
            print(f'{key}: heat={s["heating_kWh"]:.4f} kWh | peak interval={s["peak_interval_mean_heating_W"]:.2f} W | storage delta={s["stored_energy_change_kWh"]:.4f} kWh | residual={s["max_energy_residual_J"]:.3e} J')
    result={'status':'civilian_building_energy_ideal_load_sensitivity_not_prediction','source_sha256':bim['sha256'],'input_sha256':{k:sha(getattr(a,k)) for k in ('bim','transmission','materials')},'synthetic_tests':nt,'states':len(C),'zone_names':dict(zip(ids,names)),'assumptions':{'model':'matched_U/lightweight_cast/N16','weather':'72h synthetic 5*sin(2*pi*h/24), hourly held','ground_C':10,'ach_per_h':.6,'initial_air_C':20,'initial_fabric':'steady with 20 C indoor, 0 C outdoor, 10 C ground','schedule':'17 C in intervals starting 22:00 to before 06:00, otherwise 20 C; targets applied at interval end','control':'nonnegative constant interval heat, complementarity at endpoint, no cooling or capacity limit'},'hold_regression_expected_kWh':float(expected),'hold_regression_kWh':hold['heating_kWh'],'cases':cases,'limitations':['Ideal interval heat is delivered thermal energy, not electricity or fuel consumption.','No capacity limit, COP, comfort model or guarantee of within-interval setpoint tracking.','Setback savings depend on interval, initial and final storage; not annual savings.','Synthetic weather, ACH and reference materials; no solar, internal gains, unresolved boundaries, or heat recovery. Ground remains simplified proxy.']}
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8');print('Synthetic tests:',nt);print(f'Constant hold: {hold["heating_kWh"]:.6f} kWh | expected={expected:.6f} kWh');print('Saved:',out)
if __name__=='__main__': main()
