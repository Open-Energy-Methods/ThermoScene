"""Civilian building-energy numerical benchmark: bounded ideal interval heating.
Hypothetical fixed zone capacity shares, synthetic weather, no equipment sizing.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from benchmark_fzk_zone_rc import read, sha, require
from benchmark_fzk_coupled_fvm import coupled
from benchmark_fzk_environment import propagator, ventilation
from benchmark_fzk_heating import ideal_load, simulate


def bounded_load(free, response, target, cap):
    """Box-constrained convex quadratic solve by cyclic coordinate minimization.
    KKT: zero heat -> no deficit, interior -> target, capped -> deficit allowed.
    """
    free, target, cap = map(lambda x: np.asarray(x, float), (free, target, cap))
    R = np.asarray(response, float); n = len(free)
    require(free.shape == target.shape == cap.shape == (n,) and R.shape == (n,n), 'Shape mismatch')
    require(np.all(np.isfinite(free)) and np.all(np.isfinite(target)) and np.all(np.isfinite(cap)) and np.all(cap >= 0), 'Invalid inputs')
    require(np.all(np.isfinite(R)) and np.allclose(R,R.T,atol=1e-12) and np.linalg.eigvalsh(R).min()>0, 'Non-SPD response')
    q = np.zeros(n); deficit = target-free; d = np.diag(R)
    for _ in range(5000):
        for i in range(n):
            q[i] = np.clip(q[i]+(deficit[i]-R[i]@q)/d[i],0,cap[i])
        gradient = R@q-deficit
        # projected residual expressed in K, including zero-capacity zones
        residual = float(np.max(np.abs(q-np.clip(q-gradient/d,0,cap))*d))
        if residual < 1e-10: return q, residual
    raise ValueError('Bounded heating solve did not converge')


def tests():
    r=np.array([[.2]])
    for free, cap, expected in [(18,20,10),(18,5,5),(22,5,0),(18,0,0)]:
        q,_=bounded_load([free],r,[20],[cap]); require(np.allclose(q,[expected]),'Scalar bounded load')
    r=np.array([[.2,.1],[.1,.2]])
    q,_=bounded_load([18,18],r,[20,20],[3,20]); require(np.allclose(q,[3,8.5]),'Coupled capped solution')
    q,_=bounded_load([18,18],r,[20,20],[20,20]); require(np.allclose(q,ideal_load([18,18],r,[20,20])),'Unbounded regression')
    try: bounded_load([18],np.array([[.2]]),[20],[-1])
    except ValueError: pass
    else: raise ValueError('Negative capacity accepted')
    return 7


def run(model, weather, targets, cap_total, dt=900., ach=.6, ground=10.):
    ids,names,vol,C,K,O,G,ro,rg,_=model; n=len(ids)
    weather=np.asarray(weather,float); targets=np.asarray(targets,float)
    require(targets.shape==(len(weather),n) and np.all(np.isfinite(targets)) and np.all(np.isfinite(weather)),'Invalid forcing')
    Hv=np.zeros_like(C); Hv[:n]=ventilation(vol,ach)
    A=K+np.diag(Hv); step=propagator(C,A,dt); z=np.zeros_like(C)
    R=np.column_stack([step(z,np.eye(len(C))[:,i])[0][:n] for i in range(n)])
    # Hypothetical per-zone shares based on reference 20/0/10 steady load.
    hold=20*(ro+Hv[:n])+10*rg
    require(np.all(hold>0),'Nonpositive zone reference load')
    cap=None if cap_total is None else hold/hold.sum()*float(cap_total)
    T0=np.full(len(C),20.); T0[n:]=np.linalg.solve(K[n:,n:],10*G[n:]-K[n:,:n]@T0[:n]); T=T0.copy()
    heat=np.zeros(n); losses=np.zeros(3); discomfort=np.zeros(n); min_air=np.full(n,20.); max_def=np.zeros(n)
    max_res=max_kkt=peak=0.; records=[]; saturated=np.zeros(n,int)
    for i,(to,target) in enumerate(zip(weather,targets)):
        b=(O+Hv)*to+G*ground; free,_=step(T,b)
        if cap is None: q=ideal_load(free[:n],R,target); kkt=0.
        else:
            q,kkt=bounded_load(free[:n],R,target,cap)
            require(np.all(q>=0) and np.all(q<=cap+1e-8),'Capacity violation')
            saturated+=(q>=cap-1e-7)
        b[:n]+=q; T,I=step(T,b)
        heat+=q*dt; peak=max(peak,float(q.sum())); max_kkt=max(max_kkt,kkt)
        losses+=np.array([O@I-dt*to*O.sum(),G@I-dt*ground*G.sum(),Hv@I-dt*to*Hv.sum()])
        res=float(C@(T-T0)+losses.sum()-heat.sum()); max_res=max(max_res,abs(res)); require(abs(res)<.02,'Energy conservation failed')
        deficit=np.maximum(target-T[:n],0); discomfort+=deficit*dt/3600; max_def=np.maximum(max_def,deficit); min_air=np.minimum(min_air,T[:n])
        records.append({'hour':(i+1)*dt/3600,'outdoor_C':float(to),'target_C':target.tolist(),'air_end_C':T[:n].tolist(),'heating_W':q.tolist(),'weighted_endpoint_deficit_K':float(deficit@vol/vol.sum())})
    return {'cap_total_W':cap_total,'zone_cap_W':None if cap is None else dict(zip(ids,cap.tolist())), 'heating_kWh':float(heat.sum()/3.6e6),'peak_interval_W':peak,'net_heat_out_kWh':float(losses.sum()/3.6e6),'stored_energy_change_kWh':float(C@(T-T0)/3.6e6),'max_energy_residual_J':max_res,'max_projected_KKT_residual_K':max_kkt,'volume_weighted_endpoint_deficit_Kh':float(discomfort@vol/vol.sum()),'max_endpoint_deficit_K':float(max_def.max()),'zone_endpoint_deficit_Kh':dict(zip(ids,discomfort.tolist())),'zone_min_air_C':dict(zip(ids,min_air.tolist())),'zone_saturated_intervals':dict(zip(ids,saturated.tolist())),'records':records}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('bim','transmission','materials','output'): p.add_argument(k)
    a=p.parse_args(); bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]); require(sha(a.bim)==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch'); require(bim['sha256']==mat['source_ifc_sha256'],'Source mismatch')
    nt=tests(); model=coupled(bim,tr,mat,'lightweight_cast',16,'matched_U'); ids,names,vol,C,*_=model; n=len(ids)
    h=np.arange(72); weather=np.repeat(5*np.sin(2*np.pi*h/24),4)
    schedules={'constant_20':np.full((288,n),20.),'night_setback_17':np.repeat(np.repeat(np.where((h%24>=22)|(h%24<6),17.,20.)[:,None],n,axis=1),4,axis=0)}
    cases={}; regression={}
    for label,target in schedules.items():
        ref=simulate(model,weather,target,.6,900.)
        unlimited=run(model,weather,target,None)
        err=abs(ref['heating_kWh']-unlimited['heating_kWh']); require(err<1e-8,'Ideal heating regression'); regression[label]=err
        for cap in (None,4000.,6000.,8000.,10000.):
            r=unlimited if cap is None else run(model,weather,target,cap); key=f'{label}/'+('unlimited' if cap is None else f'{cap/1000:g}kW'); cases[key]=r
            print(f'{key}: heat={r["heating_kWh"]:.4f} kWh | peak={r["peak_interval_W"]:.2f} W | max deficit={r["max_endpoint_deficit_K"]:.4f} K | weighted deficit={r["volume_weighted_endpoint_deficit_Kh"]:.4f} Kh | residual={r["max_energy_residual_J"]:.3e} J')
    result={'status':'civilian_building_capacity_sensitivity_not_equipment_design','source_sha256':bim['sha256'],'input_sha256':{k:sha(getattr(a,k)) for k in ('bim','transmission','materials')},'synthetic_tests':nt,'states':len(C),'zone_ids_in_record_order':ids,'zone_names':dict(zip(ids,names)),'ideal_regression_error_kWh':regression,'assumptions':{'model':'matched_U/lightweight_cast/N16','weather':'72h synthetic 5*sin(2*pi*h/24), hourly held','ground_C':10,'ach_per_h':.6,'control_interval_s':900,'capacity_shares':'fixed proportional to each zone reference steady load at 20/0/10 C and 0.6 ACH','initial_state':'same as ideal heating benchmark','control':'nonnegative box-constrained interval-end heating; no cooling'},'cases':cases,'limitations':['Hypothetical fixed per-zone capacity shares; not HVAC sizing or equipment control.','Endpoint deficit degree-hours are sampled metrics, not continuous comfort or operative temperature.','Delivered thermal energy is not fuel or electricity. Lower energy with unmet setpoints is not equal-service savings.','Synthetic weather and material inputs; unresolved geometry, solar and internal gains excluded. Ground is simplified proxy.']}
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8');print('Synthetic tests:',nt);print('Ideal regression errors kWh:',regression);print('Saved:',out)
if __name__=='__main__': main()
