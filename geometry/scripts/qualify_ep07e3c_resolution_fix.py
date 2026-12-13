#!/usr/bin/env python3
"""EP07-E3C native replay repair: interval-local ledgers, bounded retries, legacy cache preservation."""
import argparse,csv,math,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay
from replay_ep07e3b_experiment import ROOMS,IDX,META,require,sha

BOUND_W=1e-5

def integrate_interval(m,b,f,local,t,stop,rtol,house,stamp):
    N=len(m.C);step=stop-t;worst=0.
    # Auxiliary states start at zero each interval. Tight absolute error on kWh
    # integrals; temperature absolute tolerance unchanged. Retries never change physics.
    for attempt in range(4):
        atol=np.r_[np.full(N,1e-8),np.full(5,1e-12),np.full(7,1e-9),np.full(7,1e-13)]
        sol=solve_ivp(lambda t,y:m.replay_rhs(t,y,b,f),(t,stop),local,method='BDF',jac=lambda t,y:m.replay_jac(t,y,b,f),rtol=rtol/10**attempt,atol=atol/10**attempt,max_step=min(600./(2**attempt),step))
        require(sol.success,sol.message)
        heat=sol.y[N+12:N+19,-1]*3.6e6/step
        if b['setpoint'] is not None:
            violation=max(0.,-float(np.min(heat)),float(np.max(heat))-b['cap'])
        else:violation=float(np.max(abs(heat-b['power'])))
        ledger=abs(float(heat.sum()-sol.y[N,-1]*3.6e6/step))
        if np.all(np.isfinite(heat)) and violation<BOUND_W and ledger<BOUND_W and abs(heat[IDX['corridor']])<1e-8:
            return sol,heat,attempt,worst
        worst=max(worst,violation)
        print(f'RETRY {house} {stamp} attempt={attempt+1} heat_W={heat.tolist()} bound_or_replay_error_W={violation:.12g} ledger_W={ledger:.12g}',flush=True)
    raise ValueError(f'Heater integration gate {house} {stamp}: heat_W={heat.tolist()}, violation_W={violation:.12g}, ledger_W={ledger:.12g}')

def simulate_local(g,c,l,data,a,house):
    models={v:replay.Replay(g,c,l,a.cells,v) for v in (False,True)};m=models[True];N=len(m.C);require(np.array_equal(models[False].C,m.C) and [(s['room'],s['face'],s['A']) for s in models[False].s]==[(s['room'],s['face'],s['A']) for s in m.s],'Blind switching changes state topology')
    # Verify an active, nonsaturated controller Jacobian using directional finite differences.
    _,bb,ww=data[a.start_hour*60//a.minutes]; testb=dict(bb,setpoint=303.15,kp=a.kp,cap=a.cap); testm=models[data[a.start_hour*60//a.minutes][0]['south_blind']=='down']; testf=testm.measured_forcing(testb,ww); testy=np.r_[testm.initial(),np.zeros(14)]; testy[:7]=303.15-np.linspace(.2,.6,7)*a.cap/a.kp; direction=np.zeros_like(testy); direction[:7]=np.linspace(-.8,.8,7); eps=1e-5; exact=testm.replay_jac(0,testy,testb,testf)@direction; fd=(testm.replay_rhs(0,testy+eps*direction,testb,testf)-testm.replay_rhs(0,testy-eps*direction,testb,testf))/(2*eps); jacerr=float(np.max(abs(exact-fd)));require(jacerr<1e-5,'Controller Jacobian check')
    y=np.r_[m.initial(),np.zeros(14)];T0=y[:N].copy();rows=[];maxerr=0.;switches=0;last=None;t=0.;maxheat=0.;phase_energy={};retry_count=0;worst_retry_W=0.;min_control_W=float("inf");max_control_W=-float("inf")
    nstart=a.start_hour*60//a.minutes;nend=(a.start_hour+a.hours)*60//a.minutes;require(nend<=len(data),'Requested window exceeds qualified period')
    for r,b,windows in data[nstart:nend]:
        shut=r['south_blind']=='down';require(r['south_blind'] in ('up','down'),'Unqualified blind');switches+=int(last is not None and last!=shut);last=shut;m=models[shut];f=m.measured_forcing(b,windows);step=int(r['dt_s']);old=y.copy();stop=t+step
        # Rebase only integral states. The thermal state is never reset.
        local=old.copy();local[N:]=0.
        sol,heat,retries,worst=integrate_interval(m,b,f,local,t,stop,a.rtol,house,r['interval_end'])
        retry_count+=retries;worst_retry_W=max(worst_retry_W,worst)
        y=sol.y[:,-1].copy();y[N:]+=old[N:]
        s=m.surf(y[:N],m.with_heat(y,b,f)[0])
        err=m.C@(sol.y[:N]-T0[:,None])-3.6e6*(sol.y[N:N+5]+old[N:N+5,None]).sum(axis=0)
        maxerr=max(maxerr,float(np.max(abs(err))))
        require(np.all(np.isfinite(y)) and np.min(y[:N])>200 and np.max(y[:N])<400,'Nonphysical temperature')
        delta=sol.y[N:,-1];temp=delta[5:12]*3600/step
        maxheat=max(maxheat,abs(float(heat.sum()-delta[0]*3.6e6/step)))
        if b['setpoint'] is not None:
            min_control_W=min(min_control_W,float(np.min(heat)));max_control_W=max(max_control_W,float(np.max(heat)))
        require(abs(heat[IDX['corridor']])<1e-8,'Corridor heater')
        row={k:r[k] for k in META};row.update(house=house,blind=r['south_blind'],heating_mode=r['heating_mode'],outage_review=r['outage_review'],**{f'{rr}_mean_C':float(temp[i]) for i,rr in enumerate(ROOMS)},**{f'{rr}_end_C':float(y[i]-273.15) for i,rr in enumerate(ROOMS)},**{f'{rr}_heater_mean_W':float(heat[i]) for i,rr in enumerate(ROOMS)},**{f'surface_{i:03d}_end_C':float(v-273.15) for i,v in enumerate(s)},heater_kWh=float(delta[0]),storage_change_kWh=float(m.C@(y[:N]-old[:N])/3.6e6),energy_residual_J=float(err[-1]),**{k+'_kWh':float(v) for k,v in zip(('airflow_and_cellar_duct','boundary_convection','exterior_longwave','absorbed_and_transmitted_solar'),delta[1:5])});rows.append(row);phase_energy[r['phase']]=phase_energy.get(r['phase'],0.)+row['heater_kWh'];t=stop
        if len(rows)%24==0:print(f'{house}: {len(rows)} intervals; living {y[IDX["living"]]-273.15:.3f} C; heater {y[N]:.3f} kWh',flush=True)
    require(maxerr<.2 and maxheat<1e-5 and max(q.max_instant for q in models.values())<1e-5 and max(q.max_surface for q in models.values())<1e-6,'Replay conservation gate')
    out=a.output_dir/f'{house}_replay_{a.minutes}min.csv'
    with out.open('w',encoding='utf-8',newline='') as file:
        wr=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    report=dict(heater_bound_retry_count=retry_count,worst_rejected_bound_violation_W=worst_retry_W,min_controlled_mean_W=min_control_W if math.isfinite(min_control_W) else None,max_controlled_mean_W=max_control_W if math.isfinite(max_control_W) else None,intervals=len(rows),blind_switches=switches,heater_kWh=float(y[N]),phase_heater_kWh=phase_energy,final_air_C=(y[:7]-273.15).tolist(),max_integrated_energy_J=maxerr,controller_directional_jacobian_max_abs_delta=jacerr,max_heater_ledger_W=maxheat,max_surface_W=max(q.max_surface for q in models.values()),max_instant_energy_W=max(q.max_instant for q in models.values()),file=out.name,sha256=sha(out));print(house,report,flush=True);return report

def self_test():
    # Independent analytical crossing: a clipped ramp rises from 0 to cap.
    # Seven independent heater ledgers, plus total ledger; one corridor is zero.
    from scipy.sparse import csc_matrix
    class Fixture:
        C=np.ones(7)
        def replay_rhs(self,t,y,b,f):
            p=np.full(7,np.clip((t-150.)*10.,0.,2000.));p[IDX['corridor']]=0.
            return np.r_[np.zeros(7),p.sum()/3.6e6,np.zeros(4),np.zeros(7),p/3.6e6]
        def replay_jac(self,t,y,b,f):return csc_matrix((26,26))
    sol,p,retry,worst=integrate_interval(Fixture(),dict(setpoint=1,cap=2000),None,np.zeros(26),0.,600.,2e-7,'fixture','ramp')
    expected=(200*1000+250*2000)/600
    assert np.max(abs(p[[i for i in range(7) if i!=IDX['corridor']]]-expected))<.003
    assert abs(p[IDX['corridor']])<1e-8
    # Explicit rejection: an out-of-bounds derivative cannot pass by clipping.
    class Bad(Fixture):
        def replay_rhs(self,t,y,b,f):
            r=super().replay_rhs(t,y,b,f);r[19]=2100/3.6e6;return r
    try:integrate_interval(Bad(),dict(setpoint=1,cap=2000),None,np.zeros(26),0.,600.,2e-7,'fixture','negative-test')
    except ValueError:pass
    else:raise AssertionError('Invalid heater was accepted')
    print('PASS_local_ledger_self_tests',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true')
    for k in ('geometry','construction','longwave','prepared','solar','glazing','airflow','network','output-dir','legacy-dir'):p.add_argument('--'+k,type=Path)
    p.add_argument('--houses',nargs='+',choices=('N2','O5'),default=['N2','O5']);p.add_argument('--smoke',action='store_true');a=p.parse_args();self_test();legacy.self_test()
    if a.self_test:return
    for k in ('geometry','construction','longwave','prepared','solar','glazing','airflow','network','output_dir','legacy_dir'):require(getattr(a,k) is not None,'Missing '+k)
    require(a.output_dir.resolve()!=a.legacy_dir.resolve(),'Use separate output directory')
    require(len(a.houses)==len(set(a.houses)),'Duplicate houses')
    oldid=legacy.identities(a);newid={**oldid,'scripts':{**oldid['scripts'],Path(__file__).name:sha(Path(__file__))},'integration':'interval_local_ledger_retry_v1'}
    oldsim=replay.simulate;replay.simulate=simulate_local
    a.output_dir.mkdir(parents=True,exist_ok=True);reports={};comparisons={};hours=2 if a.smoke else 888
    try:
        for house in a.houses:
            # Original baseline remains under the original identity, never overwritten.
            bm,br=legacy.read_case(a.legacy_dir/'hourly_n16'/house,oldid,legacy.CASES['hourly_n16'],house,888)
            nm,nr=legacy.run_case(a,newid,'native10_n16_local',legacy.CASES['native10_n16'],house,hours)
            reports[house]={'hourly_n16':bm['report'],'native10_n16_local':nm['report']}
            comparisons[house]=legacy.compare(br[:hours],nr,60,10)
    finally:replay.simulate=oldsim
    status='PASS_corrected_native_replay_execution_only_not_qualified' if hours==888 and set(a.houses)=={'N2','O5'} else 'PASS_corrected_native_partial_execution_only'
    legacy.write(a.output_dir/'summary_resolution.json',dict(status=status,hours=hours,legacy_identity=oldid,native_identity=newid,cases={'hourly_n16':legacy.CASES['hourly_n16'],'native10_n16_local':legacy.CASES['native10_n16']},reports=reports,comparisons=comparisons,notes=['Original hourly baseline read only.','Native integration uses interval-local auxiliary states and adaptive retries; temperatures are continuous.','Native vs hourly includes input-resolution and small integration-method differences; no native mesh qualification.','No observation files consumed.']))
    print(status,flush=True)
if __name__=='__main__':main()
