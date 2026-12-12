#!/usr/bin/env python3
"""EP07-F2B: non-invasive interval-average probes of the coupled west-south wall."""
import argparse,csv,math,hashlib,zipfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay
import assess_ep07f_empirical as f1
import assess_ep07f2a_wall as f2a

check=legacy.check
BASE=replay.Replay
KEYS=('wall_outer_mean_C','wall_inner_mean_C','wall_BL1_mean_C','wall_inner_inward_mean_W_m2','wall_BL1_inward_mean_W_m2','wall_outer_inward_mean_W_m2')
OBS=('wall_outer_C','wall_inner_C','wall_layer1_C','wall_inner_HF_W_m2','wall_layer1_HF_W_m2')
STATUS='PASS_coupled_wall_scoring_accuracy_not_qualified'

class Probe(BASE):
    def __init__(self,g,c,l,n,closed=False):
        super().__init__(g,c,l,n,closed);N=len(self.C);S=len(self.s)
        records=[r for r in self.records if r.get('assembly')=='extwall_Ws' and r['boundary']=='W'];check(len(records)==1 and records[0]['room']=='living','Ambiguous west-south patch')
        r=records[0];o,i=r['surfaces'];A=r['area'];self.Qx=np.zeros((6,N));self.Qs=np.zeros((6,S));self.Qs[0,o]=self.Qs[1,i]=1
        links={s:(j,k) for s,j,k in self.solid_links};a,ko=links[o];b,ki=links[i];layers=c['assemblies']['extwall_Ws']['layers'];check([x['name'] for x in layers]==['exterior plaster','EPS','former external plaster','honeycomb brick','interior plaster'],'Unexpected wall layers')
        check(b-a+1==len(layers)*n,'Wall cell topology');j=a+2*n-1;edges={(u,v):k for u,v,k in self.cell_links};k=edges[j,j+1]/A;half=layers[1]['thickness_m']/(2*n*layers[1]['conductivity_W_mK']);check(abs(sum(x['thickness_m'] for x in layers[:2])-.09)<1e-12,'Interface depth')
        self.Qx[2,j]=1-half*k;self.Qx[2,j+1]=half*k;self.Qx[3,b]=ki/A;self.Qs[3,i]=-ki/A;self.Qx[4,j]=k;self.Qx[4,j+1]=-k;self.Qx[5,a]=-ko/A;self.Qs[5,o]=ko/A
        self.wallcells=slice(a,b+1);self.wallarea=A;self.mapping=dict(assembly=r['assembly'],room=r['room'],boundary='W',area_m2=A,outer_surface_id=o,inner_surface_id=i,first_cell=a,last_cell=b,BL1_left_cell=j,BL1_right_cell=j+1,BL1_depth_m=.09,flux_sign='outside to room positive')
    def verify_steady_probe(self,layers):
        # Independent series-resistance reference, not a second coupled solve.
        rs=np.repeat([x['thickness_m']/x['conductivity_W_mK']/self.n for x in layers],self.n);r=rs.sum();t=np.full(len(self.C),293.15);t[self.wallcells]=283.15+20*(np.cumsum(rs)-rs/2)/r;s=np.full(len(self.s),293.15);s[self.mapping['outer_surface_id']]=283.15;s[self.mapping['inner_surface_id']]=303.15;expected=np.r_[10.,30.,10+20*rs[:2*self.n].sum()/r,[-20/r]*3];error=float(np.max(abs(self.values(t,s)-expected)));check(error<1e-8,'Independent series resistance probe mismatch');return error
    def surf(self,T,f):
        s=super().surf(T,f);self.last_surface=s;return s
    def values(self,T,s):
        q=self.Qx@T[:len(self.C)]+self.Qs@s;q[:3]-=273.15;return q
    def rhs_probe(self,t,y,b,f):
        N=len(self.C);r=super().replay_rhs(t,y[:N+19],b,f)
        return np.r_[r,self.values(y,self.last_surface)/3600]
    def jac_probe(self,t,y,b,f):
        N=len(self.C);J=super().replay_jac(t,y[:N+19],b,f);s=self.last_surface;_,d=self.with_heat(y,b,f);H=self.Ha.copy()
        for k in range(7):
            col=np.flatnonzero(self.active==k);check(len(col)==1,'Inactive room state');H[:,col[0]]+=.3*self.weights[:,k]*d[k]
        ds=np.linalg.solve(-(self.D+self.L*(4*s**3)[None,:]),H);q=self.Qx.copy();q[:,self.active]+=self.Qs@ds
        return sparse.bmat([[J,sparse.csr_matrix((N+19,6))],[sparse.csr_matrix(np.c_[q/3600,np.zeros((6,19))]),sparse.csr_matrix((6,6))]],format='csc')

def advance(m,y,b,f,t,step,rtol,stamp):
    N=len(m.C);local=np.r_[y[:N],np.zeros(25)]
    for attempt in range(4):
        atol=np.r_[np.full(N,1e-8),np.full(5,1e-12),np.full(7,1e-9),np.full(7,1e-13),np.full(6,1e-10)]/10**attempt
        sol=solve_ivp(lambda t,z:m.rhs_probe(t,z,b,f),(t,t+step),local,method='BDF',jac=lambda t,z:m.jac_probe(t,z,b,f),rtol=rtol/10**attempt,atol=atol,max_step=min(600/2**attempt,step));check(sol.success,sol.message)
        z=sol.y[:,-1];heat=z[N+12:N+19]*3.6e6/step;ledger=abs(float(heat.sum()-z[N]*3.6e6/step));v=max(0.,-float(heat.min()),float(heat.max())-b['cap']) if b['setpoint'] is not None else float(np.max(abs(heat-b['power'])))
        if np.isfinite(z).all() and v<1e-5 and ledger<1e-5 and abs(heat[replay.IDX['corridor']])<1e-8:return sol,heat,attempt,ledger
        print(f'RETRY {stamp}: heater violation {v:.9g} W, ledger {ledger:.9g} W',flush=True)
    raise ValueError(f'Heater acceptance failed at {stamp}')

def simulate(g,c,l,data,a,house):
    models={v:Probe(g,c,l,a.cells,v) for v in (False,True)};m=models[True];N=len(m.C);check(models[False].mapping==m.mapping and np.array_equal(models[False].C,m.C),'Blind changes wall state topology')
    steadyerr=max(v.verify_steady_probe(c['assemblies']['extwall_Ws']['layers']) for v in models.values());y=np.r_[np.full(N,a.initial_C+273.15),np.zeros(25)];T0=y[:N].copy();t=0.;rows=[];energy=np.zeros(5);maxerr=maxwall=maxheat=jacerr=0.;switch=retry=0;last=None;phases={}
    # Active controller finite-difference check on probe rows, including algebraic surface dependence.
    r,b,w=data[0];bb=dict(b,setpoint=303.15,kp=a.kp,cap=a.cap);ff=m.measured_forcing(bb,w);test=y.copy();test[:7]=303.15-.4*a.cap/a.kp;v=np.zeros_like(test);v[:7]=np.linspace(-.8,.8,7);v[m.wallcells]=np.linspace(-.3,.3,m.wallcells.stop-m.wallcells.start);eps=1e-4;analytic=m.jac_probe(0,test,bb,ff)@v;fd=(m.rhs_probe(0,test+eps*v,bb,ff)-m.rhs_probe(0,test-eps*v,bb,ff))/(2*eps);jacerr=float(np.max(abs(analytic[-6:]-fd[-6:])));check(jacerr<1e-6,'Probe Jacobian mismatch')
    for r,b,w in data[:a.hours*60//a.minutes]:
        shut=r['south_blind']=='down';check(r['south_blind'] in ('up','down'),'Blind schedule');switch+=int(last is not None and last!=shut);last=shut;m=models[shut];f=m.measured_forcing(b,w);step=int(r['dt_s']);old=y.copy();sol,heat,nretry,ledger=advance(m,y,b,f,t,step,a.rtol,house+' '+r['interval_end']);y=sol.y[:,-1].copy();d=y[N:];avg=d[19:25]*3600/step;s=m.surf(y[:N],m.with_heat(y,b,f)[0]);err=m.C@(sol.y[:N]-T0[:,None])-3.6e6*(sol.y[N:N+5]+energy[:,None]).sum(axis=0);energy+=d[:5];maxerr=max(maxerr,float(np.max(abs(err))));retry+=nretry;maxheat=max(maxheat,ledger)
        wallstore=float(m.C[m.wallcells]@(y[m.wallcells]-old[m.wallcells])/m.wallarea);wallerr=wallstore-step*(avg[5]-avg[3]);maxwall=max(maxwall,abs(wallerr));check(abs(wallerr)<.02,'Wall flux/storage conservation gate');check(np.min(y[:N])>200 and np.max(y[:N])<400,'Nonphysical temperature')
        row={k:r[k] for k in replay.META};row.update(house=house,blind=r['south_blind'],heating_mode=r['heating_mode'],outage_review=r['outage_review'],**{rr+'_mean_C':float(d[5+i]*3600/step) for i,rr in enumerate(replay.ROOMS)},**{rr+'_end_C':float(y[i]-273.15) for i,rr in enumerate(replay.ROOMS)},**{rr+'_heater_mean_W':float(heat[i]) for i,rr in enumerate(replay.ROOMS)},**{f'surface_{i:03d}_end_C':float(x-273.15) for i,x in enumerate(s)},heater_kWh=float(d[0]),storage_change_kWh=float(m.C@(y[:N]-old[:N])/3.6e6),energy_residual_J=float(err[-1]),**{k+'_kWh':float(x) for k,x in zip(('airflow_and_cellar_duct','boundary_convection','exterior_longwave','absorbed_and_transmitted_solar'),d[1:5])},**dict(zip(KEYS,map(float,avg))),wall_storage_change_J_m2=wallstore,wall_energy_residual_J_m2=wallerr);rows.append(row);phases[r['phase']]=phases.get(r['phase'],0.)+float(d[0]);t+=step
        if len(rows)%24==0:print(f'{house}: {len(rows)} intervals; BL1 {avg[2]:.3f} C; heater {energy[0]:.3f} kWh',flush=True)
    maxsurf=max(v.max_surface for v in models.values());maxinstant=max(v.max_instant for v in models.values());check(maxerr<.2 and maxsurf<1e-6 and maxinstant<1e-5 and maxheat<1e-5,'Building conservation gate')
    p=a.output_dir/f'{house}_replay_{a.minutes}min.csv'
    with p.open('w',newline='',encoding='utf-8') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    return dict(intervals=len(rows),blind_switches=switch,heater_kWh=float(energy[0]),phase_heater_kWh=phases,final_air_C=(y[:7]-273.15).tolist(),max_integrated_energy_J=maxerr,max_surface_W=maxsurf,max_instant_energy_W=maxinstant,max_heater_ledger_W=maxheat,max_wall_residual_J_m2=maxwall,probe_jacobian_max_abs_delta=jacerr,steady_probe_max_abs_delta=steadyerr,retries=retry,wall_mapping=m.mapping,file=p.name,sha256=legacy.sha(p))

def score(rows,obs,house,minutes):
    # Score the model outputs only after prediction and integrity checks.
    f1.verify_alignment(rows,obs,minutes,house);out={}
    for phase in legacy.PHASES:
        ids=[i for i,r in enumerate(obs) if r['phase']==phase and not int(r['outage_review'])]
        if not ids:continue
        x=np.array([[float(rows[i][k]) for k in KEYS] for i in ids]);o=np.array([[float(obs[i][k]) for k in OBS] for i in ids]);d={k:f1.stats(x[:,j],o[:,j]) for j,k in enumerate(KEYS[:5])};d.update(inner_flux_opposite_sign=f1.stats(-x[:,3],o[:,3]),BL1_flux_opposite_sign=f1.stats(-x[:,4],o[:,4]));out[phase]=dict(intervals=len(ids),metrics=d)
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--archive',type=Path,required=True);p.add_argument('--smoke',action='store_true');p.add_argument('--houses',nargs='+',choices=f1.HOUSES,default=list(f1.HOUSES));a=p.parse_args();r=a.root;check(len(set(a.houses))==len(a.houses),'Duplicate houses');f2a.self_test();legacy.self_test();check(legacy.sha(a.archive)==f1.ARCHIVE,'Source archive mismatch')
    with zipfile.ZipFile(a.archive) as z:
        names=[n for n in z.namelist() if n.endswith('2013_09_20_Measurement_uncertainty_of_sensors.xlsx')];check(len(names)==1 and hashlib.sha256(z.read(names[0])).hexdigest()==f2a.REGISTER,'Sensor register mismatch')
    o=SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')});oldid=legacy.identities(o);cfg=legacy.CASES['hourly_n16'];hours=2 if a.smoke else 888;dest=r/('wall_coupled_smoke' if a.smoke else 'wall_coupled');dest.mkdir(exist_ok=True);o.output_dir=dest;newid={**oldid,'scripts':{**oldid['scripts'],**{n:legacy.sha(Path(__file__).with_name(n)) for n in (Path(__file__).name,'assess_ep07f_empirical.py','assess_ep07f2a_wall.py')}},'integration':'F2B_local_wall_probe_v1'}
    if not a.smoke:
        mesh=legacy.read(r/'replay_full/summary_mesh.json');check(mesh['identity']==oldid and mesh['status']=='PASS_hourly_numerical_screen_not_empirical_validation' and mesh['hours']==888 and all(mesh['gates'][h]=={'mesh':True,'tight':True} for h in f1.HOUSES),'Qualified hourly baseline required')
    reports={};preds={};comparisons={};baseline_hash={}
    for h in a.houses:
        if a.smoke:bm,br=legacy.run_case(o,oldid,'smoke_original',cfg,h,hours)
        else:
            bm,br=legacy.read_case(r/'replay_full/hourly_n16'/h,oldid,cfg,h,hours);check(bm['report']==mesh['reports'][h]['hourly_n16'],'Baseline manifest mismatch')
        oldsim=replay.simulate;replay.simulate=simulate
        try:nm,nr=legacy.run_case(o,newid,'hourly_n16_probe',cfg,h,hours)
        finally:replay.simulate=oldsim
        report=nm['report'];check(report['max_wall_residual_J_m2']<.02 and report['probe_jacobian_max_abs_delta']<1e-6 and all(all(math.isfinite(float(x[k])) for k in (*KEYS,'wall_storage_change_J_m2','wall_energy_residual_J_m2')) and abs(float(x['wall_energy_residual_J_m2']))<.02 and abs(float(x['wall_storage_change_J_m2'])-int(x['dt_s'])*(float(x[KEYS[5]])-float(x[KEYS[3]]))-float(x['wall_energy_residual_J_m2']))<1e-7 for x in nr),'Probe output gate');check(all(all(x[k]==y[k] for k in ('interval_start','interval_end','phase','blind','heating_mode','outage_review')) for x,y in zip(br,nr)),'Baseline alignment');comp=legacy.compare(br,nr,60,60);comparisons[h]=comp;reports[h]=report;preds[h]=nr;baseline_hash[h]=bm['report']['sha256'];print(h,'baseline comparison:',comp['all'],flush=True)
        check(legacy.gate(comp,'tight'),'Instrumented solver deviates from baseline; do not score')
    extra={}
    if a.smoke:
        q=SimpleNamespace(**vars(o));q.__dict__.update(cfg,houses=a.houses);g,c,l,series=replay.load_inputs(q)
        for h in a.houses:
            record,b,w=next(x for x in series[h] if x[0]['phase']=='ROLBS');m=Probe(g,c,l,16,record['south_blind']=='down');y=np.r_[np.full(len(m.C),298.15),np.zeros(25)];step=int(record['dt_s']);f=m.measured_forcing(b,w);sol,heat,nretry,ledger=advance(m,y,b,f,0.,step,q.rtol,h+' ROLBS smoke');z=sol.y[:,-1];N=len(m.C);v=z[N+19:N+25]*3600/step;res=float(m.C[m.wallcells]@(z[m.wallcells]-y[m.wallcells])/m.wallarea)-step*(v[5]-v[3]);check(abs(res)<.02 and max(abs(heat-b['power']))<1e-5,'ROLBS probe fixture');extra[h]=dict(interval_end=record['interval_end'],blind=record['south_blind'],heater_max_delta_W=float(max(abs(heat-b['power']))),wall_residual_J_m2=res);print(h,'ROLBS smoke:',extra[h],flush=True)
    # Observation files are opened only after all requested predictions finish and pass baseline gates.
    man=legacy.read(o.prepared/'manifest.json');check(man['archive_sha256']==f1.ARCHIVE and man['revision']=='EP07-C parser correction 1','Observation provenance');metrics={};obsh={}
    for h in a.houses:
        obs,obsh[h]=f1.read_observations(o.prepared,man,h,60);metrics[h]=score(preds[h],obs[:hours],h,60)
        for ph,q in metrics[h].items():
            d=q['metrics'];print(f"{h} {ph}: outer RMSE {d[KEYS[0]]['RMSE']:.3f} K; inner {d[KEYS[1]]['RMSE']:.3f} K; BL1 {d[KEYS[2]]['RMSE']:.3f} K; inner HF provisional {d[KEYS[3]]['RMSE']:.3f} W/m2; BL1 HF provisional {d[KEYS[4]]['RMSE']:.3f} W/m2")
    status='PASS_F2B_smoke_only' if a.smoke else STATUS if set(a.houses)==set(f1.HOUSES) else 'PASS_F2B_partial_house_scoring';result=dict(status=status,hours=hours,identity=newid,baseline_sha256=baseline_hash,observation_sha256=obsh,reports=reports,baseline_comparisons=comparisons,smoke_ROLBS=extra,metrics=metrics,notes=['Point observations compared with area-uniform west-south living-room patch; exact sensor position not resolved. Both flux channels and signs provisional.','Interval averages integrated as six passive states; no measured surface or embedded temperatures consumed in simulation. Original hourly baseline preserved.','Only the hourly 16-cell mesh is qualified for building temperature outputs; local flux discretization uncertainty remains. Initialization and reinitialization diagnostic. No empirical acceptance criteria or parameter fitting.'])
    path=dest/'summary_smoke.json' if a.smoke else r/'audit/Annex58_EP07F2B_coupled_wall_assessment.json';legacy.write(path,result);print(status);print('Saved:',path)
if __name__=='__main__':main()
