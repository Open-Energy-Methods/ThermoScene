#!/usr/bin/env python3
"""EP07-G3B: finite-capacity windows in coupled G2B; candidate, not qualified accuracy."""
import argparse,csv
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import sparse
from scipy.optimize import root
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay
import assess_ep07f_empirical as f1
import assess_ep07f2b_coupled_wall as f2b
import assess_ep07g1_bridges as g1
import assess_ep07g2a_leakage as g2a
import assess_ep07g2b_convection as g2b
import benchmark_ep07g3a_transient_windows as g3a
check=legacy.check
SIGMA=replay.SIGMA
STATUS='PASS_G3B_coupled_window_scoring_accuracy_not_qualified'

class Transient(g2b.Convection):
    convection_variant='emmel_natural3'
    variant='mapped'
    frame_cap=15000.
    blind_cap=2700.
    def __init__(self,g,c,l,n,closed=False):
        super().__init__(g,c,l,n,closed)
        N=len(self.C);S=len(self.s);self.oldN=N
        pane=[x['thickness_m']*x['density_kg_m3']*x['specific_heat_J_kgK'] for x in (c['windows']['glazing_layers'][0],c['windows']['glazing_layers'][-1])]
        check(pane==[7500.,7500.] and len(self.window_records)==7,'Changed pane register')
        cores={tuple(r['surfaces']):r for r in self.records if r['kind']=='effective_core'}
        links={(a,b):k for a,b,k in self.massless}; self.components=[]; caps=[]; newlinks=[]; self.dyn_surface=[]; self.dyn_state=[]
        for wi,(_,face,ag,a,b,shut) in enumerate(self.window_records,1):
            for kind,o,i in [('glass',a,b),('frame',b+1,b+2)]:
                rec=cores[o,i];A=rec['area'];check(rec['boundary']==face and bool(rec['extra_R'])==shut,'Window topology')
                k=links[o,i];self.D[o,o]+=k;self.D[i,i]+=k;self.D[o,i]-=k;self.D[i,o]-=k
                u,v,w=range(N+len(caps),N+len(caps)+3);cap=pane if kind=='glass' else [self.frame_cap/2]*2;caps.extend([A*cap[0],A*cap[1],A*self.blind_cap]);r=1/rec['U_reference']-.17;check(r>0,'Core resistance')
                newlinks.append((u,v,A/r))
                if shut:newlinks.append((u,w,5*A))
                self.dyn_surface.extend([o,i]);self.dyn_state.extend([w if shut else u,v])
                self.components.append(dict(window_id=wi,kind=kind,facade=face,room=rec['room'],area_m2=A,outer_surface=o,inner_surface=i,pane_outer_state=u,pane_inner_state=v,blind_state=w,closed=shut))
        self.C=np.r_[self.C,caps];NN=len(self.C);check(len(caps)==42,'Component count')
        self.H=np.pad(self.H,((0,0),(0,NN-N)));self.Hsp=sparse.csr_matrix(self.H);self.Qx=np.pad(self.Qx,((0,0),(0,NN-N)))
        K=sparse.block_diag((self.K,sparse.csr_matrix((NN-N,NN-N))),format='lil')
        for i,j,k in newlinks:K[i,i]-=k;K[j,j]-=k;K[i,j]+=k;K[j,i]+=k
        self.K=K.tocsr();self.D_original=self.D.copy();self.dyn_surface=np.array(self.dyn_surface);self.dyn_state=np.array(self.dyn_state);self.alg=np.setdiff1d(np.arange(S),self.dyn_surface);self.active=np.union1d(np.flatnonzero(np.any(self.H!=0,axis=0)),np.arange(N,NN));self.Ha=self.H[:,self.active];self.active_pos={i:j for j,i in enumerate(self.active)}
        self.max_window_residual=0.
    def measured_forcing(self,b,windows):
        f=super().measured_forcing(b,windows);sw=f[2].copy();extra=np.zeros(len(self.C))
        for p in self.components:
            if p['kind']=='glass' and p['closed']:
                x=replay.num(windows[p['window_id']-1],'outer_absorbed_W');sw[p['outer_surface']]-=x;extra[p['pane_outer_state']]+=x
        check(abs(sw.sum()+extra.sum()-f[2].sum())<1e-8,'Solar routing closure')
        return (*f[:2],sw,*f[3:],extra)
    def _forcing(self,T,f):
        te,lw,sw,trans,heater=f[:5];return self.Hsp@T+self.hext*te+self.ext_eps*lw+sw+self.weights@(trans+.3*heater)
    def surf(self,T,f):
        q=self._forcing(T,f);s=np.empty(len(self.s));s[self.dyn_surface]=T[self.dyn_state];a=self.alg;d=self.dyn_surface
        s[a]=np.linalg.solve(-self.D[np.ix_(a,a)],q[a]+self.D[np.ix_(a,d)]@s[d])
        for _ in range(25):
            res=self.D@s+q+self.L@s**4
            if max(abs(res[a]))<2e-8:break
            J=self.D+self.L*(4*s**3)[None,:];s[a]-=np.linalg.solve(J[np.ix_(a,a)],res[a])
        else:raise ValueError('G3B algebraic surface solve failed')
        check(np.all(s>0),'Invalid surface temperature');self.max_surface=max(self.max_surface,float(max(abs(res[a]))));self.last_surface=s;self.surface_power=res
        rad=self.rad_raw@s**4;self.max_rad=max(self.max_rad,abs(float(sum(rad[i] for i,p in enumerate(self.rad) if p[3] is not None))));check(all(abs(rad[i]+rad[j])<1e-7 for i,j in self.ap_pairs),'Aperture conservation')
        return s
    def rhs_probe(self,t,y,b,f):
        N=len(self.C);T=y[:N];ff,_=self.with_heat(T,b,f);s=self.surf(T,ff);te,lw,sw,trans,heater=ff[:5];extra=ff[8];q=self.K@T+self.Hsp.T@s+extra;q[self.dyn_state]+=self.surface_power[self.dyn_surface];air,ext=self.air(T,b);bridge=g1.flow(self.bridge_H,T,b);q[:7]+=air+bridge+.7*heater
        e=np.array([heater.sum(),ext,self.hext@(te-s)+bridge.sum(),self.ext_eps@(lw-SIGMA*s**4),sw.sum()+extra.sum()+trans.sum()]);self.max_instant=max(self.max_instant,abs(float(q.sum()-e.sum())))
        windowres=abs(float(q[self.oldN:].sum()-self.surface_power[self.dyn_surface].sum()-extra.sum()));self.max_window_residual=max(self.max_window_residual,windowres)
        return np.r_[q/self.C,e/3.6e6,(T[:7]-273.15)/3600,heater/3.6e6,self.values(T,s)/3600]
    def jac_probe(self,t,y,b,f):
        N=len(self.C);T=y[:N];ff,dheat=self.with_heat(T,b,f);s=self.surf(T,ff);J=self.D+self.L*(4*s**3)[None,:];H=self.Ha.copy();H[:,:7]+=.3*self.weights*dheat[None,:];a=self.alg;d=self.dyn_surface;ds=np.zeros((len(s),len(self.active)))
        for row,k in zip(d,self.dyn_state):ds[row,self.active_pos[k]]=1.
        ds[a]=np.linalg.solve(-J[np.ix_(a,a)],H[a]+J[np.ix_(a,d)]@ds[d]);D=sparse.coo_matrix((ds.ravel(),(np.repeat(np.arange(len(s)),len(self.active)),np.tile(self.active,len(s)))),shape=(len(s),N)).tocsr();M=(self.K+self.Hsp.T@D).tolil();rq=J[d]@ds+H[d]
        for row,vals in zip(self.dyn_state,rq):M[row,self.active]=M[row,self.active]+vals
        da=np.zeros((7,7));de=np.zeros(7)
        for i in range(7):
            tp=T.copy();tm=T.copy();tp[i]+=1e-4;tm[i]-=1e-4;ap,ep=self.air(tp,b);am,em=self.air(tm,b);da[:,i]=(ap-am)/2e-4;de[i]=(ep-em)/2e-4
        M[:7,:7]=M[:7,:7]+da+np.diag(.7*dheat-self.bridge_sum);M=sparse.diags(1/self.C)@M.tocsr();aux=np.zeros((25,N));aux[0,:7]=dheat/3.6e6;aux[1,:7]=de/3.6e6;aux[2,self.active]=-self.hext@ds/3.6e6;aux[2,:7]-=self.bridge_sum/3.6e6;aux[3,self.active]=-(4*SIGMA*self.ext_eps*s**3)@ds/3.6e6;aux[5:12,:7]=np.eye(7)/3600;aux[12:19,:7]=np.diag(dheat)/3.6e6;aux[19:]=self.Qx/3600;aux[19:,self.active]+=self.Qs@ds/3600
        return sparse.bmat([[M,sparse.csr_matrix((N,25))],[sparse.csr_matrix(aux),sparse.csr_matrix((25,25))]],format='csc')

def steady_window_check(model,base,b,w):
    """Independent frozen-fabric dark steady reduction to the preceding effective core."""
    b=dict(b,outside=283.15,cellar=288.15,attic=290.15,raw=293.15,setpoint=None,power=np.zeros(7),sun=dict.fromkeys(replay.DIR,0.),lw_face=dict.fromkeys(replay.DIR,330.))
    w=[{k:('0' if k.endswith('_W') else v) for k,v in x.items()} for x in w]
    f=model.measured_forcing(b,w);fb=base.measured_forcing(b,w);N=len(model.C);T=np.full(N,293.15);T[:7]=np.linspace(296.,301.,7);target=base.surf(T[:model.oldN],fb);active=[]
    for p in model.components:
        u,v,z=(p[k] for k in ('pane_outer_state','pane_inner_state','blind_state'));active.extend((u,v));T[u]=target[p['outer_surface']];T[v]=target[p['inner_surface']]
        if p['closed']:active.append(z);T[z]=target[p['outer_surface']]
    active=np.array(active)
    def residual(x):
        tt=T.copy();tt[active]=x;return model.rhs_probe(0,np.r_[tt,np.zeros(25)],b,f)[active]*model.C[active]
    sol=root(residual,T[active],options={'xtol':1e-10});check(sol.success and max(abs(residual(sol.x)))<1e-7,'Window dark steady solve');T[active]=sol.x;s=model.surf(T,f);err=float(max(abs(s-target)));check(err<1e-7,'Dark steady reduction to massless G2B');return err

def simulate(g,c,l,data,a,house):
    g2a.add_weather(data,g2a.weather_data(a,a.minutes));Transient.config=g2a.register(g,house,'wind_stack');Transient.instances=[];Transient.frame_cap=a.frame_cap;Transient.blind_cap=a.blind_cap
    models={v:Transient(g,c,l,a.cells,v) for v in (False,True)};m=models[True];N=len(m.C);check(np.array_equal(m.C,models[False].C) and m.mapping==models[False].mapping,'Switch state topology')
    check(all({k:v for k,v in x.items() if k!='closed'}=={k:v for k,v in z.items() if k!='closed'} for x,z in zip(m.components,models[False].components)),'Switch component mapping')
    steady=max(v.verify_steady_probe(c['assemblies']['extwall_Ws']['layers']) for v in models.values());y=np.r_[np.full(N,a.initial_C+273.15),np.zeros(25)];T0=y[:N].copy();energy=np.zeros(5);rows=[];phases={};t=0.;last=None;switch=retry=0;maxerr=maxwall=maxheat=jacerr=0.
    # Check Jacobian on the actual first boundary with a nonsaturated controller and nonuniform window states.
    r,b,w=data[0];bb=dict(b,setpoint=303.15);m=models[r['south_blind']=='down'];ff=m.measured_forcing(bb,w);z=y.copy();z[:7]=303.15-np.linspace(.25,.55,7)*a.cap/a.kp;z[m.oldN:N]=np.linspace(290.,302.,N-m.oldN);v=np.zeros_like(z);v[:7]=np.linspace(-.8,.8,7);v[m.wallcells]=np.linspace(-.3,.3,m.wallcells.stop-m.wallcells.start);v[m.oldN:N]=np.linspace(-.9,.8,N-m.oldN);eps=1e-4;jacerr=float(max(abs(m.jac_probe(0,z,bb,ff)@v-(m.rhs_probe(0,z+eps*v,bb,ff)-m.rhs_probe(0,z-eps*v,bb,ff))/(2*eps))));check(jacerr<1e-5,'G3B Jacobian')
    equilibrium={};steady_reduction={}
    for shut,model in models.items():
        match=next((x for x in data if (x[0]['south_blind']=='down')==shut),None)
        if match is None:continue
        rr,bb,ww=match;bb=dict(bb,outside=293.15,cellar=293.15,attic=293.15,raw=293.15,supply=120.,exhaust=120.,wind_m_s=0.,wind_direction_deg=0.,setpoint=None,power=np.zeros(7),sun=dict.fromkeys(replay.DIR,0.),lw_face=dict.fromkeys(replay.DIR,SIGMA*293.15**4));ww=[{k:('0' if k.endswith('_W') else v) for k,v in x.items()} for x in ww];ff=model.measured_forcing(bb,ww);eq=float(max(abs(model.rhs_probe(0,np.r_[np.full(N,293.15),np.zeros(25)],bb,ff)[:N])));check(eq<1e-8,'Isothermal equilibrium');equilibrium[str(shut)]=eq
        g2b.Convection.config=Transient.config;g2b.Convection.convection_variant='emmel_natural3';base=g2b.Convection(g,c,l,a.cells,shut);steady_reduction[str(shut)]=steady_window_check(model,base,match[1],match[2])
    for r,b,w in data[:a.hours*60//a.minutes]:
        shut=r['south_blind']=='down';check(r['south_blind'] in ('up','down'),'Blind schedule');switch+=int(last is not None and last!=shut);last=shut;m=models[shut];f=m.measured_forcing(b,w);step=int(r['dt_s']);old=y.copy();sol,heat,nretry,ledger=f2b.advance(m,y,b,f,t,step,a.rtol,house+' '+r['interval_end']);y=sol.y[:,-1].copy();d=y[N:];avg=d[19:25]*3600/step;s=m.surf(y[:N],m.with_heat(y,b,f)[0]);err=m.C@(sol.y[:N]-T0[:,None])-3.6e6*(sol.y[N:N+5]+energy[:,None]).sum(axis=0);energy+=d[:5];maxerr=max(maxerr,float(max(abs(err))));retry+=nretry;maxheat=max(maxheat,ledger)
        wallstore=float(m.C[m.wallcells]@(y[m.wallcells]-old[m.wallcells])/m.wallarea);wallerr=wallstore-step*(avg[5]-avg[3]);maxwall=max(maxwall,abs(wallerr));check(abs(wallerr)<.02 and min(y[:N])>200 and max(y[:N])<400,'Wall or temperature gate')
        row={k:r[k] for k in replay.META};row.update(house=house,blind=r['south_blind'],heating_mode=r['heating_mode'],outage_review=r['outage_review'],**{rr+'_mean_C':float(d[5+i]*3600/step) for i,rr in enumerate(replay.ROOMS)},**{rr+'_end_C':float(y[i]-273.15) for i,rr in enumerate(replay.ROOMS)},**{rr+'_heater_mean_W':float(heat[i]) for i,rr in enumerate(replay.ROOMS)},**{f'surface_{i:03d}_end_C':float(x-273.15) for i,x in enumerate(s)},heater_kWh=float(d[0]),storage_change_kWh=float(m.C@(y[:N]-old[:N])/3.6e6),energy_residual_J=float(err[-1]),**{k+'_kWh':float(x) for k,x in zip(('airflow_and_cellar_duct','boundary_convection','exterior_longwave','absorbed_and_transmitted_solar'),d[1:5])},**dict(zip(f2b.KEYS,map(float,avg))),wall_storage_change_J_m2=wallstore,wall_energy_residual_J_m2=wallerr,window_storage_change_kWh=float(m.C[m.oldN:]@(y[m.oldN:N]-old[m.oldN:N])/3.6e6))
        for p in m.components:
            prefix=f"window_{p['window_id']}_{p['kind']}";row.update({prefix+'_'+k+'_end_C':float(y[p[key]]-273.15) for k,key in [('outer','pane_outer_state'),('inner','pane_inner_state'),('blind','blind_state')]});row[prefix+'_exposed_end_C']=float(s[p['outer_surface']]-273.15)
            if not p['closed']:check(abs(y[p['blind_state']]-old[p['blind_state']])<1e-9,'Stowed blind state changed')
        bridge=float(g1.flow(m.bridge_H,np.array([row[k+'_mean_C']+273.15 for k in replay.ROOMS]),b).sum()*step/3.6e6);row['bridge_signed_kWh']=bridge;row['ordinary_boundary_convection_kWh']=float(d[2])-bridge
        rows.append(row);phases[r['phase']]=phases.get(r['phase'],0.)+float(d[0]);t+=step
        if len(rows)%24==0:print(f'{house}: {len(rows)} intervals; living {y[2]-273.15:.3f} C; heater {energy[0]:.3f} kWh',flush=True)
    maxsurf=max(v.max_surface for v in models.values());maxinstant=max(v.max_instant for v in models.values());maxwindow=max(v.max_window_residual for v in models.values());mass=max(v.pressure.max_balance for v in models.values());groupmass=max(v.pressure.max_pressure_residual for v in models.values());check(maxerr<.2 and maxsurf<1e-6 and maxinstant<1e-5 and maxheat<1e-5 and maxwindow<1e-7 and mass<1e-6 and groupmass<1e-6,'G3B conservation gate')
    p=a.output_dir/f'{house}_replay_{a.minutes}min.csv'
    with p.open('w',newline='',encoding='utf-8') as fp:wr=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    return dict(intervals=len(rows),blind_switches=switch,heater_kWh=float(energy[0]),phase_heater_kWh=phases,final_air_C=(y[:7]-273.15).tolist(),max_integrated_energy_J=maxerr,max_surface_W=maxsurf,max_instant_energy_W=maxinstant,max_heater_ledger_W=maxheat,max_wall_residual_J_m2=maxwall,probe_jacobian_max_abs_delta=jacerr,steady_probe_max_abs_delta=steady,retries=retry,wall_mapping=m.mapping,window_mapping_open=models[False].components,window_mapping_closed=models[True].components,window_state_count=N-m.oldN,isothermal_max_derivative_K_s=equilibrium,dark_steady_reduction_max_K=steady_reduction,max_window_instant_energy_residual_W=maxwindow,max_mass_residual_m3_h=mass,max_group_residual_m3_h=groupmass,file=p.name,sha256=legacy.sha(p))

def verify_window_outputs(rows,rep):
    maps={False:rep['window_mapping_open'],True:rep['window_mapping_closed']};previous={}
    for row in rows:
        closed=row['blind']=='down';check(row['blind'] in ('up','down'),'Invalid blind flag')
        for p in maps[closed]:
            prefix=f"window_{p['window_id']}_{p['kind']}";v={k:float(row[prefix+'_'+k+'_end_C']) for k in ('outer','inner','blind','exposed')};check(all(np.isfinite(x) and -73.15<x<126.85 for x in v.values()),'Window output range');check(abs(v['exposed']-v['blind' if p['closed'] else 'outer'])<1e-10 and abs(v['exposed']-float(row[f"surface_{p['outer_surface']:03d}_end_C"]))<1e-10 and abs(v['inner']-float(row[f"surface_{p['inner_surface']:03d}_end_C"]))<1e-10,'Exposed/inner mapping mismatch')
            if not p['closed']:check(abs(v['blind']-previous.get(prefix,20.))<1e-8,'Stowed blind temperature discontinuity')
            previous[prefix]=v['blind']
        check(np.isfinite(float(row['window_storage_change_kWh'])),'Nonfinite window storage')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',required=True,type=Path);p.add_argument('--archive',required=True,type=Path);p.add_argument('--minutes',type=int,choices=(60,10),default=60);p.add_argument('--smoke',action='store_true');a=p.parse_args();r=a.root;check(legacy.sha(a.archive)==f1.ARCHIVE,'Source archive mismatch');hours=2 if a.smoke else 888
    o=SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')},frame_cap=15000.,blind_cap=2700.);oldid=legacy.identities(o);cfg=legacy.settings(16,a.minutes);legacy.self_test();g3a.fixture()
    prior=legacy.read(r/'audit/Annex58_EP07G2B_emmel_natural3.json');pid=prior['identity'];check(prior['hours']==888 and prior['status']==g2b.STATUS and prior['variant']=='emmel_natural3','Completed G2B required');check(all(pid[k]==oldid[k] for k in ('inputs','consumed_tables','environment')) and all(pid['scripts'].get(k)==v for k,v in oldid['scripts'].items()),'G2B lineage mismatch');check(all(legacy.sha(Path(__file__).with_name(k))==v for k,v in pid['scripts'].items()),'G2B script mismatch')
    comp=legacy.read(r/'audit/Annex58_EP07G3A_transient_windows.json');check(comp['status']==g3a.STATUS and comp['script_sha256']==legacy.sha(Path(g3a.__file__)) and all(legacy.sha(r/k)==v for k,v in comp['input_hashes'].items()),'G3A lineage mismatch')
    newid={**pid,'scripts':{**pid['scripts'],Path(__file__).name:legacy.sha(Path(__file__)),Path(g3a.__file__).name:legacy.sha(Path(g3a.__file__))},'integration':'G3B_dynamic_surface_states_v1','frame_capacity_J_m2K':o.frame_cap,'blind_capacity_J_m2K':o.blind_cap,'blind_gap_W_m2K':5.,'G3A_manifest_sha256':legacy.sha(r/'audit/Annex58_EP07G3A_transient_windows.json')}
    dest=r/('windows_g3b_smoke' if a.smoke else 'windows_g3b');dest.mkdir(exist_ok=True);o.output_dir=dest;name=('hourly' if a.minutes==60 else 'native10')+'_n16_transient';reports={};preds={};bases={};comparison={};g2hash={};hourly={};resolution={}
    if a.minutes==10 and not a.smoke:
        hrep=legacy.read(r/'audit/Annex58_EP07G3B_60min.json');check(hrep['identity']==newid and hrep['status']==STATUS and hrep['hours']==888,'Complete G3B hourly required for native comparison')
    for h in f1.HOUSES:
        bm,br=legacy.read_case(r/'convection_g2b/hourly_n16_emmel_natural3'/h,pid,legacy.settings(16),h,888);check(bm['report']==prior['reports'][h],'G2B report mismatch');bases[h]=br[:hours];g2hash[h]=bm['report']['sha256'];orig=replay.simulate;replay.simulate=simulate
        try:nm,nr=legacy.run_case(o,newid,name,cfg,h,hours)
        finally:replay.simulate=orig
        reports[h]=nm['report'];check(reports[h]['window_state_count']==42 and reports[h]['max_wall_residual_J_m2']<.02 and reports[h]['max_window_instant_energy_residual_W']<1e-7,'G3B integrity');verify_window_outputs(nr,reports[h]);preds[h]=nr;comparison[h]=legacy.compare(bases[h],nr,60,a.minutes);check(comparison[h]['all']['surface_endpoint_max_K']>1e-3,'Transient windows inactive');print(h,'window state count',reports[h]['window_state_count'],'energy residual J',reports[h]['max_integrated_energy_J'],flush=True)
        if a.minutes==10 and not a.smoke:
            hm,hr=legacy.read_case(dest/'hourly_n16_transient'/h,newid,legacy.settings(16),h,hours);check(hm['report']==hrep['reports'][h],'G3B hourly report mismatch');verify_window_outputs(hr,hm['report']);hourly[h]=hr;resolution[h]=legacy.compare(hr,nr,60,10)
            # Like-for-like exposed proxy at common hourly endpoints. Blind state schedule is checked separately.
            nrend=nr[5::6];check(all(x['blind']==z['blind'] and x['interval_end']==z['interval_end'] for x,z in zip(hr,nrend)),'Window endpoint alignment');windowstats={}
            for k in [f'window_{i}_{kind}_exposed_end_C' for i in range(1,8) for kind in ('glass','frame')]:
                delta=np.array([float(z[k])-float(x[k]) for x,z in zip(hr,nrend)]);windowstats[k]=dict(max_K=float(max(abs(delta))),RMS_K=float(np.sqrt(np.mean(delta**2))))
            resolution[h]['exposed_window_endpoint_diagnostics']=windowstats
    man=legacy.read(o.prepared/'manifest.json');scores={};obs={};obsh={};common={};baseobs={}
    for h in f1.HOUSES:
        ob,obsh[h]=f1.read_observations(o.prepared,man,h,a.minutes);obs[h]=ob[:hours*60//a.minutes];ho,hh=f1.read_observations(o.prepared,man,h,60);check(prior['observation_sha256'][h]==hh,'G2B observation provenance');baseobs[h]=ho[:hours]
        scores[h]=dict(G2B=f1.score(bases[h],baseobs[h],60,h),G3B=f1.score(preds[h],obs[h],a.minutes,h),wall_G2B=f2b.score(bases[h],baseobs[h],h,60),wall_G3B=f2b.score(preds[h],obs[h],h,a.minutes))
        if hourly:common[h]=f1.common_hourly_temperature(hourly[h],preds[h],baseobs[h],h)
        for ph,s in scores[h]['G3B'].items():
            bs=scores[h]['G2B'][ph];print(f"{h} {ph}: all-room RMSE {bs['temperature_K_equal_room_weight']['RMSE']:.3f} -> {s['temperature_K_equal_room_weight']['RMSE']:.3f} K; living RMSE {bs['per_room_K']['living']['RMSE']:.3f} -> {s['per_room_K']['living']['RMSE']:.3f} K; heater {s['heating']['predicted_kWh']:.3f}/{s['heating']['observed_kWh']:.3f} kWh");print('  Wall RMSE (outer, inner, BL1):',[(round(scores[h]['wall_G2B'][ph]['metrics'][k]['RMSE'],3),round(scores[h]['wall_G3B'][ph]['metrics'][k]['RMSE'],3)) for k in f2b.KEYS[:3]])
    status='PASS_G3B_smoke_not_qualified' if a.smoke else STATUS;result=dict(status=status,hours=hours,minutes=a.minutes,identity=newid,G2B_sha256=g2hash,observation_sha256=obsh,reports=reports,comparisons_to_hourly_G2B=comparison,scores=scores,paired=dict(G2B=f1.paired(bases,baseobs,60),G3B=f1.paired(preds,obs,a.minutes)),G3B_resolution=resolution,common_hourly_temperature=common,notes=['42 finite-capacity states, 28 existing surface IDs bind to active exposed and interior states; other 95 surfaces algebraic. Entrance glass insert remains massless. Separate blind proxy for each glass/frame area; insulated stowed state retained, no housing exchange or energy reset.','Glass resistance includes edge once. Effective blind gap 5 W/m2K, frame and blind capacities assumed from G3A; nonlinear external emission and interior radiosity retained. No separate gas-gap radiation/convection or detailed frame gradients.','Optical inputs and heater radiant allocation unchanged; closed outer-pane absorption transferred to its own thermal state. Observations read only after complete predictions.','Native vs hourly G2B includes physical model and boundary resolution differences; G3B resolution and common-hourly metrics isolate the forcing resolution within this candidate. No empirical acceptance criteria, no fitting, no independent window targets or native spatial qualification.'])
    path=dest/f'summary_{a.minutes}min.json' if a.smoke else r/'audit'/f'Annex58_EP07G3B_{a.minutes}min.json';legacy.write(path,result);print(status);print('Saved:',path)
if __name__=='__main__':main()
