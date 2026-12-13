#!/usr/bin/env python3
"""EP07-G2A: measured n50 constrained airflow sensitivity on the G1 model; not calibration."""
import argparse,csv,math,hashlib,zipfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.optimize import brentq
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay
import assess_ep07f_empirical as f1
import assess_ep07f2b_coupled_wall as f2b
import assess_ep07g1_bridges as g1
import benchmark_ep07e2_airflow as af
check=legacy.check
ROOMS=tuple(replay.ROOMS); IDX=af.IDX
N50={'N2':1.62,'O5':1.54}; CLUSTER_N50={'N2':2.2,'O5':2.3}
GROUPS=(('kitchen',),('lobby',),('bedroom',),('living','corridor','bath','child'))
ANGLES={'N':0.,'E':90.,'S':180.,'W':270.}
VARIANTS={'wind_stack':(.65,.6),'stack_only':(.65,0.),'wind_full':(.65,1.),'exponent_05':(.5,.6),'exponent_075':(.75,.6)}
SPEC='Supplementary_files/Empirical_Modelling_Specification_200514.pdf'
SPEC_SHA='f9a9bd5dd6dc447562f909ec3bc53d5b489d1f5c71b5da90e541883ef9161e6e'
STATUS='PASS_G2A_leakage_sensitivity_scoring_accuracy_not_qualified'

def register(g,house,variant):
    n,wind=VARIANTS[variant]; vol={r:g['rooms'][r]['air_volume_candidate_m3'] for r in ROOMS};V=sum(vol.values());q50=N50[house]*V;A=sum(x['gross_internal_face_m2'] for x in g['external_faces']);rows=[]
    for f in g['external_faces']:
        for z in (-.4*2.495,.4*2.495):
            rows.append(dict(room=f['room'],facade=f['facade'],height_relative_to_midplane_m=z,flow_coefficient_m3_h_Pa_n=q50/50**n*f['gross_internal_face_m2']/A/2))
    check(abs(sum(x['flow_coefficient_m3_h_Pa_n'] for x in rows)*50**n-q50)<1e-10,'n50 normalization')
    return dict(house=house,variant=variant,source_spec_sha256=SPEC_SHA,whole_ground_floor_n50_1_h=N50[house],postexperiment_cluster_n50_1_h=CLUSTER_N50[house],preliminary_O5_cluster_n50_1_h=2.49,volume_candidate_m3=V,volume_by_room_m3=vol,Q50_m3_h=q50,exponent=n,local_wind_multiplier=wind,reference_density_kg_m3=af.RHO,groups=[list(x) for x in GROUPS],links=rows,notes=['Whole floor test sets aggregate C only. Postexperiment cluster tests may include sealed interzone leakage; not used as additive leakage or local allocation.','All measured leakage treated as equivalent exterior paths, allocated by gross facade area and equally between two heights. Cellar and attic leakage included in measured n50 but not separately identified; outdoor-equivalent approximation.','Patio door excluded from blower-door measurement; no unmeasured extra leakage added. Sealed rooms isolated; four open rooms share pressure, mechanical imbalance handled by pressure balance.','Pressure coefficients are assumed: Cp=-0.3+0.9*max(0,cos(theta))^2; wind direction assumed meteorological from north clockwise; 10m wind multiplied by scenario factor. No site wind pressure calibration.','Constant density sensible enthalpy, no humidity, pressure coupling to open door buoyancy approximated by superposition.'])

class Pressure:
    def __init__(self,reg):
        self.reg=reg;self.n=reg['exponent'];self.wind=reg['local_wind_multiplier'];self.groups=[];self.max_balance=0.;self.max_pressure_residual=0.
        for group in GROUPS:
            links=[x for x in reg['links'] if x['room'] in group];ids=np.array([IDX[r] for r in group]);v=np.array([reg['volume_by_room_m3'][r] for r in group]);self.groups.append((ids,v/v.sum(),np.array([IDX[x['room']] for x in links]),np.array([x['flow_coefficient_m3_h_Pa_n'] for x in links]),np.array([x['height_relative_to_midplane_m'] for x in links]),np.array([ANGLES[x['facade']] for x in links])))
    def edges(self,T,b):
        s,e=b['supply'],b['exhaust'];check(s>=0 and e>=0 and math.isfinite(b['wind_m_s']) and b['wind_m_s']>=0 and math.isfinite(b['wind_direction_deg']),'Invalid weather/flow');out=b['outside'];wind=self.wind*b['wind_m_s'];direction=b['wind_direction_deg'];mech=np.zeros(7);mech[IDX['living']]=s;mech[IDX['bath']]=mech[IDX['child']]=-e/2;edges=[('supply','living',s),('bath','outdoor',e/2),('child','outdoor',e/2)];net=mech.copy();qin=qout=0.;press=[]
        for ids,weights,rooms,C,z,az in self.groups:
            tin=float(weights@T[ids]);delta_rho=af.RHO*(out-tin)/((out+tin)/2);cp=-.3+.9*np.maximum(0.,np.cos(np.deg2rad(az-direction)))**2;drive=.5*af.RHO*wind**2*cp+delta_rho*af.GRAV*z;im=float(mech[ids].sum());
            def flows(p):
                d=drive-p;return C*np.sign(d)*abs(d)**self.n
            def residual(p):return float(flows(p).sum()+im)
            margin=(abs(im)/C.sum())**(1/self.n)+1.;lo=float(drive.min()-margin);hi=float(drive.max()+margin);p=brentq(residual,lo,hi,xtol=1e-13,rtol=1e-14);q=flows(p);r=abs(float(q.sum()+im));self.max_pressure_residual=max(self.max_pressure_residual,r);check(r<1e-6,'Pressure group mass closure');press.append(p)
            for i,f in zip(rooms,q):
                net[i]+=f
                if f>=0:edges.append(('outdoor',ROOMS[i],float(f)));qin+=f
                else:edges.append((ROOMS[i],'outdoor',float(-f)));qout-=f
        # Directed net doorway transport on the open-room tree; symmetric buoyancy added separately.
        def move(i,j,v):
            if v>=0:edges.append((i,j,float(v)))
            else:edges.append((j,i,float(-v)))
        for leaf in ('bath','child'):
            v=net[IDX[leaf]];move(leaf,'corridor',v);net[IDX['corridor']]+=v;net[IDX[leaf]]=0.
        v=net[IDX['corridor']];move('corridor','living',v);net[IDX['living']]+=v;net[IDX['corridor']]=0.
        mass=float(np.max(abs(af.balance(edges))));self.max_balance=max(self.max_balance,mass);check(mass<1e-6 and abs(qin-qout+s-e)<1e-6,'Room airflow mass closure')
        return edges,float(qin),float(qout),press
    def air(self,T,b,dim):
        tc=T[:7]-273.15;edges,*_=self.edges(T,b);ts,qc,qk=af.duct(b['raw']-273.15,b['cellar']-273.15,tc[IDX['kitchen']],b['supply'],1.,6.);q,ex=af.energy(tc,edges+af.exchange_edges(tc,dim,.65),ts,b['outside']-273.15);q[IDX['kitchen']]+=qk;_,raw=af.energy(tc,edges,b['raw']-273.15,b['outside']-273.15);check(abs(q.sum()-(raw-qc))<1e-8,'Pressure network enthalpy closure');return q,raw-qc

def baseline_air_external(T,b):
    tc=T[:7]-273.15;ed=af.mechanical(b['supply'],b['exhaust']);_,qc,_=af.duct(b['raw']-273.15,b['cellar']-273.15,tc[IDX['kitchen']],b['supply'],1.,6.);_,raw=af.energy(tc,ed,b['raw']-273.15,b['outside']-273.15);return raw-qc

class Leakage(g1.Bridges):
    variant='mapped';config=None;instances=[]
    def __init__(self,g,c,l,n,closed=False):
        super().__init__(g,c,l,n,closed);self.pressure=Pressure(self.config);self.instances.append(self.pressure)
    def air(self,T,b):
        check(b['duct']=='physical','G2A requires physical duct');return self.pressure.air(T,b,self.dim)

def weather_data(o,minutes):
    p=legacy.read(o.prepared/'manifest.json');name=f'weather_{minutes}min.csv';return replay.csv_rows(o.prepared/name,p['files'][name]['sha256'])
def add_weather(data,weather):
    for (r,b,_),z in zip(data,weather):
        check(r['interval_end']==z['interval_end'],'Wind timestamp mismatch');b['wind_m_s']=replay.num(z,'wind_m_s');b['wind_direction_deg']=replay.num(z,'wind_direction_deg')

def simulate(g,c,l,data,a,house):
    add_weather(data,weather_data(a,a.minutes));reg=register(g,house,a.leakage_variant);Leakage.config=reg;Leakage.instances=[];old=f2b.Probe;f2b.Probe=Leakage
    try:rep=f2b.simulate(g,c,l,data,a,house)
    finally:f2b.Probe=old
    p=a.output_dir/rep['file'];rows=f1.csv_rows(p);pressure=Pressure(reg);H=np.asarray(g1.register(g,c,'mapped')['room_boundary_H_W_K']);stats={};maxsplit=0.
    for row,(r,b,w) in zip(rows,data):
        check(row['interval_end']==r['interval_end'],'G2A export alignment');T=np.array([float(row[x+'_mean_C'])+273.15 for x in ROOMS]);dt=int(row['dt_s']);q=g1.flow(H,T,b);bridge=float(q.sum()*dt/3.6e6);baseline=baseline_air_external(T,b)*dt/3.6e6;actual=float(row['airflow_and_cellar_duct_kWh']);delta=actual-baseline;_,qin,qout,press=pressure.edges(T,b);row.update(bridge_signed_kWh=bridge,ordinary_boundary_convection_kWh=float(row['boundary_convection_kWh'])-bridge,baseline_airflow_at_new_state_kWh=baseline,leakage_net_increment_kWh=delta,diagnostic_infiltration_at_mean_state_m3_h=qin,diagnostic_exfiltration_at_mean_state_m3_h=qout,diagnostic_pressure_groups_Pa=';'.join(str(x) for x in press));ph=stats.setdefault(row['phase'],dict(hours=0.,bridge_signed_kWh=0.,leakage_net_increment_kWh=0.,diagnostic_inflow_m3=0.,diagnostic_outflow_m3=0.));ph['hours']+=dt/3600;ph['bridge_signed_kWh']+=bridge;ph['leakage_net_increment_kWh']+=delta;ph['diagnostic_inflow_m3']+=qin*dt/3600;ph['diagnostic_outflow_m3']+=qout*dt/3600;maxsplit=max(maxsplit,abs(actual-baseline-delta))
    for ph in stats.values():ph['diagnostic_mean_infiltration_ACH']=ph['diagnostic_inflow_m3']/ph['hours']/reg['volume_candidate_m3']
    with p.open('w',encoding='utf-8',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    rep.update(sha256=legacy.sha(p),leakage_register=reg,phase_airflow=stats,diagnostic_max_mass_residual_m3_h=pressure.max_balance,solver_max_mass_residual_m3_h=max(x.max_balance for x in Leakage.instances),solver_max_group_residual_m3_h=max(x.max_pressure_residual for x in Leakage.instances),max_air_ledger_split_kWh=maxsplit);return rep

def self_test(g,c,l):
    from scipy.integrate import solve_ivp
    results={};b=dict(outside=283.15,cellar=288.15,raw=288.15,supply=120.,exhaust=120.,wind_m_s=4.,wind_direction_deg=270.,duct='physical');dim,vol=af.dims_and_volumes(g)
    for house in f1.HOUSES:
        for variant in VARIANTS:
            reg=register(g,house,variant);p=Pressure(reg);T=np.full(7,293.15);eq=dict(b,outside=293.15,cellar=293.15,raw=293.15,wind_m_s=0.);ed,qi,qo,_=p.edges(T,eq);check(qi+qo<1e-7,'No-drive flow');q,x=p.air(T,eq,dim);check(max(abs(q))<1e-8 and abs(x)<1e-8,'Isothermal equilibrium');
            for s,e in ((120.,120.),(118.,120.),(122.,120.),(0.,120.),(120.,0.)):
                bb=dict(b,supply=s,exhaust=e);ed,qi,qo,pr=p.edges(T,bb);check(abs(qi-qo+s-e)<1e-6 and max(abs(af.balance(ed)))<1e-6,'Mass balance fixture');q,x=p.air(T,bb,dim);check(abs(q.sum()-x)<1e-8,'Enthalpy fixture')
            # Independent symmetric two-opening stack solution (each group, no mechanical pressure drive).
            if variant=='stack_only':
                bb=dict(b,supply=0.,exhaust=0.);_,qi,qo,pr=p.edges(T,bb);drive=af.RHO*(T[0]-bb['outside'])/((T[0]+bb['outside'])/2)*af.GRAV*.4*2.495;ref=reg['Q50_m3_h']/2*(drive/50)**reg['exponent'];check(abs(qi-ref)<1e-8 and abs(qo-ref)<1e-8 and max(abs(np.asarray(pr)))<1e-9,'Analytic two-height stack fixture')
            results[house+'_'+variant]=dict(Q50_m3_h=reg['Q50_m3_h'],max_mass_residual_m3_h=p.max_balance)
    # Prove actual dynamic RHS uses the new air path on top of G1 and conserves energy.
    Leakage.config=register(g,'N2','wind_stack');m=Leakage(g,c,l,2,False);base=g1.Bridges(g,c,l,2,False);y=np.r_[m.initial()[:len(m.C)],np.zeros(25)];y[:7]=np.linspace(296.,300.,7);bb=dict(b,attic=290.,setpoint=303.15,kp=1000.,cap=2000.,power=np.zeros(7));f=m.forcing(g1.replay_boundary());N=len(m.C);r=m.rhs_probe(0,y,bb,f);rb=base.rhs_probe(0,y,bb,f);check(max(abs(r[:7]-rb[:7]))>1e-6,'Leakage not inserted');check(abs(m.C@(r[:N]-rb[:N])-(r[N:N+5]-rb[N:N+5]).sum()*3.6e6)<1e-7,'Coupled leakage energy closure');v=np.zeros_like(y);v[:7]=np.linspace(-.5,.7,7);eps=1e-4;J=m.jac_probe(0,y,bb,f);fd=(m.rhs_probe(0,y+eps*v,bb,f)-m.rhs_probe(0,y-eps*v,bb,f))/(2*eps);err=float(max(abs(J@v-fd)));check(err<1e-5,'Coupled Jacobian fixture');results['coupled_directional_J_error']=err;print('PASS_G2A_pressure_mass_enthalpy_and_coupling_self_tests',flush=True);return results

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',required=True,type=Path);p.add_argument('--archive',required=True,type=Path);p.add_argument('--variant',choices=VARIANTS,default='wind_stack');p.add_argument('--smoke',action='store_true');a=p.parse_args();r=a.root;check(legacy.sha(a.archive)==f1.ARCHIVE,'Source archive mismatch');
    with zipfile.ZipFile(a.archive) as z:check(hashlib.sha256(z.read(SPEC)).hexdigest()==SPEC_SHA,'Specification mismatch')
    o=SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')},leakage_variant=a.variant);g,c,l=map(legacy.read,(o.geometry,o.construction,o.longwave/'manifest.json'));oldid=legacy.identities(o);cfg=legacy.CASES['hourly_n16'];test=self_test(g,c,l);hours=2 if a.smoke else 888;dest=r/('leakage_g2a_smoke' if a.smoke else 'leakage_g2a');dest.mkdir(exist_ok=True);o.output_dir=dest
    prior=legacy.read(r/'bridges_g1_smoke/summary_mapped.json' if a.smoke else r/'audit/Annex58_EP07G1_mapped.json');check(prior['hours']==hours and prior['variant']=='mapped' and prior['status']==('PASS_G1_smoke_not_qualified' if a.smoke else 'PASS_G1_bridge_sensitivity_scoring_accuracy_not_qualified'),'G1 mapped result required');pid=prior['identity'];check(all(pid[k]==oldid[k] for k in ('inputs','consumed_tables','environment')) and all(pid['scripts'].get(k)==v for k,v in oldid['scripts'].items()),'G1 lineage mismatch');check(all(legacy.sha(Path(__file__).with_name(k))==v for k,v in pid['scripts'].items()),'G1 script mismatch');check(prior['register']==g1.register(g,c,'mapped'),'Bridge register mismatch');regs={h:register(g,h,a.variant) for h in f1.HOUSES};newid={**pid,'scripts':{**pid['scripts'],Path(__file__).name:legacy.sha(Path(__file__))},'integration':'G2A_pressure_network_v1','leakage_variant':a.variant,'leakage_registers':regs};preds={};bases={};reports={};comparison={};g1hash={}
    for h in f1.HOUSES:
        bm,br=legacy.read_case(r/('bridges_g1_smoke' if a.smoke else 'bridges_g1')/'hourly_n16_mapped'/h,pid,cfg,h,hours);check(bm['report']==prior['reports'][h],'G1 report mismatch');orig=replay.simulate;replay.simulate=simulate
        try:nm,nr=legacy.run_case(o,newid,'hourly_n16_'+a.variant,cfg,h,hours)
        finally:replay.simulate=orig
        reports[h]=nm['report'];check(reports[h]['leakage_register']==regs[h] and reports[h]['max_wall_residual_J_m2']<.02 and reports[h]['solver_max_mass_residual_m3_h']<1e-6 and reports[h]['solver_max_group_residual_m3_h']<1e-6,'G2A integrity');preds[h]=nr;bases[h]=br;g1hash[h]=bm['report']['sha256'];comparison[h]=legacy.compare(br,nr,60,60);check(comparison[h]['all']['air_endpoint_max_K']>1e-3,'Leakage not active');print(h,'phase leakage diagnostics:',reports[h]['phase_airflow'],flush=True)
    extra={}
    if a.smoke:
        q=SimpleNamespace(**vars(o));q.__dict__.update(cfg,houses=list(f1.HOUSES));gg,cc,ll,series=replay.load_inputs(q);weather=weather_data(q,60)
        for h in f1.HOUSES:
            add_weather(series[h],weather);Leakage.config=regs[h];extra[h]=[]
            rolbs=[x for x in series[h] if x[0]['phase']=='ROLBS']
            for record,b,w in (rolbs[0],max(rolbs,key=lambda x:x[1]['wind_m_s'])):
                m=Leakage(gg,cc,ll,16,record['south_blind']=='down');N=len(m.C);y=np.r_[np.full(N,298.15),np.zeros(25)];f=m.measured_forcing(b,w);step=int(record['dt_s']);sol,heat,nretry,ledger=f2b.advance(m,y,b,f,0.,step,q.rtol,h+' ROLBS smoke');z=sol.y[:,-1];v=z[N+19:N+25]*3600/step;wall=float(m.C[m.wallcells]@(z[m.wallcells]-y[m.wallcells])/m.wallarea)-step*(v[5]-v[3]);energy=float(np.max(abs(m.C@(sol.y[:N]-y[:N,None])-3.6e6*sol.y[N:N+5].sum(axis=0))));check(abs(wall)<.02 and energy<.2 and max(abs(heat-b['power']))<1e-5,'Actual ROLBS leakage fixture');extra[h].append(dict(interval_end=record['interval_end'],blind=record['south_blind'],wind_10m_m_s=b['wind_m_s'],heater_max_delta_W=float(max(abs(heat-b['power']))),wall_residual_J_m2=wall,energy_residual_J=energy,max_mass_residual_m3_h=m.pressure.max_balance,retries=nretry));print(h,'ROLBS smoke:',extra[h][-1],flush=True)
    man=legacy.read(o.prepared/'manifest.json');scores={};obs={};obsh={}
    for h in f1.HOUSES:
        ob,obsh[h]=f1.read_observations(o.prepared,man,h,60);check(prior['observation_sha256'][h]==obsh[h],'Observation provenance');obs[h]=ob[:hours];scores[h]=dict(G1=f1.score(bases[h],obs[h],60,h),G2A=f1.score(preds[h],obs[h],60,h),wall_G1=f2b.score(bases[h],obs[h],h,60),wall_G2A=f2b.score(preds[h],obs[h],h,60));
        for ph,s in scores[h]['G2A'].items():
            bs=scores[h]['G1'][ph];print(f"{h} {ph}: all-room RMSE {bs['temperature_K_equal_room_weight']['RMSE']:.3f} -> {s['temperature_K_equal_room_weight']['RMSE']:.3f} K; living RMSE {bs['per_room_K']['living']['RMSE']:.3f} -> {s['per_room_K']['living']['RMSE']:.3f} K; heater {s['heating']['predicted_kWh']:.3f}/{s['heating']['observed_kWh']:.3f} kWh");print('  Wall RMSE (outer, inner, BL1):',[(round(scores[h]['wall_G1'][ph]['metrics'][k]['RMSE'],3),round(scores[h]['wall_G2A'][ph]['metrics'][k]['RMSE'],3)) for k in f2b.KEYS[:3]])
    status='PASS_G2A_smoke_not_qualified' if a.smoke else STATUS;result=dict(status=status,hours=hours,identity=newid,registers=regs,self_tests=test,actual_ROLBS_smoke=extra,G1_sha256=g1hash,observation_sha256=obsh,reports=reports,comparisons=comparison,scores=scores,paired=dict(G1=f1.paired(bases,obs,60),G2A=f1.paired(preds,obs,60)),notes=['Pressure network replaces baseline mechanical imbalance compensation; does not add it again.','Leakage net increment is exact integrated total airflow ledger minus original airflow evaluated at new interval mean state, linear at fixed inputs; it includes changes in exhaust routing and is not pure gross infiltration enthalpy.','Flow and pressure exports are diagnostics evaluated at interval-average state, not integrated airflow.','All leakage treated as equivalent exterior exchange; no measured path distribution, no calibration. New model not independently mesh-qualified.'])
    path=dest/f'summary_{a.variant}.json' if a.smoke else r/'audit'/f'Annex58_EP07G2A_{a.variant}.json';legacy.write(path,result);print(status);print('Saved:',path)
if __name__=='__main__':main()
