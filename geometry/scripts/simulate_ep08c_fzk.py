#!/usr/bin/env python3
"""EP08C: civilian building thermal demonstration with synthetic forcing, not validation."""
import argparse, csv, json, math, os, tempfile
from pathlib import Path
import numpy as np
from scipy.linalg import solve, cho_factor, cho_solve
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix
import compile_ep08b_fzk_network as b8

SIG=5.670374419e-8
STATUS='PASS_EP08C_nonlinear_synthetic_building_screen_not_validation'
LEDGER=('outdoor_convection','outdoor_longwave','ground_proxy','solar_surface_absorption','solar_transmission','ventilation','heating')
COEFF=((5.15,.81),(3.34,.84),(4.78,.71),(4.05,.77),(3.54,.76)) # EP07 G2B
check=b8.check

def same(a,b):
    if isinstance(a,dict): return isinstance(b,dict) and set(a)==set(b) and all(same(v,b[k]) for k,v in a.items())
    if isinstance(a,list): return isinstance(b,list) and len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
    if isinstance(a,(int,float)) and not isinstance(a,bool): return isinstance(b,(int,float)) and math.isclose(a,b,abs_tol=1e-9,rel_tol=1e-10)
    return a==b

def read_network(root):
    path=root/'geometry/processed/EP08B_FZK_candidate_network.json';d=b8.read(path)
    check(d['status']==b8.STATUS and d['cells_per_mapped_layer']==16 and d['scenario']=='lightweight_cast','Expected verified EP08B N16 default')
    fresh=b8.compile_network(root,d['scenario'],16)
    check(same(fresh,{k:v for k,v in d.items() if k!='verification'}),'EP08B network or source lineage differs from recompilation')
    check(d['verification']['max_24h_energy_residual_J']<.02,'EP08B regression not passed')
    return d,b8.sha(path)

def sun(hour,latitude=49.033):
    # Idealized equinox, local solar time. Vector components east,north,up.
    a=math.radians(latitude); w=math.pi*(hour-12)/12
    return np.array([-math.sin(w),-math.sin(a)*math.cos(w),math.cos(a)*math.cos(w)])

def weather(hour,heating=True):
    h=hour%24; s=sun(h); daylight=max(0.,float(s[2])); lit=daylight>1e-10
    dni=650. if lit else 0.; dhi=90. if lit else 0.; tout=273.15+8+5*math.cos(2*math.pi*(h-15)/24)
    return dict(hour=hour,outdoor_K=tout,ground_K=283.15,sky_K=tout-10,wind_m_s=3+1.5*math.sin(2*math.pi*h/24),wind_direction_deg=(220+60*math.sin(2*math.pi*h/24))%360,sun=s.tolist(),dni=dni,dhi=dhi,ghi=dni*daylight+dhi,ach=.6,heat=heating)

def irradiance(az,tilt,w):
    a,t=map(math.radians,(az,tilt)); normal=np.array([math.sin(t)*math.sin(a),math.sin(t)*math.cos(a),math.cos(t)])
    s=np.array(w['sun']); direct=w['dni']*max(0.,float(normal@s)) if s[2]>0 else 0.
    return direct+w['dhi']*(1+math.cos(t))/2+.2*w['ghi']*(1-math.cos(t))/2

def ext_h(az,tilt,w):
    v=w['wind_m_s']; check(v>=0 and math.isfinite(v),'Invalid wind')
    if tilt<60: return 3+4*v # assumed roof convection; not EmmelVertical
    theta=abs((w['wind_direction_deg']-az+180)%360-180);a,n=COEFF[int(np.searchsorted([22.5,67.5,112.5,157.5],theta,side='left'))]
    return 3+a*v**n

class Model:
    def __init__(self,d,cells=16,linear=False,window_capacity=15000.):
        self.linear=linear; self.z=d['zones']; self.nz=len(self.z);self.zone_index={z['guid']:i for i,z in enumerate(self.z)}
        self.volume=np.array([z['volume_m3'] for z in self.z]); C=[z['air_capacity_J_K'] for z in self.z]
        self.surface_ids=[s['id'] for s in d['thermal_surface_nodes']]; self.surface={}; self.paths=d['paths']; self.groups=[[] for _ in self.z];self.exterior=[];self.ground=[]; self.dynamic_windows=[];edges=[]
        surfaces={s['step_id']:s for s in d['boundary_surfaces']}
        for p in self.paths:
            if p['candidate_storage_layers']:
                l=p['candidate_storage_layers'][0]; start=len(C); C.extend([l['capacity_J_K']/cells]*cells); pids=list(range(start,len(C))); edges.append((p,pids))
            else: edges.append((p,[]))
        if not linear:
            check(window_capacity>0,'Window capacity must be positive')
            for p in self.paths:
                if p['element_class']=='IfcWindow':
                    for sid in p['surface_ids']:
                        self.surface[sid]=len(C);self.dynamic_windows.append(len(C));C.append(p['area_m2']*window_capacity/2)
        self.C=np.array(C);self.N=len(C)
        for sid in self.surface_ids:
            if sid not in self.surface:self.surface[sid]=self.N+len(self.surface)-len(self.dynamic_windows)
        self.M=self.N+len(self.surface_ids)-len(self.dynamic_windows)
        self.L=np.zeros((self.M,self.M));self.area=np.zeros(self.M);self.eps=np.zeros(self.M)
        def link(i,j,g):
            check(g>0 and math.isfinite(g),'Invalid conductance');self.L[i,i]+=g;self.L[j,j]+=g;self.L[i,j]-=g;self.L[j,i]-=g
        for p,ids in edges:
            a=self.zone_index[p['zone_a']];b=self.zone_index.get(p['zone_b_or_reservoir']);A=p['area_m2'];left,right=[self.surface[s] for s in p['surface_ids']];window=p['element_class']=='IfcWindow'
            self.area[[left,right]]=A;self.eps[[left,right]]=.84 if window else .9
            for i,z,film in [(left,a,p['reference_film_R_m2K_W'][0])]+([(right,b,p['reference_film_R_m2K_W'][1])] if b is not None else []):
                self.groups[z].append(i);g=A/film if linear else 3*A; link(i,z,g)
            if ids:
                g=A*cells/p['material_R_m2K_W'];chain=[left]+ids+[right]
                for j,(i,k) in enumerate(zip(chain,chain[1:])):link(i,k,g*(2 if j in (0,cells) else 1))
            else:link(left,right,A/p['core_R_m2K_W'])
            if b is None:
                if p['zone_b_or_reservoir']=='ground_proxy':self.ground.append((right,A/(p['reference_film_R_m2K_W'][1]+p['reservoir_extra_R_m2K_W'])))
                else:
                    check(p['zone_b_or_reservoir']=='outdoor','Unknown reservoir'); s=surfaces[p['boundary_step_ids'][0]];az=s['candidate_azimuth_from_ifc_north_deg'];tilt=s['candidate_tilt_from_up_deg'];check(az is not None and tilt is not None,'Missing exterior orientation')
                    self.exterior.append((right,left,a,A,az,tilt,window,A/p['reference_film_R_m2K_W'][1]))
        check(len(self.surface)==104 and len(set(self.surface.values()))==104 and len(self.exterior)==29 and len(self.ground)==6,'Network inventory')
        self.group_data=[];self.algebraic_groups=[]
        for group in self.groups:
            ix=np.array(group); ae=self.area[ix]*self.eps[ix]; R=np.outer(ae,ae)/ae.sum()-np.diag(ae);self.group_data.append((ix,R)); mask=ix>=self.N;self.algebraic_groups.append((ix[mask]-self.N,R[np.ix_(mask,mask)]))
        check(np.max(abs(self.L.sum(axis=1)))<1e-8,'Internal graph not conservative')
    def prepare(self,w):
        qsolar=np.zeros(self.M);qtrans=np.zeros(self.M); conv=np.zeros(self.M);ground=np.zeros(self.M);sky=np.zeros(self.M);rad=np.zeros(self.M);incident=reflected=0.
        for i,j,z,A,az,tilt,win,oldh in self.exterior:
            conv[i]=oldh if self.linear else A*ext_h(az,tilt,w)
            if not self.linear:
                f=(1+math.cos(math.radians(tilt)))/2;rad[i]=A*self.eps[i]*SIG;sky[i]=f*w['sky_K']**4+(1-f)*w['outdoor_K']**4
                S=A*irradiance(az,tilt,w);incident+=S
                if win:
                    qsolar[i]+=.12*S;qsolar[j]+=.08*S;reflected+=.35*S
                    receivers=[k for k in self.groups[z] if k not in self.dynamic_windows]; areas=self.area[receivers];check(areas.sum()>0,'No opaque receiving surface');qtrans[receivers]+=.45*S*areas/areas.sum()
                else:qsolar[i]+=.6*S;reflected+=.4*S
        for i,g in self.ground:ground[i]=g
        check(abs(incident-reflected-qsolar.sum()-qtrans.sum())<1e-8,'Shortwave energy partition')
        hv=self.volume*1.2*1005*w['ach']/3600;check(np.min(hv)>=0,'Invalid ACH')
        K=self.L+np.diag(conv+ground);K[np.arange(self.nz),np.arange(self.nz)]+=hv
        b=conv*w['outdoor_K']+ground*w['ground_K']+qsolar+qtrans;b[:self.nz]+=hv*w['outdoor_K']
        return dict(w=w,conv=conv,ground=ground,rad=rad,sky=sky,qsolar=qsolar,qtrans=qtrans,hv=hv,K=K,Ks=csc_matrix(K),b=b,incident_W=incident,reflected_W=reflected,afactor=cho_factor(K[self.N:,self.N:]))
    def full(self,T,f,jac=False):
        w=f['w'];q=f['b']-f['Ks']@T;L=-f['K'].copy() if jac else None
        if not self.linear:
            E=SIG*T**4;q+=f['rad']*(f['sky']-T**4)
            if jac:L[np.diag_indices(self.M)]-=4*f['rad']*T**3
            # Exact solution of an area-mixing gray diffuse surrogate, not geometric view factors.
            for ix,R in self.group_data:
                q[ix]+=R@E[ix]
                if jac:L[np.ix_(ix,ix)]+=R*(4*SIG*T[ix]**3)[None,:]
        raw=5*self.volume*(293.15-T[:self.nz]);cap=20*self.volume
        heat=np.clip(raw,0,cap) if w['heat'] else np.zeros(self.nz);q[:self.nz]+=heat
        dh=np.where((raw>0)&(raw<cap),-5*self.volume,0.) if w['heat'] else np.zeros(self.nz)
        if jac:L[np.arange(self.nz),np.arange(self.nz)]+=dh
        ledger=np.array([f['conv']@(w['outdoor_K']-T),np.sum(f['rad']*(f['sky']-T**4)),f['ground']@(w['ground_K']-T),f['qsolar'].sum(),f['qtrans'].sum(),f['hv']@(w['outdoor_K']-T[:self.nz]),heat.sum()])
        if not jac:return q,ledger,heat
        D=np.zeros((len(LEDGER),self.M));D[0]=-f['conv'];D[1]=-4*f['rad']*T**3;D[2]=-f['ground'];D[5,:self.nz]=-f['hv'];D[6,:self.nz]=dh
        return q,ledger,heat,L,D
    def evaluate(self,x,f,jac=False):
        N=self.N;check(np.isfinite(x).all() and np.min(x)>100 and np.max(x)<500,'Temperature outside solver guard')
        # Deterministic Newton start from linear algebraic balance (no cached hidden state).
        a=cho_solve(f['afactor'],f['b'][N:]-f['K'][N:,:N]@x);T=np.r_[x,a]
        for _ in range(12):
            q,e,heat=self.full(T,f);res=float(np.max(abs(q[N:])))
            if res<1e-7:break
            Jaa=-f['K'][N:,N:].copy()
            if not self.linear:
                Jaa[np.diag_indices(self.M-N)]-=4*f['rad'][N:]*T[N:]**3
                for ix,R in self.algebraic_groups:Jaa[np.ix_(ix,ix)]+=R*(4*SIG*T[N+ix]**3)[None,:]
            T[N:]-=solve(Jaa,q[N:])
        else:raise ValueError('Surface Newton failed')
        check(np.isfinite(T).all() and T.min()>100 and T.max()<500,'Surface temperature guard')
        check(abs(q[:N].sum()-e.sum())<2e-6,'Instantaneous building energy closure')
        if not jac:return T,q[:N],e,heat,res
        _,_,_,J,D=self.full(T,f,True);X=-solve(J[N:,N:],J[N:,:N]);return (J[:N,:N]+J[:N,N:]@X)/self.C[:,None], D[:,:N]+D[:,N:]@X
    def rhs(self,t,y,f):
        T,q,e,heat,res=self.evaluate(y[:self.N],f);return np.r_[q/self.C,e/3.6e6,y[:self.nz]-273.15]
    def jac(self,t,y,f):
        J,D=self.evaluate(y[:self.N],f,True);n=self.N;out=np.zeros((n+len(LEDGER)+self.nz,)*2);out[:n,:n]=J;out[n:n+len(LEDGER),:n]=D/3.6e6;out[n+len(LEDGER):,:self.nz]=np.eye(self.nz);return csc_matrix(out)


def simulate(m,hours,minutes,rtol=2e-7,heated=True,linear_fixture=False):
    step=minutes*60;n=m.N;count=hours*60//minutes;check(count>0 and count*step==hours*3600,'Invalid interval grid')
    x=np.full(n,293.15);w=weather(0,False)
    if linear_fixture:
        w.update(outdoor_K=273.15,ground_K=283.15,ach=0.,heat=False)
        f=m.prepare(w);K=f['K'];initial=np.full(m.M,293.15);initial[m.nz:]=solve(K[m.nz:,m.nz:],f['b'][m.nz:]-K[m.nz:,:m.nz]@initial[:m.nz],assume_a='pos');x=initial[:n]
    start=x.copy();tot=np.zeros(len(LEDGER));rows=[];max_res=max_surface=0.;aux=len(LEDGER)+m.nz
    for k in range(count):
        w=weather((k+.5)*minutes/60,heated) if not linear_fixture else w;f=m.prepare(w);y0=np.r_[x,np.zeros(aux)]
        sol=solve_ivp(lambda t,y:m.rhs(t,y,f),(0,step),y0,method='BDF',jac=lambda t,y:m.jac(t,y,f),rtol=rtol,atol=np.r_[np.full(n,1e-8),np.full(len(LEDGER),1e-12),np.full(m.nz,1e-8)],max_step=min(600,step))
        check(sol.success and np.isfinite(sol.y).all(),sol.message);end=sol.y[:n,-1];e=sol.y[n:n+len(LEDGER),-1];resid=m.C@(sol.y[:n]-x[:,None])-3.6e6*sol.y[n:n+len(LEDGER)].sum(axis=0);max_res=max(max_res,float(np.max(abs(resid))));check(max_res<.02,'Interval conservation')
        T,q,_,heat,sres=m.evaluate(end,f);max_surface=max(max_surface,sres);x=end;tot+=e;cum=float(m.C@(x-start)-3.6e6*tot.sum());check(abs(cum)<.1,'Cumulative conservation')
        row={'hour_end':(k+1)*minutes/60,'interval_minutes':minutes,'outdoor_C':w['outdoor_K']-273.15,'ground_C':w['ground_K']-273.15,'sky_C':w['sky_K']-273.15,'wind_m_s':w['wind_m_s'],'wind_direction_deg':w['wind_direction_deg'],'dni_W_m2':w['dni'],'dhi_W_m2':w['dhi'],'ghi_W_m2':w['ghi'],'incident_solar_W':f['incident_W'],'reflected_solar_W':f['reflected_W'],'energy_residual_J':float(resid[-1]),'cumulative_energy_residual_J':cum}
        row.update({name+'_kWh':float(v) for name,v in zip(LEDGER,e)});row.update({z['guid']+'_air_end_C':float(x[i]-273.15) for i,z in enumerate(m.z)});row.update({z['guid']+'_air_mean_C':float(sol.y[n+len(LEDGER)+i,-1]/step) for i,z in enumerate(m.z)});row.update({sid+'_end_C':float(T[i]-273.15) for sid,i in m.surface.items()});rows.append(row)
    report=dict(intervals=count,physical_states=n,algebraic_surface_states=m.M-n,dynamic_window_states=len(m.dynamic_windows),max_interval_energy_residual_J=max_res,max_surface_residual_W=max_surface,cumulative_energy_residual_J=cum,energy_kWh=dict(zip(LEDGER,tot.tolist())),final_air_C={z['guid']:float(x[i]-273.15) for i,z in enumerate(m.z)},final_surface_C={sid:float(T[i]-273.15) for sid,i in m.surface.items()})
    return report,rows


def compare(a,b):
    check(len(a)==len(b) and all(x['hour_end']==y['hour_end'] for x,y in zip(a,b)),'Comparison grid mismatch');result={}
    for key,suffix in [('air_mean_max_K','_air_mean_C'),('air_end_max_K','_air_end_C'),('surface_end_max_K','_end_C')]:
        keys=[k for k in a[0] if k.endswith(suffix) and (key!='surface_end_max_K' or not k.endswith('_air_end_C'))];check(keys,'Missing comparison channels');result[key]=max(abs(x[k]-y[k]) for x,y in zip(a,b) for k in keys)
    e1=sum(x['heating_kWh'] for x in a);e2=sum(x['heating_kWh'] for x in b);result['heating_relative']=abs(e1-e2)/max(abs(e2),1.);return result

def tests(d):
    m=Model(d);w=weather(12,False);T=np.full(m.N,293.15);w0={**w,'outdoor_K':293.15,'ground_K':293.15,'sky_K':293.15,'dni':0.,'dhi':0.,'ghi':0.,'ach':0.};f0=m.prepare(w0);_,q,e,_,_=m.evaluate(T,f0);check(np.max(abs(q))<1e-7 and np.max(abs(e))<1e-7,'Isothermal equilibrium')
    v=np.sin(np.arange(m.N));y=np.r_[T-1.1,np.zeros(len(LEDGER)+m.nz)];v=np.r_[v,np.zeros(len(LEDGER)+m.nz)];f=m.prepare(weather(12,True));eps=1e-4;err=float(np.max(abs(m.jac(0,y,f)@v-(m.rhs(0,y+eps*v,f)-m.rhs(0,y-eps*v,f))/(2*eps))));check(err<2e-6,'Directional Jacobian')
    check(irradiance(180,90,weather(12))>irradiance(0,90,weather(12)) and irradiance(180,90,weather(0))==0.,'Solar orientation/night')
    check(ext_h(220,90,weather(0))>ext_h(40,90,weather(0)),'Wind direction response')
    for ix,R in m.group_data:check(np.max(abs(R.sum(axis=0)))<1e-12 and np.max(abs(R-R.T))<1e-12,'Interior LW reciprocity/conservation')
    lin=Model(d,linear=True);r,_=simulate(lin,24,60,2e-8,False,True);errair=max(abs(r['final_air_C'][k]-v) for k,v in d['verification']['final_air_C'].items());errs=max(abs(r['final_surface_C'][k]-v) for k,v in d['verification']['final_surface_C'].items());check(max(errair,errs)<1e-5,'EP08B linear regression')
    print('PASS_EP08C_equilibrium_Jacobian_solar_wind_radiation_linear_regression',flush=True);return dict(directional_jacobian_max=err,linear_reference_air_max_K=errair,linear_reference_surface_max_K=errs)

def write_csv(path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',encoding='utf-8',newline='',dir=path.parent,delete=False) as f:
        name=f.name;wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    os.replace(name,path)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=Path('.'));ap.add_argument('--hours',type=int,default=24);ap.add_argument('--minutes',type=int,choices=(10,60),default=10);a=ap.parse_args();check(1<=a.hours<=72,'Use a short 1–72 h synthetic campaign');d,src=read_network(a.root);test=tests(d);out=a.root/'geometry/processed/ep08c_synthetic'/f'{a.hours}h_{a.minutes}min';reports={};tables={}
    for name,cells,rtol,heated in [('n16',16,2e-7,True),('n32',32,2e-7,True),('tight',16,2e-8,True),('free_float',16,2e-7,False)]:
        m=Model(d,cells);rep,rows=simulate(m,a.hours,a.minutes,rtol,heated);p=out/f'{name}_{a.minutes}min.csv';write_csv(p,rows);rep.update(csv_path=str(p.relative_to(a.root)).replace('\\','/'),csv_sha256=b8.sha(p));reports[name]=rep;tables[name]=rows;print(f"{name}: {rep['intervals']} intervals | heater {rep['energy_kWh']['heating']:.6f} kWh | max energy residual {rep['max_interval_energy_residual_J']:.3e} J",flush=True)
    comps={k:compare(tables['n16'],tables[k]) for k in ('n32','tight')};limits={'n32':dict(air_mean_max_K=.05,air_end_max_K=.05,surface_end_max_K=.1,heating_relative=.005),'tight':dict(air_mean_max_K=.002,air_end_max_K=.002,surface_end_max_K=.005,heating_relative=.0005)}
    gates={k:{metric:bool(v<=limits[k][metric]) for metric,v in c.items()} for k,c in comps.items()};passed=all(all(v.values()) for v in gates.values());status=STATUS if passed else 'COMPLETE_EP08C_synthetic_refinement_gate_not_passed'
    result=dict(status=status,network_sha256=src,script_sha256=b8.sha(Path(__file__)),ifc_sha256=d['ifc_sha256'],hours=a.hours,minutes=a.minutes,tests=test,reports=reports,comparisons=comps,limits=limits,gates=gates,assumptions={'weather':'synthetic equinox at latitude 49.033, local solar time, no measured forcing or shadow; midpoint held','room_longwave':'area-mixing gray diffuse conservative surrogate, not geometric view factors','outside_longwave':'tilt-weighted blackbody sky and ambient-temperature surroundings; sky 10 K below ambient','convection':'inside 3 W/m2K; exterior EP07 EmmelVertical plus 3, assumed roof 3+4 wind','glazing':'whole-window two lumped boundary nodes, total 15000 J/m2K assumed; no frame split or blinds; shortwave fraction outer .12 inner .08 transmitted .45 reflected .35','opaque_solar':'absorptance .6, ground albedo .2; transmitted gains allocated to non-window room surfaces by area, single pass','ventilation':'balanced prescribed .6 ACH each room; no interzone or pressure leakage inference','heating':'proportional gain 5 W/m3K, max 20 W/m3, target 20 C; hypothetical sensible convective heating','initial':'uniform 20 C in air and all storage; not spun up','ground':'EP08B reservoir extra resistance and reference outer film retained as effective ground path','unresolved':'12 records excluded, 8.5844 m2 uncovered; roof/slab/door storage missing; no bridges, moisture, real HVAC or measured temperature validation','output':'thermal proxy outer surface nodes, not verified render-mesh temperatures; interval-end with preceding interval forcing; no LWIR calculation'})
    p=out/f'EP08C_FZK_{a.minutes}min_report.json';b8.publish(p,result);print(json.dumps(comps,indent=2));print(status);print('Saved:',p)
    check(passed,'Synthetic refinement criteria not met; report preserved')
if __name__=='__main__':main()
