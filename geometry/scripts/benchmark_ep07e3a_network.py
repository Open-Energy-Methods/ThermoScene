#!/usr/bin/env python3
"""EP07-E3A: controlled seven-zone integration; not an empirical prediction."""
import argparse, json, hashlib, math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy import sparse
from benchmark_ep07e2_airflow import (ROOMS, IDX, RCP, dims_and_volumes, mechanical, balance, exchange_edges, energy, duct)
from benchmark_ep07d2_glazing import optical, diffuse
SIGMA=5.670374419e-8
FACES=('west','east','north','south','floor','ceiling')
DIR={'W':0,'E':1,'N':2,'S':3}
STATUS='PASS_controlled_seven_zone_network_not_building_validation'
def require(ok,msg):
    if not ok: raise ValueError(msg)
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
class Network:
    def __init__(self,g,c,l,n,closed=False):
        self.n=n;self.closed=closed;self.dim,vol=dims_and_volumes(g);self.C=list(RCP*vol);self.s=[];self.pairs=[];self.cell_links=[];self.solid_links=[];self.massless=[];self.apertures=[];self.records=[];self.window_records=[];self.opt=c['windows']['optics']['NFRC'];self.diff=diffuse(self.opt)
        self.max_surface=0.;self.max_rad=0.;self.max_instant=0.
        def surface(area,room,face,eps,alpha=0.,boundary=None):
            require(area>0 and 0<eps<=1,'Invalid surface')
            i=len(self.s);self.s.append(dict(A=area,room=room,face=face,eps=eps,alpha=alpha,boundary=boundary));return i
        def solid(area,key,room,face,other=None,otherface=None,boundary=None):
            layers=c['assemblies'][key]['layers']; first=layers[0].get('surface',{});last=layers[-1].get('surface',{});
            a=surface(area,other,otherface,first.get('longwave_emissivity',.9),first.get('shortwave_absorptance',0.),boundary);b=surface(area,room,face,last.get('longwave_emissivity',.9)); ids=[];rs=[]
            for layer in layers:
                d,k,rho,cp=[layer[x] for x in ('thickness_m','conductivity_W_mK','density_kg_m3','specific_heat_J_kgK')]
                require(min(d,k,rho,cp)>0,'Invalid layer')
                for _ in range(n):ids.append(len(self.C));self.C.append(area*d*rho*cp/n);rs.append(d/(2*n*k*area))
            self.solid_links.extend([(a,ids[0],1/rs[0]),(b,ids[-1],1/rs[-1])]);self.cell_links.extend((i,j,1/(r1+r2)) for i,j,r1,r2 in zip(ids,ids[1:],rs,rs[1:]));self.records.append(dict(kind='solid',assembly=key,area=area,room=room,other=other,boundary=boundary,surfaces=[a,b]));return a,b
        def thin(area,U,room,face,boundary,eps_out=.837,eps_in=.837,alpha=0.,extra_R=0.):
            r=1/U-.04-.13+extra_R;require(r>0,'Nonpositive core resistance')
            a=surface(area,None,None,eps_out,alpha,boundary);b=surface(area,room,face,eps_in);self.massless.append((a,b,area/r));self.records.append(dict(kind='effective_core',area=area,room=room,boundary=boundary,U_reference=U,extra_R=extra_R,surfaces=[a,b]));return a,b
        for f in c['geometry_mapping']['external_faces']:
            room,fac=f['room'],f['facade'];i=DIR[fac];A=f['opaque_before_housing_m2']
            if fac=='W':
                lo,hi=f['west_opaque_N_bounds_m2'];an=(lo+hi)/2
                for ar,k in [(an,'extwall_Wn'),(A-an,'extwall_Ws')]:
                    if ar>1e-10:solid(ar,k,room,i,boundary=fac)
            elif room=='living' and fac=='S':
                # Explicit candidate, not a reconstruction of actual under-window area.
                solid(A/2,'extwall_S_N',room,i,boundary=fac);solid(A/2,'extwall_S_N_under_type3',room,i,boundary=fac)
            else:solid(A,f['assembly'],room,i,boundary=fac)
        for w in c['windows']['assemblies']:
            room,fac=w['room'],w['facade'];i=DIR[fac];shut=closed and fac=='S';ag=w['glass_area_m2'];af=w['frame_area_m2']
            # Include glass-edge conductance once via effective glass U; no separate edge patch.
            ug=(w['components']['glass_W_K']+w['components']['edge_W_K'])/ag
            a,b=thin(ag,ug,room,i,fac,.9 if shut else .837,.837,extra_R=.2 if shut else 0.)
            self.window_records.append((room,fac,ag,a,b,shut));thin(af,c['windows']['frame_U_W_m2K'],room,i,fac,.9,.9,.32 if shut else .6,extra_R=.2 if shut else 0.)
        door=c['external_door'];solid(door['remaining_wood_candidate_m2'],'external_door_wood','lobby',DIR['N'],boundary='N');thin(door['glass_area_m2'],1.1,'lobby',DIR['N'],'N') # hypothetical insert U; no SW for this insert
        for p,m in zip(g['partitions'],c['geometry_mapping']['partitions']):
            r,t=p['rooms'];require(m['rooms']==p['rooms'],'Partition ordering mismatch');ax=0 if p['wall_normal_axis']=='x' else 1
            x=g['rooms'][r]['bounds_xy_m'];y=g['rooms'][t]['bounds_xy_m'];positive=y[ax]>x[ax];rf=(1 if positive else 0) if ax==0 else (3 if positive else 2);tf=rf^1
            solid(m['net_plan_candidate_m2'],m['assembly'],t,tf,r,rf)
            if p['opening_kind']=='sealed_door':
                A=p['nominal_plan_opening_m2'];frac=m['glass_area_m2']/m['leaf_area_m2'];solid(A*(1-frac),'internal_door_wood',t,tf,r,rf);solid(A*frac,'internal_door_glass',t,tf,r,rf)
            elif p['opening_kind']=='open_doorway':self.apertures.append((r,rf,t,tf,p['nominal_plan_opening_m2']))
        for r in ROOMS:
            a=g['rooms'][r]['area_m2'];solid(a,'Ground',r,4,boundary='cellar');solid(a,'ceiling',r,5,boundary='attic')
        # Radiative patches of each face: split gross rectangular factors by receiving patch area.
        # Apertures transmit longwave without absorption; unmatched junction faces are massless adiabatic.
        self.rad=[]; self.radsolid=[]; self.ap_pairs=[]
        for i,s in enumerate(self.s):
            if s['room'] is not None:self.radsolid.append(i);self.rad.append((s['room'],s['face'],s['A'],i))
        for r,rf,t,tf,a in self.apertures:
            k=len(self.rad);self.rad.extend([(r,rf,a,None),(t,tf,a,None)]);self.ap_pairs.append((k,k+1))
        self.junction_area=0.
        for r in ROOMS:
            for f,a in enumerate(l['rooms'][r]['areas_m2']):
                used=sum(x[2] for x in self.rad if x[:2]==(r,f));gap=a-used;require(gap>=-1e-8,f'Face over-allocation {r} {f}: {gap}')
                if gap>1e-8:
                    i=surface(gap,r,f,.9);self.radsolid.append(i);self.rad.append((r,f,gap,i));self.junction_area+=gap
        require(abs(self.junction_area-g['totals']['room_junction_end_faces_m2'])<1e-8,'Junction area closure')
        M=len(self.rad);A=np.array([p[2] for p in self.rad]);F=np.zeros((M,M));eps=np.zeros(M);P=np.eye(M);idx={}
        for i,(r,f,a,s) in enumerate(self.rad):
            if s is not None:eps[i]=self.s[s]['eps'];idx[i]=s
            for j,(r2,f2,a2,_) in enumerate(self.rad):
                if r==r2:F[i,j]=l['rooms'][r]['view_factors'][f][f2]*a2/l['rooms'][r]['areas_m2'][f2]
        for i,j in self.ap_pairs:P[i,i]=P[j,j]=0;P[i,j]=P[j,i]=1
        self.row_err=float(np.max(abs(F.sum(axis=1)-1)));self.rec_err=float(np.max(abs(A[:,None]*F-(A[:,None]*F).T)));require(max(self.row_err,self.rec_err)<1e-9,'Split view factor check')
        R=(P*(1-eps)[:,None])@F;B=np.zeros((M,len(self.s)))
        for i,s in idx.items():B[i,s]=eps[i]*SIGMA
        self.rad_operator=np.linalg.solve(np.eye(M)-R,B);raw=A[:,None]*((F-np.eye(M))@self.rad_operator);self.L=np.zeros((len(self.s),len(self.s)))
        for i,s in idx.items():self.L[s,:]=raw[i]
        require(np.max(abs(self.L.sum(axis=0)))<1e-12,'Global radiation conservation')
        self.F=F;self.radA=A;self.rad_raw=raw;self.rad_eps=eps;self.rad_P=P;self.C=np.asarray(self.C);S=len(self.s);N=len(self.C);self.A=np.array([s['A'] for s in self.s]);self.H=np.zeros((S,N));self.K=sparse.lil_matrix((N,N));self.D=np.zeros((S,S));self.hext=np.zeros(S);self.ext_eps=np.zeros(S);self.ext_idx=[]
        def linkstate(i,j,k):self.K[i,i]-=k;self.K[j,j]-=k;self.K[i,j]+=k;self.K[j,i]+=k
        def linkss(i,j,k):self.D[i,i]-=k;self.D[j,j]-=k;self.D[i,j]+=k;self.D[j,i]+=k
        def linksc(i,j,k):self.D[i,i]-=k;self.H[i,j]+=k;self.K[j,j]-=k
        for i,j,k in self.cell_links:linkstate(i,j,k)
        for i,j,k in self.massless:linkss(i,j,k)
        for i,j,k in self.solid_links:linksc(i,j,k)
        for i,s in enumerate(self.s):
            if s['room'] is not None:linksc(i,IDX[s['room']],s['A']*(2 if s['face']>=4 else 3))
            else:
                h=s['A']*(12 if s['boundary'] in DIR else 3);self.hext[i]=h;self.D[i,i]-=h;self.ext_idx.append(i)
                if s['boundary'] in DIR:self.ext_eps[i]=s['A']*s['eps']
        self.K=self.K.tocsr();self.Hsp=sparse.csr_matrix(self.H);self.active=np.flatnonzero(np.any(self.H!=0,axis=0));self.Ha=self.H[:,self.active];self.L-=np.diag(self.ext_eps*SIGMA)
        self.weights=np.zeros((S,7))
        for r in ROOMS:
            inds=[i for i,s in enumerate(self.s) if s['room']==r];self.weights[inds,IDX[r]]=self.A[inds]/sum(self.A[inds])
    def forcing(self,b):
        S=len(self.s);te=np.zeros(S);lw=np.zeros(S);sw=np.zeros(S);trans=np.zeros(7);heater=np.zeros(7);heater[IDX['living']]=b['heater'];incident=0.;reflected=0.;residual=0.
        for i in self.ext_idx:
            s=self.s[i];f=s['boundary'];te[i]=b['outside'] if f in DIR else b[f];lw[i]=b['lw'] if f in DIR else 0.;sw[i]=s['alpha']*s['A']*b['sun'].get(f,0.)
        for r,f,a,i,j,shut in self.window_records:
            sun=b['sun'].get(f,0.);q=optical([sun,0.,0.,0.],45.,self.opt,self.diff,shut)
            sw[i]+=a*(q['outer_absorbed']+q['blind_absorbed']);sw[j]+=a*q['inner_absorbed'];trans[IDX[r]]+=a*q['transmitted'];incident+=a*q['incident'];reflected+=a*(q['glass_reflected']+q['blind_reflected']);residual+=a*q['table_residual']
        return te,lw,sw,trans,heater,incident,reflected,residual
    def surf(self,T,f):
        te,lw,sw,trans,heater,*_=f; q=self.Hsp@T+self.hext*te+self.ext_eps*lw+sw+self.weights@(trans+.3*heater);s=np.linalg.solve(-self.D,q)
        for it in range(25):
            res=self.D@s+q+self.L@s**4
            if np.max(abs(res))<2e-8:break
            J=self.D+self.L*(4*s**3)[None,:];s-=np.linalg.solve(J,res)
        else:raise ValueError('Surface Newton failed')
        require(np.all(s>0),'Nonphysical surface')
        self.max_surface=max(self.max_surface,float(np.max(abs(res))))
        rad=self.rad_raw@s**4; self.max_rad=max(self.max_rad,abs(float(sum(rad[i] for i,p in enumerate(self.rad) if p[3] is not None))))
        for i,j in self.ap_pairs:require(abs(rad[i]+rad[j])<1e-7,'Aperture flux closure')
        return s
    def air(self,T,b):
        tc=T[:7]-273.15;ed=mechanical(b['supply'],b['exhaust']);ts,qc,qk=duct(b['raw']-273.15,b['cellar']-273.15,tc[IDX['kitchen']],b['supply'],1.,6.);q,ex=energy(tc,ed+exchange_edges(tc,self.dim,.65),ts,b['outside']-273.15);q[IDX['kitchen']]+=qk
        _,raw=energy(tc,ed,b['raw']-273.15,b['outside']-273.15);require(abs(q.sum()-(raw-qc))<1e-8,'Air/duct conservation');return q,raw-qc
    def rhs(self,t,y,b,f):
        T=y[:len(self.C)];s=self.surf(T,f);te,lw,sw,trans,heater,*_=f;q=self.K@T+self.Hsp.T@s;air,ext=self.air(T,b);q[:7]+=air+.7*heater
        external=np.array([heater.sum(),ext,self.hext@(te-s),self.ext_eps@(lw-SIGMA*s**4),sw.sum()+trans.sum()]);self.max_instant=max(self.max_instant,abs(float(q.sum()-external.sum())))
        return np.r_[q/self.C,external/3.6e6]
    def jac(self,t,y,b,f):
        N=len(self.C);T=y[:N];s=self.surf(T,f);J=self.D+self.L*(4*s**3)[None,:];ds=np.linalg.solve(-J,self.Ha);d=sparse.coo_matrix((ds.ravel(),(np.repeat(np.arange(len(s)),len(self.active)),np.tile(self.active,len(s)))),shape=(len(s),N)).tocsr();M=(self.K+self.Hsp.T@d).tolil();air0,ext0=self.air(T,b);da=np.zeros((7,7));de=np.zeros(7)
        for i in range(7):
            tp=T.copy();tm=T.copy();tp[i]+=1e-4;tm[i]-=1e-4;ap,ep=self.air(tp,b);am,em=self.air(tm,b);da[:,i]=(ap-am)/2e-4;de[i]=(ep-em)/2e-4
        M[:7,:7]=M[:7,:7]+da;M=sparse.diags(1/self.C)@M.tocsr();e=np.zeros((5,N));e[1,:7]=de;e[2,self.active]=-self.hext@ds;e[3,self.active]=-(4*SIGMA*self.ext_eps*s**3)@ds
        return sparse.bmat([[M,sparse.csr_matrix((N,5))],[sparse.csr_matrix(e/3.6e6),sparse.csr_matrix((5,5))]],format='csc')
    def radiation_check(self):
        # Direct full radiosity solution independently assembled for nonuniform temperatures.
        t=288.15+np.arange(len(self.s))%17; E=np.zeros(len(self.rad)); M=np.eye(len(self.rad))
        for k,p in enumerate(self.rad):
            if p[3] is not None:
                E[k]=self.rad_eps[k]*SIGMA*t[p[3]]**4;M[k]-=(1-self.rad_eps[k])*self.F[k]
        for i,j in self.ap_pairs:M[i]-=self.F[j];M[j]-=self.F[i]
        J=np.linalg.solve(M,E);q=self.radA*(self.F@J-J);err=float(np.max(abs(q-self.rad_raw@t**4)));pair=max(abs(q[i]+q[j]) for i,j in self.ap_pairs)
        require(err<1e-8 and pair<1e-8 and abs(sum(q[k] for k,p in enumerate(self.rad) if p[3] is not None))<1e-8,'Independent aperture radiosity check')
        require(max(abs(q[i]) for i,j in self.ap_pairs)>1e-6,'Aperture benchmark did not exercise cross-room exchange')
        return {'direct_radiosity_flux_delta_W':err,'aperture_pair_closure_W':float(pair),'max_nonuniform_aperture_exchange_W':float(max(abs(q[i]) for i,j in self.ap_pairs))}
    def initial(self):return np.r_[np.full(len(self.C),293.15),np.zeros(5)]
    def inventory(self):return dict(zones=7,solid_elements=sum(r['kind']=='solid' for r in self.records),massless_elements=len(self.massless),surfaces=len(self.s),radiation_patches=len(self.rad),aperture_pairs=len(self.ap_pairs),material_cells=len(self.C)-7,junction_area_m2=self.junction_area,view_factor_row_error=self.row_err,view_factor_reciprocity_error_m2=self.rec_err)
def boundary(out,raw,cellar,attic,lw,heater,sun,supply,exhaust):return dict(outside=out+273.15,raw=raw+273.15,cellar=cellar+273.15,attic=attic+273.15,lw=lw,heater=heater,sun={'S':sun,'W':sun*.3},supply=supply,exhaust=exhaust)
def simulate(g,c,l,n,method,closed=False):
    m=Network(g,c,l,n,closed);y=m.initial();T0=y[:len(m.C)].copy();b0=boundary(20,20,20,20,SIGMA*293.15**4,0,0,120,120);eq=float(np.max(abs(m.rhs(0,y,b0,m.forcing(b0)))));require(eq<1e-8,'Isothermal equilibrium')
    radcheck=m.radiation_check();endpoints=[];maxenergy=0.;t=0.
    for hours,b in [(2,boundary(5,15,12,15,310,0,0,118,120)),(3,boundary(10,12,12,15,350,750,300,122,120)),(3,boundary(5,18,12,15,310,0,0,120,120))]:
        f=m.forcing(b);stop=t+hours*3600;sol=solve_ivp(lambda t,y:m.rhs(t,y,b,f),(t,stop),y,method=method,jac=lambda t,y:m.jac(t,y,b,f),rtol=2e-9 if method=='BDF' else 2e-10,atol=1e-10,max_step=300.)
        require(sol.success,sol.message);y=sol.y[:,-1];s=m.surf(y[:len(m.C)],f);err=m.C@(sol.y[:len(m.C)]-T0[:,None])-3.6e6*sol.y[-5:].sum(axis=0);maxenergy=max(maxenergy,float(np.max(abs(err))))
        endpoints.append(dict(hour=stop/3600,air_C=(y[:7]-273.15).tolist(),surface_C=(s-273.15).tolist(),energy_kWh=dict(zip(['heater','airflow_and_cellar_duct','boundary_convection','exterior_longwave','absorbed_and_transmitted_solar'],y[-5:].tolist())),storage_change_kWh=float(m.C@(y[:len(m.C)]-T0)/3.6e6),glass_optical_incident_W=f[5],glass_optical_reflected_W=f[6],glass_optical_rounding_residual_W=f[7],glass_transmitted_W=float(f[3].sum()),steps=len(sol.t)-1));t=stop
    require(m.max_surface<1e-6 and m.max_rad<1e-6 and m.max_instant<1e-5 and maxenergy<.1,'Conservation gate')
    result=dict(n=n,method=method,closed_south=closed,inventory=m.inventory(),surfaces=m.s,thermal_elements=m.records,endpoints=endpoints,checks=dict(**radcheck,isothermal_max_derivative=eq,max_surface_W=m.max_surface,max_interior_radiation_W=m.max_rad,max_instant_energy_W=m.max_instant,max_integrated_energy_J=maxenergy))
    print(f'{method} n={n} closed={closed}: final air C {np.round(y[:7]-273.15,6).tolist()}; energy {maxenergy:.3e} J; surface {m.max_surface:.3e} W',flush=True);return result

def compare(a,b):return {k:float(np.max(abs(np.array([p[k] for p in a['endpoints']])-np.array([p[k] for p in b['endpoints']])))) for k in ('air_C','surface_C','storage_change_kWh')}
def run(gp,cp,lp,ap,out):
    g,c,l,a=map(read,(gp,cp,lp,ap));gh=sha(gp);require(c['source']['geometry_file_sha256']==l['geometry_sha256']==a['source']['geometry_sha256']==gh,'Upstream geometry provenance');require(c['source']['archive_sha256']==g['source']['archive_sha256']==a['source']['archive_sha256'] and l['prepared_manifest_sha256']==a['source']['prepared_manifest_sha256'],'Upstream archive or boundary provenance');require(c['status']=='PASS_construction_register_consistency_not_solver_ready' and l['status']=='PASS_longwave_enclosure_and_exterior_diagnostics_not_building_validation' and a['status']=='PASS_conservative_airflow_and_duct_diagnostics_not_building_validation','Upstream status')
    cases=[simulate(g,c,l,n,method,closed) for n,method,closed in [(1,'BDF',False),(2,'BDF',False),(4,'BDF',False),(8,'BDF',False),(16,'BDF',False),(2,'Radau',False),(16,'BDF',True)]];coarse=compare(cases[0],cases[1]);fine=compare(cases[1],cases[2]);mesh48=compare(cases[2],cases[3]);mesh816=compare(cases[3],cases[4]);time=compare(cases[1],cases[5]);print('Mesh 1->2',coarse,'\nMesh 2->4',fine,'\nMesh 4->8',mesh48,'\nMesh 8->16',mesh816,'\nTemporal',time,flush=True)
    require(time['air_C']<1e-4 and time['surface_C']<1e-4 and time['storage_change_kWh']<1e-4,'Temporal comparison');require(all(mesh816[k]<min(mesh48[k],.02) and mesh48[k]<fine[k]<coarse[k] for k in ('air_C','surface_C')),'Mesh refinement gate');report=dict(status=STATUS,source_doi=g['source']['doi'],source_license='CC BY 4.0 as declared by publisher',source_sha256={k:sha(p) for k,p in zip(('geometry','construction','longwave','airflow'),(gp,cp,lp,ap))},room_order=ROOMS,assumptions=['Controlled 8h forcing; no experimental targets or prediction.','Candidate west area midpoint, under-window half of opaque south living face, housings retained in opaque area, entrance insert U=1.1 hypothetical, no entrance solar transmission.','Shared partitions counted once; door leaf composition scaled to plan opening; junction residual treated massless adiabatic radiative surface; thermal bridges omitted pending allocation.','Gross-face view factors subdivided by patch area, transparent paired apertures (zero thickness); no exact subface geometry.','Window massless core resistance from component U minus diagnostic reference films; edge assigned to glass core; actual pure convection and explicit LW at surfaces. Closed south uses lumped exterior blind and +0.2 m2K/W effective cavity; no separate pane/ blind node or transient storage. Open frame absorptance 0.6 assumed; closed frame covered by effective blind with 0.32 absorptance.','Solar 45-degree beam only; NFRC optics, transmitted shortwave and 30% heater radiant energy distributed as absorbed by area, no shortwave reflection or escape; residual/reflectance excluded from thermal input.','Exterior convection 12, interior vertical 3, horizontal 2, attic/cellar 3 W/m2K; exterior LW on vertical only.','E2 physical duct UA 1/6 W/K, Cd .65, constant properties and living-room flow compensation.','Uniform initial 20C, no thermostat or experimental replay. Adjacent-mesh endpoint gate 0.02 K for open case only; closed case evaluated at n=16 but not independently mesh-qualified. Production mesh for empirical runs not established.'],cases=cases,mesh_1_to_2=coarse,mesh_2_to_4=fine,mesh_4_to_8=mesh48,mesh_8_to_16=mesh816,temporal_BDF_vs_Radau_n2=time)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(STATUS);print('Saved:',out)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('geometry','construction','longwave','airflow','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.geometry,a.construction,a.longwave,a.airflow,a.output)
