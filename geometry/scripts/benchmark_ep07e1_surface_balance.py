#!/usr/bin/env python3
"""EP07-E1: controlled coupled opaque enclosure, not a Twin Houses prediction."""
import argparse, hashlib, json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
SIGMA=5.670374419e-8
FACES=('west','east','north','south','floor','ceiling')
ASSEMBLIES=('extwall_Ws','extwall_E','extwall_S_N','extwall_S_N','Ground','ceiling')
ARCHIVE='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
STATUS='PASS_controlled_coupled_surface_balance_not_building_validation'
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p): return json.loads(p.read_text(encoding='utf-8'))

class Enclosure:
    def __init__(self, room, assemblies, n, radiation=True):
        self.A=np.asarray(room['areas_m2'],float); self.F=np.asarray(room['view_factors'],float)
        dim=np.asarray(room['dimensions_m'],float); self.Cair=1.2*1005*np.prod(dim)
        require(tuple(room['faces'])==FACES and self.A.shape==(6,) and self.F.shape==(6,6),'Face order or shape')
        require(np.all(dim>0) and np.all(self.A>0) and np.all(self.F>=0) and np.max(abs(self.F.sum(axis=1)-1))<1e-10 and np.max(abs(self.A[:,None]*self.F-(self.A[:,None]*self.F).T))<1e-9,'Invalid view factors')
        require(np.max(abs(self.A-np.array([dim[1]*dim[2]]*2+[dim[0]*dim[2]]*2+[dim[0]*dim[1]]*2)))<1e-8,'Area mismatch')
        # Every face is a full opaque construction; actual internal/exterior geometry is not implied.
        self.n=n; self.C=[]; self.r=[]; self.start=[]; self.end=[]; self.links=[]; self.G=[]; self.eout=[]; self.alpha=[]; self.ein=[]
        for face,(a,key) in enumerate(zip(self.A,ASSEMBLIES)):
            layers=assemblies[key]['layers']; start=len(self.C)
            for layer in layers: # B2 is boundary -> room for all six selected assemblies
                d,k,rho,cp=[float(layer[v]) for v in ('thickness_m','conductivity_W_mK','density_kg_m3','specific_heat_J_kgK')]
                require(min(d,k,rho,cp)>0 and np.all(np.isfinite([d,k,rho,cp])),'Invalid material')
                self.C.extend([a*d*rho*cp/n]*n);self.r.extend([d/(2*n*k*a)]*n)
            end=len(self.C)-1;self.start.append(start);self.end.append(end)
            self.eout.append(layers[0]['surface']['longwave_emissivity'] if face<4 and radiation else 0.)
            self.alpha.append(layers[0]['surface']['shortwave_absorptance'] if face<4 else 0.)
            self.ein.append(layers[-1]['surface']['longwave_emissivity'])
            for j in range(start,end):self.links.append(j);self.G.append(1/(self.r[j]+self.r[j+1]))
        self.C=np.array(self.C);self.r=np.array(self.r);self.start=np.array(self.start);self.end=np.array(self.end);self.links=np.array(self.links);self.G=np.array(self.G)
        self.go=1/self.r[self.start]; self.gi=1/self.r[self.end]
        # Pure convection coefficients, deliberately hypothetical, not combined films.
        self.hi=self.A*np.array([3.,3.,3.,3.,2.,2.]);self.ho=self.A*np.array([12.,12.,12.,12.,3.,3.]);self.eout=np.array(self.eout);self.alpha=np.array(self.alpha)
        eps=np.array(self.ein);require(np.all((eps>0)&(eps<=1)) and np.all((self.eout>=0)&(self.eout<=1)),'Invalid emissivity')
        self.L=self.A[:,None]*((self.F-np.eye(6))@np.linalg.solve(np.eye(6)-(1-eps)[:,None]*self.F,np.diag(eps*SIGMA))) if radiation else np.zeros((6,6))
        self.K=self.A*self.eout*SIGMA;self.radiation=radiation
        self.max_surface=0.;self.max_lw=0.;self.max_newton=0
    def flux(self, y, b):
        x=y[1:1+len(self.C)];ta=y[0];to,lw,sw,p,vent=b
        # Exterior: h_c A (T_boundary - Ts) + eps A(L - sigma Ts^4) + alpha A SW = G(Ts - Tcell)
        ext=self.ho*to+self.A*self.eout*lw+self.A*self.alpha*sw+self.go*x[self.start]
        so=(self.ho*to+self.go*x[self.start])/(self.ho+self.go)
        for it in range(20):
            r=ext-(self.ho+self.go)*so-self.K*so**4
            if np.max(abs(r))<1e-8: break
            so+=r/(self.ho+self.go+4*self.K*so**3)
        else: raise ValueError('Exterior surface Newton nonconvergence')
        # Radiant heater fraction is prescribed absorbed on faces by area (not a heater view-factor model).
        qr=.3*p*self.A/self.A.sum(); rhs=self.hi*ta+self.gi*x[self.end]+qr
        si=rhs/(self.hi+self.gi)
        for jt in range(20):
            qlw=self.L@si**4; res=rhs-(self.hi+self.gi)*si+qlw
            if np.max(abs(res))<1e-8: break
            jac=-np.diag(self.hi+self.gi)+self.L*(4*si**3)[None,:]
            si-=np.linalg.solve(jac,res)
        else: raise ValueError('Interior surface Newton nonconvergence')
        require(np.all(so>0) and np.all(si>0),'Invalid surface temperature')
        conv=self.hi*(ta-si); qi=self.gi*(si-x[self.end]); qo=self.go*(so-x[self.start]); oc=self.ho*(to-so); ol=self.A*self.eout*lw-self.K*so**4; os=self.A*self.alpha*sw
        self.max_surface=max(self.max_surface,float(np.max(abs(qi-conv-qr-qlw))),float(np.max(abs(qo-oc-ol-os))))
        self.max_lw=max(self.max_lw,float(abs(qlw.sum())));self.max_newton=max(self.max_newton,it+1,jt+1)
        return si,so,conv,qlw,qi,qo,oc,ol,os
    def rhs(self,t,y,b):
        si,so,conv,qlw,qi,qo,oc,ol,os=self.flux(y,b);to,lw,sw,p,vent=b
        x=y[1:1+len(self.C)];v=np.zeros(len(self.C)); f=self.G*(x[self.links]-x[self.links+1]);v[self.links]-=f;v[self.links+1]+=f;v[self.start]+=qo;v[self.end]+=qi
        qvent=vent*(to[0]-y[0]); air=.7*p-conv.sum()+qvent
        # Five independent signed cumulative exterior/whole-system energy inputs (kWh).
        return np.r_[air/self.Cair,v/self.C,np.array([p,qvent,oc.sum(),ol.sum(),os.sum()])/3.6e6]
    def initial(self,T=293.15): return np.r_[np.full(1+len(self.C),T),np.zeros(5)]
    def stored(self,y): return (self.Cair*y[0]+self.C@y[1:1+len(self.C)])/3.6e6

def boundary(to,p=0.,sun=0.,vent=0.,sky=320.):
    # Walls share prescribed outdoor air; horizontal outside faces use independent prescribed air temperatures.
    return (np.array([to]*4+[285.15,288.15]),np.array([sky]*4+[0.,0.]),np.array([0.,0.,0.,sun,0.,0.]),p,vent)

def checks(room,assemblies):
    m=Enclosure(room,assemblies,2);T=293.15;y=m.initial(T);b=(np.full(6,T),np.full(6,SIGMA*T**4),np.zeros(6),0.,0.)
    eq=float(np.max(abs(m.rhs(0,y,b))));require(eq<1e-9,'Isothermal equilibrium failed')
    # Independent series-resistance steady reference with radiation disabled and fixed air temperature.
    z=Enclosure(room,assemblies,3,False); y=z.initial();b=boundary(273.15)
    expected=[]
    for i,(a,key) in enumerate(zip(z.A,ASSEMBLIES)):
        h1=z.ho[i];h2=z.hi[i];rmat=sum(l['thickness_m']/l['conductivity_W_mK']/a for l in assemblies[key]['layers']);q=(b[0][i]-y[0])/(1/h1+rmat+1/h2);expected.append(q)
        # independent analytical temperature profile with half-cell resistance from boundary
        idx=np.arange(z.start[i],z.end[i]+1);r=z.r[idx];y[1+idx]=b[0][i]-q*(1/h1+2*np.cumsum(r)-r)
    si,so,conv,qlw,qi,qo,*_=z.flux(y,b);err=float(max(np.max(abs(qo-expected)),np.max(abs(qi+expected))))
    fabric_rate=float(np.max(abs(z.rhs(0,y,b)[1:1+len(z.C)]*z.C)))
    require(err<1e-8 and fabric_rate<1e-7,'Series resistance benchmark failed')
    # Explicit radiosity operator cross-check against independently solved radiosity equations.
    t=np.array([285.,292.,295.,300.,303.,297.]);eps=np.array(m.ein);J=np.linalg.solve(np.eye(6)-(1-eps)[:,None]*m.F,eps*SIGMA*t**4);q=m.A*(m.F@J-J)
    raderr=float(np.max(abs(q-m.L@t**4)));require(raderr<1e-8,'Radiosity cross-check')
    return {'isothermal_max_derivative':eq,'series_resistance_flux_error_W':err,'series_resistance_cell_residual_W':fabric_rate,'radiosity_operator_error_W':raderr}

def simulate(room,assemblies,n,method,rtol):
    m=Enclosure(room,assemblies,n);y=m.initial(); y0=y.copy(); endpoints=[];t=0.; maxenergy=0.
    schedule=[(6,boundary(278.15,vent=10.05,sky=310.)),(8,boundary(283.15,p=750.,sun=300.,vent=10.05,sky=350.)),(10,boundary(278.15,vent=10.05,sky=310.))]
    for hours,b in schedule:
        end=t+hours*3600;sol=solve_ivp(lambda t,y:m.rhs(t,y,b),(t,end),y,method=method,rtol=rtol,atol=np.r_[np.full(1+len(m.C),rtol*.1),np.full(5,rtol*.01)],max_step=600.)
        require(sol.success,sol.message);y=sol.y[:,-1];si,so,*_=m.flux(y,b)
        # All accepted time steps, not just interval endpoint. Energy counters are not stored energy.
        residual=(m.Cair*(sol.y[0]-y0[0])+m.C@(sol.y[1:1+len(m.C)]-y0[1:1+len(m.C),None]))/3.6e6-sol.y[-5:].sum(axis=0)
        maxenergy=max(maxenergy,float(np.max(abs(residual)))*3.6e6)
        endpoints.append({'hour':end/3600,'air_C':float(y[0]-273.15),'inner_C':(si-273.15).tolist(),'outer_C':(so-273.15).tolist(),'signed_cumulative_kWh':dict(zip(['heater','ventilation','boundary_convection','exterior_longwave','absorbed_solar'],y[-5:].tolist())),'storage_change_kWh':float(m.stored(y)-m.stored(y0)),'accepted_steps':len(sol.t)-1})
        t=end
    require(m.max_surface<1e-6 and m.max_lw<1e-7 and maxenergy<0.1,'Conservation gate')
    return {'cells_per_layer':n,'material_cells':len(m.C),'method':method,'rtol':rtol,'endpoints':endpoints,'max_surface_residual_W':m.max_surface,'max_interior_lw_residual_W':m.max_lw,'max_integrated_energy_residual_J':maxenergy,'max_newton_iterations':m.max_newton}

def compare(a,b):
    return {key:float(np.max(abs(np.array([e[key] for e in a['endpoints']])-np.array([e[key] for e in b['endpoints']])))) for key in ('air_C','inner_C','outer_C','storage_change_kWh')}

def run(geometry,construction,longwave,output):
    g,c,l=map(load,(geometry,construction,longwave));gh=sha(geometry)
    require(g['source']['archive_sha256']==c['source']['archive_sha256']==ARCHIVE and c['source']['geometry_file_sha256']==l['geometry_sha256']==gh,'Upstream provenance mismatch')
    require(g['status']=='PASS_drawing_geometry_consistency_not_solver_ready' and c['status']=='PASS_construction_register_consistency_not_solver_ready' and l['status']=='PASS_longwave_enclosure_and_exterior_diagnostics_not_building_validation','Upstream status mismatch')
    room=l['rooms']['living'];r=g['rooms']['living'];require(np.max(abs(np.array(room['dimensions_m'])-np.array([r['width_m'],r['length_m'],g['height']['O5_measured_m']])))<1e-10,'Room geometry mismatch')
    checks_=checks(room,c['assemblies']);cases=[]
    for n,method,tol in [(2,'BDF',1e-9),(4,'BDF',1e-9),(8,'BDF',1e-9),(16,'BDF',1e-9),(4,'Radau',1e-10)]:
        result=simulate(room,c['assemblies'],n,method,tol);cases.append(result);print(f'{method} n={n}: air endpoints {[round(e["air_C"],6) for e in result["endpoints"]]} C; surface residual {result["max_surface_residual_W"]:.3e} W; energy residual {result["max_integrated_energy_residual_J"]:.3e} J',flush=True)
    spatial24=compare(cases[0],cases[1]);spatial48=compare(cases[1],cases[2]);spatial816=compare(cases[2],cases[3]);temporal=compare(cases[1],cases[4]);print('Mesh 2->4:',spatial24,'\nMesh 4->8:',spatial48,'\nMesh 8->16:',spatial816,'\nTemporal:',temporal,flush=True)
    require(temporal['air_C']<1e-4 and temporal['inner_C']<1e-4 and temporal['outer_C']<1e-4 and temporal['storage_change_kWh']<1e-4,'Temporal reference gate')
    require(spatial48['air_C']<spatial24['air_C'] and spatial48['inner_C']<spatial24['inner_C'] and spatial48['outer_C']<spatial24['outer_C'],'Spatial refinement gate')
    require(all(spatial816[k]<min(spatial48[k],.02) for k in ('air_C','inner_C','outer_C')),'Fine mesh endpoint gate')
    report={'status':STATUS,'source_doi':g['source']['doi'],'source_license':'CC BY 4.0 as declared by publisher','source_sha256':{'geometry':gh,'construction':sha(construction),'longwave':sha(longwave)},'assumptions':['Controlled all-opaque six-face enclosure using living-room dimensions; not actual living-room boundaries.','Walls are W south, E, N/S, N/S assemblies respectively. Floor and ceiling use cellar/attic layers. No glazing, openings, bridges, interzone flow or experimental weather.','Pure convection h indoor vertical 3, horizontal 2; exterior walls 12, floor and ceiling boundary 3 W/m2K. No combined film resistance.','Exterior LW only on vertical walls; horizontal outer faces exchange convection with prescribed cellar and attic air only.','Heater 70% directly to air, 30% distributed as absorbed radiant input by gross face area. Not a physical heater view-factor model.','All states start at 20 C; discontinuous piecewise-constant boundary inputs; ventilation 10.05 W/K to outdoor air, not measured mechanical ventilation.','Schedule 6 h at outdoor 5 C, no heating, LW 310; 8 h at outdoor 10 C, 750 W heating, 300 W/m2 incident south shortwave, LW 350; 10 h first conditions. Cellar 12 C, attic 15 C.','Temporal independent solver applied to same spatial discretization; mesh comparison is self-convergence not continuum validation.'],'faces':list(FACES),'assemblies':list(ASSEMBLIES),'checks':checks_,'cases':cases,'mesh_2_to_4':spatial24,'mesh_4_to_8':spatial48,'mesh_8_to_16':spatial816,'temporal_BDF_vs_Radau_n4':temporal}
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(STATUS);print('Saved:',output)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--geometry',type=pathlib.Path,required=True);p.add_argument('--construction',type=pathlib.Path,required=True);p.add_argument('--longwave',type=pathlib.Path,required=True);p.add_argument('--output',type=pathlib.Path,required=True);a=p.parse_args();run(a.geometry,a.construction,a.longwave,a.output)
