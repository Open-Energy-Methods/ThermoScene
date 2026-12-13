"""EP06-F3A: controlled indoor sensible heat exchange for civilian building energy.
Prescribed effective film coefficients; no environmental radiation or actual material identification.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from benchmark_building_slab_fvm import slab, steady, forcing
from benchmark_ep06f2_wall_layers import load, require


def assemble(layers, n, films):
    dx,k,rho,cp = (np.concatenate([np.full(n,l[key]/n if key=='thickness_m' else l[key]) for l in layers]) for key in ('thickness_m','k_W_mK','rho_kg_m3','cp_J_kgK'))
    c,g,K = slab(dx,k,rho,cp,films)
    return c,g,K,dx[0]/(2*k[0])


def indoor_flux(T, air, g, R, half):
    q = g[0]*(air-T[0])
    # Algebraic interface temperature, not a cell-centre temperature.
    surface = air-R*q
    require(abs((surface-T[0])/half-q)<1e-8,'Indoor interface conduction mismatch')
    require(abs((air-surface)/R-q)<1e-8,'Indoor film flux mismatch')
    return float(q),float(surface)


def interval(c,g,K,T,air,outside,dt):
    eq=steady(g,K,air,outside)
    root=np.sqrt(c)
    lam,V=np.linalg.eigh(-K/np.outer(root,root))
    require(np.max(lam)<0,'Passive slab not asymptotically stable')
    z=V.T@(root*(T-eq))
    T1=eq+(V@(np.exp(lam*dt)*z))/root
    integral=eq*dt+(V@(np.expm1(lam*dt)/lam*z))/root
    E=np.array([g[0]*(air*dt-integral[0]),g[-1]*(outside*dt-integral[-1])])
    return T1,E


def reference(c,g,K,T,air,outside,dt):
    # Independent adaptive implicit integration, including integrated boundary fluxes.
    b=forcing(g,air,outside)
    n=len(c)
    def rhs(t,y):
        x=y[:n]
        return np.r_[(b-K@x)/c,g[0]*(air-x[0]),g[-1]*(outside-x[-1])]
    jac=np.zeros((n+2,n+2)); jac[:n,:n]=-K/c[:,None]
    jac[n,0]=-g[0]; jac[n+1,n-1]=-g[-1]
    sol=solve_ivp(rhs,(0,dt),np.r_[T,0.,0.],method='Radau',jac=jac,rtol=1e-10,atol=1e-10)
    require(sol.success,'Independent integration failed')
    return sol.y[:n,-1],sol.y[n:,-1]


def run(walls):
    require(walls['status']=='PASS_hypothetical_wall_benchmark_not_building_validation','F2A report not passed')
    names=('homogeneous_low','homogeneous_cast','external_insulation','internal_insulation')
    require(set(walls['cases'])==set(names),'Unexpected construction inventory')
    results={}
    # Each tuple is duration in hours, indoor air, outdoor air, indoor effective film R.
    # Hypothetical step changes; not a convection correlation or thermostat model.
    schedule=((6,17.,0.,.25),(8,20.,0.,.08),(10,20.,0.,.13))
    for name in names:
        data=walls['cases'][name]; layers=data['layers_indoor_to_outdoor']
        require(abs(sum(l['thickness_m'] for l in layers)-.3)<1e-12,'Unexpected thickness')
        R0=.13; Re=.04
        Rsolid=sum(l['thickness_m']/l['k_W_mK'] for l in layers)
        require(abs(1/(R0+Re+Rsolid)-data['U_W_m2K'])<1e-10,'F2A U mismatch')
        c,g,K,half=assemble(layers,16,(R0,Re))
        T=steady(g,K,20.,0.)
        q0,s0=indoor_flux(T,20.,g,R0,half)
        qref=20/(R0+Re+Rsolid)
        require(abs(q0-qref)<1e-9 and abs(s0-(20-R0*qref))<1e-9,'Steady reference mismatch')
        initial=T.copy(); initial_ref=T.copy(); rows=[]
        for hours,air,outside,R in schedule:
            c,g,K,half=assemble(layers,16,(R,Re)); dt=3600*hours
            qs,ss=indoor_flux(T,air,g,R,half)
            T1,E=interval(c,g,K,T,air,outside,dt)
            Tr,Er=reference(c,g,K,initial_ref,air,outside,dt)
            qe,se=indoor_flux(T1,air,g,R,half)
            delta=float(c@(T1-T)); residual=abs(delta-float(E.sum()))
            terr=float(np.max(abs(T1-Tr))); eerr=float(np.max(abs(E-Er)))
            require(terr<1e-7 and eerr<.005 and residual<1e-5,'Transient reference or conservation gate failed')
            lo=min(air,outside,float(T.min())); hi=max(air,outside,float(T.max()))
            require(T1.min()>=lo-1e-9 and T1.max()<=hi+1e-9,'Passive temperature bounds failed')
            rows.append({'duration_h':hours,'indoor_air_C':air,'outdoor_air_C':outside,'indoor_effective_R_m2K_W':R,'indoor_flux_start_W_m2':qs,'indoor_flux_end_W_m2':qe,'indoor_surface_start_C':ss,'indoor_surface_end_C':se,'indoor_energy_into_wall_J_m2':float(E[0]),'outdoor_energy_into_wall_J_m2':float(E[1]),'storage_change_J_m2':delta,'energy_residual_J_m2':residual,'reference_temperature_error_K':terr,'reference_boundary_energy_error_J_m2':eerr})
            T=T1; initial_ref=Tr
        results[name]={'steady_indoor_surface_C':s0,'steady_flux_W_m2':q0,'intervals':rows,'total_indoor_energy_kWh_m2':sum(r['indoor_energy_into_wall_J_m2'] for r in rows)/3.6e6,'total_storage_change_J_m2':float(c@(T-initial))}
    return {'status':'PASS_controlled_indoor_surface_exchange_not_building_validation','scope':'Civilian indoor sensible heat exchange, prescribed effective surface films, hypothetical walls','cells_per_layer':16,'cases':results,'limitations':['Combined fixed film resistances are illustrative; not measured or a convection correlation.','Massless interfaces, one-dimensional sensible conduction, no coupled air balance, moisture, solar or radiative exchange.','Adaptive reference solves the same discrete spatial model, not an independent continuum transient or experimental validation.','No change to the qualified whole-building model.']}


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--walls',default='geometry/reproducibility/ep06f2/wall_layers.json'); p.add_argument('--output',required=True); a=p.parse_args()
    walls,h=load(a.walls); result=run(walls); result['wall_report_sha256']=h
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8',newline='\n') as f: json.dump(result,f,indent=2,allow_nan=False); f.write('\n')
    print(result['status'])
    for n,r in result['cases'].items():
        print(n, f"steady indoor surface={r['steady_indoor_surface_C']:.6f} C",f"indoor energy={r['total_indoor_energy_kWh_m2']:.9f} kWh/m2",f"max T error={max(x['reference_temperature_error_K'] for x in r['intervals']):.3e} K",f"max energy residual={max(x['energy_residual_J_m2'] for x in r['intervals']):.3e} J/m2")
    print('Saved:',out)

if __name__=='__main__': main()
