"""EP06-F3B: hypothetical single-room sensible energy balance, fixed films.
Prescribed heating, ventilation and outdoor air; no calibration or equipment sizing.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from benchmark_ep06f2_wall_layers import load, require
from benchmark_ep06f3_surface_exchange import assemble
from benchmark_building_slab_fvm import steady

AREA=20.0
VOLUME=50.0
RHO=1.2
CP=1005.0
ACH=.6
CA=RHO*CP*VOLUME
HV=CA*ACH/3600
FILMS=(.13,.04)
# Duration h, prescribed sensible heater W, outdoor C.
SCHEDULE=((6,0.,0.),(8,500.,0.),(10,200.,0.))


def network(layers,n):
    c,g,K,half=assemble(layers,n,FILMS)
    cap=np.r_[CA,AREA*c]
    G=AREA*g
    M=np.zeros((len(cap),len(cap)))
    M[1:,1:]=AREA*K
    M[0,0]=G[0]+HV
    M[0,1]=M[1,0]=-G[0]
    initial=np.r_[20.,steady(g,K,20.,0.)]
    return cap,G,M,initial


def exact(cap,G,M,T,power,outside,dt):
    b=np.zeros(len(cap)); b[0]=power+HV*outside; b[-1]=G[-1]*outside
    eq=np.linalg.solve(M,b); root=np.sqrt(cap)
    lam,V=np.linalg.eigh(-M/np.outer(root,root))
    require(max(lam)<0,'Nonpassive network')
    z=V.T@(root*(T-eq))
    end=eq+(V@(np.exp(lam*dt)*z))/root
    integral=eq*dt+(V@(np.expm1(lam*dt)/lam*z))/root
    # Positive heat input, positive loss to outdoor, positive air-to-wall exchange.
    E=np.array([power*dt,HV*(integral[0]-outside*dt),G[-1]*(integral[-1]-outside*dt),G[0]*(integral[0]-integral[1])])
    return end,E


def reference(cap,G,T,power,outside,dt):
    # Independent flux-divergence RHS, no use of assembled conductance matrix.
    n=len(cap)
    def rhs(t,y):
        x=y[:n]
        q=G*(x-np.r_[x[1:],outside])
        vent=HV*(x[0]-outside)
        return np.r_[np.r_[power-vent-q[0],q[:-1]-q[1:]]/cap,power,vent,q[-1],q[0]]
    sol=solve_ivp(rhs,(0,dt),np.r_[T,np.zeros(4)],method='Radau',rtol=2e-10,atol=1e-9)
    require(sol.success,'Radau failed')
    return sol.y[:n,-1],sol.y[n:,-1]


def run_case(layers,n,check_ref=False):
    cap,G,M,T=network(layers,n); Tr=T.copy(); initial=T.copy(); rows=[]
    # Independent series-resistance initial equilibrium check.
    U=1/(sum(FILMS)+sum(l['thickness_m']/l['k_W_mK'] for l in layers))
    steady_power=(AREA*U+HV)*20.
    eq,E=exact(cap,G,M,T,steady_power,0.,3600.)
    require(np.max(abs(eq-T))<1e-8,'Initial equilibrium not preserved')
    for hours,power,outside in SCHEDULE:
        dt=hours*3600.
        end,E=exact(cap,G,M,T,power,outside,dt)
        da=float(cap[0]*(end[0]-T[0])); dw=float(cap[1:]@(end[1:]-T[1:]))
        heat,vent,loss,exchange=map(float,E)
        ra=abs(da-(heat-vent-exchange)); rw=abs(dw-(exchange-loss)); rt=abs(da+dw-(heat-vent-loss))
        require(max(ra,rw,rt)<1e-4,'Energy conservation failed')
        q=float(G[0]*(end[0]-end[1]))
        s=float(end[0]-FILMS[0]*q/AREA)
        row={'duration_h':hours,'heater_W':power,'outdoor_C':outside,'air_endpoint_C':float(end[0]),'indoor_interface_endpoint_C':s,'heating_J':heat,'ventilation_loss_J':vent,'envelope_loss_J':loss,'air_to_fabric_J':exchange,'air_storage_change_J':da,'fabric_storage_change_J':dw,'air_balance_residual_J':ra,'fabric_balance_residual_J':rw,'total_balance_residual_J':rt}
        if check_ref:
            Tr,Er=reference(cap,G,Tr,power,outside,dt)
            te=float(np.max(abs(Tr-end))); ee=float(np.max(abs(Er-E)))
            require(te<1e-7 and ee<.02,'Independent time integration mismatch')
            row.update(reference_temperature_error_K=te,reference_energy_error_J=ee)
        rows.append(row); T=end
    sums={key.replace('_J','_kWh'):sum(r[key] for r in rows)/3.6e6 for key in ('heating_J','ventilation_loss_J','envelope_loss_J','air_to_fabric_J','air_storage_change_J','fabric_storage_change_J')}
    require(abs(sum(sums[k] for k in ('air_storage_change_kWh','fabric_storage_change_kWh'))-float(cap@(T-initial))/3.6e6)<1e-9,'Cumulative storage mismatch')
    return {'cells_per_layer':n,'initial_equilibrium_heater_W':steady_power,'intervals':rows,'totals':sums}


def run(walls):
    require(walls['status']=='PASS_hypothetical_wall_benchmark_not_building_validation','F2A report not passed')
    names=('homogeneous_low','homogeneous_cast','external_insulation','internal_insulation')
    require(set(walls['cases'])==set(names),'Unexpected wall cases')
    results={}
    for name in names:
        layers=walls['cases'][name]['layers_indoor_to_outdoor']
        require(abs(sum(l['thickness_m'] for l in layers)-.3)<1e-12,'Unexpected wall thickness')
        meshes=[run_case(layers,n,n==16) for n in (16,32,64)]
        differences=[]
        for a,b in zip(meshes,meshes[1:]):
            diff=max(abs(x['air_endpoint_C']-y['air_endpoint_C']) for x,y in zip(a['intervals'],b['intervals']))
            differences.append(diff)
        require(differences[1]<.02 and differences[1]<differences[0],'Endpoint spatial refinement failed')
        results[name]={'meshes':meshes,'air_endpoint_refinement_difference_K':differences,'observed_endpoint_refinement_order':float(np.log2(differences[0]/differences[1]))}
    return {'status':'PASS_hypothetical_coupled_room_benchmark_not_building_validation','scope':'Civilian single-room sensible-energy sensitivity, one wall and fixed ventilation','room':{'wall_area_m2':AREA,'volume_m3':VOLUME,'air_density_kg_m3':RHO,'air_cp_J_kgK':CP,'ACH':ACH,'ventilation_conductance_W_K':HV,'air_capacity_J_K':CA,'film_R_m2K_W':list(FILMS)},'cases':results,'limitations':['Hypothetical room and fixed heater schedule, not an actual FZK-Haus room or thermostat.','Fixed effective films and constant dry-air properties; no solar, moisture, other envelope paths or inter-room exchange.','Radau verifies time integration of the same spatial discretization; mesh differences are not a rigorous continuum error bound.','No change to the qualified whole-building baseline.']}


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--walls',default='geometry/reproducibility/ep06f2/wall_layers.json'); p.add_argument('--output',required=True); a=p.parse_args()
    walls,h=load(a.walls); result=run(walls); result['wall_report_sha256']=h
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8',newline='\n') as f: json.dump(result,f,indent=2,allow_nan=False); f.write('\n')
    print(result['status'])
    for name,r in result['cases'].items():
        rows=r['meshes'][-1]['intervals']; ref=r['meshes'][0]['intervals']
        print(name,'air endpoints C:', ' '.join(f"{x['air_endpoint_C']:.6f}" for x in rows),f"mesh delta={r['air_endpoint_refinement_difference_K'][-1]:.3e} K",f"Radau delta={max(x['reference_temperature_error_K'] for x in ref):.3e} K",f"max balance residual={max(x['total_balance_residual_J'] for m in r['meshes'] for x in m['intervals']):.3e} J")
    print('Saved:',out)

if __name__=='__main__': main()
