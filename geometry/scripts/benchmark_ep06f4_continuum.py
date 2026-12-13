"""EP06-F4A: independent continuum reference for the F3B civilian room experiment.
No FVM assembly or time integration is used in the reference calculation.
"""
import argparse
import cmath
import hashlib
import json
import math
from pathlib import Path
import numpy as np


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def load(path):
    raw=Path(path).read_bytes()
    return json.loads(raw),hashlib.sha256(raw).hexdigest()


# Fixed Talbot contour (Abate and Valko, 2004, doi:10.1002/nme.995).
# Each evaluation returns a vector of transforms; sum real terms accurately.
def invert(transform,t,n):
    require(t>0 and n>=8,'Invalid inversion controls')
    r=2*n/5
    terms=[(.5*math.exp(r)*transform(r/t)).real]
    for j in range(1,n):
        theta=math.pi*j/n; cot=1/math.tan(theta)
        z=r*theta*complex(cot,1)
        w=cmath.exp(z)*complex(1,theta*(1+cot*cot)-cot)
        terms.append((w*transform(z/t)).real)
    a=np.asarray(terms)
    return (2/(5*t))*np.array([math.fsum(a[:,i]) for i in range(a.shape[1])])


def admittance(layers,films,s):
    # Propagate the outdoor termination inward, no transfer-matrix products.
    # Y is input heat flux per input surface temperature, B is outdoor flux ratio.
    Y=complex(1/films[1]); B=Y
    for l in reversed(layers):
        k=l['k_W_mK']; d=l['thickness_m']; cv=l['rho_kg_m3']*l['cp_J_kgK']
        gamma=cmath.sqrt(s*cv/k); z=gamma*d; Z=k*gamma
        e=cmath.exp(-z); e2=e*e
        th=(1-e2)/(1+e2); sech=2*e/(1+e2)
        den=1+(Y/Z)*th
        B=B*sech/den
        Y=(Y+Z*th)/den
    den=1+films[0]*Y
    return Y/den,B/den


def step(layers,films,area,ca,hv,t,n):
    if t==0:
        return np.zeros(5)
    def transform(s):
        yi,yo=admittance(layers,films,s)
        H=1/(ca*s+hv+area*yi)
        # Per unit step in heater power: air K, indoor flux W, cumulative
        # ventilation J, cumulative outdoor transmission J, cumulative wall input J.
        return np.array([H/s,area*yi*H/s,hv*H/s**2,area*yo*H/s**2,area*yi*H/s**2],complex)
    return invert(transform,t,n)


def response(layers,films,area,ca,hv,schedule,n):
    U=1/(sum(films)+sum(l['thickness_m']/l['k_W_mK'] for l in layers))
    init=20.; p0=init*(hv+area*U); q0=init*area*U
    changes=[]; previous=p0; t=0.; old=np.zeros(3); rows=[]; last_air=init
    for hours,power in schedule:
        changes.append((t,power-previous)); previous=power; dt=hours*3600; t+=dt
        dev=sum((dp*step(layers,films,area,ca,hv,t-start,n) for start,dp in changes),np.zeros(5))
        T=init+dev[0]; q=q0+dev[1]
        total=np.array([hv*init*t,q0*t,q0*t])+dev[2:]
        vent,loss,exchange=total-old; old=total
        da=ca*(T-last_air); last_air=T
        rows.append(dict(air_endpoint_C=float(T),indoor_interface_endpoint_C=float(T-films[0]*q/area),heating_J=power*dt,ventilation_loss_J=float(vent),envelope_loss_J=float(loss),air_to_fabric_J=float(exchange),air_storage_change_J=float(da),fabric_storage_change_J=float(exchange-loss),air_balance_residual_J=float(da-(power*dt-vent-exchange))))
    return rows


def self_test():
    for t in (1.,3600.,86400.):
        a=2/t
        v=invert(lambda s:np.array([1/s,1/(s+a),1/s**2],complex),t,24)
        require(np.max(np.abs(v/np.array([1,math.exp(-2),t])-1))<2e-8,'Talbot analytic inversion failed')
    print('Analytical inversion self-test: PASS')


def run(walls,room):
    require(walls['status']=='PASS_hypothetical_wall_benchmark_not_building_validation','F2A report not passed')
    require(room['status']=='PASS_hypothetical_coupled_room_benchmark_not_building_validation','F3B report not passed')
    names=('homogeneous_low','homogeneous_cast','external_insulation','internal_insulation')
    require(set(walls['cases'])==set(room['cases'])==set(names),'Unexpected cases')
    r=room['room']; films=tuple(r['film_R_m2K_W']); area=r['wall_area_m2']; ca=r['air_capacity_J_K']; hv=r['ventilation_conductance_W_K']
    require(films==(.13,.04) and area==20 and ca==60300 and abs(hv-10.05)<1e-12,'Unexpected room assumptions')
    schedule=((6,0.),(8,500.),(10,200.)); results={}
    for name in names:
        layers=walls['cases'][name]['layers_indoor_to_outdoor']
        require(all(all(math.isfinite(l[k]) and l[k]>0 for k in ('thickness_m','k_W_mK','rho_kg_m3','cp_J_kgK')) for l in layers),'Invalid material')
        require(abs(sum(l['thickness_m'] for l in layers)-.3)<1e-12,'Invalid wall thickness')
        ref=response(layers,films,area,ca,hv,schedule,24); check=response(layers,films,area,ca,hv,schedule,20)
        temperature_keys=('air_endpoint_C','indoor_interface_endpoint_C')
        energy_keys=('ventilation_loss_J','envelope_loss_J','air_to_fabric_J','air_storage_change_J','fabric_storage_change_J')
        def err(a,b,keys):
            return max(abs(x[k]-y[k]) for x,y in zip(a,b) for k in keys)
        inv_t=err(ref,check,temperature_keys); inv_e=err(ref,check,energy_keys)
        require(inv_t<1e-6 and inv_e<.1,'Contour refinement failed '+name)
        require(max(abs(x['air_balance_residual_J']) for x in ref)<.1,'Continuum air balance failed '+name)
        meshes=[]
        for mesh in room['cases'][name]['meshes']:
            rows=mesh['intervals']
            require(len(rows)==3 and all((x['duration_h'],x['heater_W'],x['outdoor_C'])==(h,p,0.) for x,(h,p) in zip(rows,schedule)),'Schedule mismatch')
            require(all(math.isfinite(x[k]) for x in rows for k in temperature_keys+energy_keys),'Nonfinite FVM result')
            meshes.append(dict(cells_per_layer=mesh['cells_per_layer'],air_error_K=err(ref,rows,('air_endpoint_C',)),surface_error_K=err(ref,rows,('indoor_interface_endpoint_C',)),energy_error_J=err(ref,rows,energy_keys),energy_errors_J={k:err(ref,rows,(k,)) for k in energy_keys}))
        require([m['cells_per_layer'] for m in meshes]==[16,32,64],'Unexpected mesh sequence')
        for key,limit in [('air_error_K',.01),('surface_error_K',.01),('energy_error_J',2000.)]:
            errors=[m[key] for m in meshes]
            require(errors[2]<limit and errors[2]<errors[1]<errors[0],f'Continuum comparison failed {name}: {key} {errors}')
        results[name]={'continuum_intervals':ref,'inversion_refinement_temperature_K':inv_t,'inversion_refinement_energy_J':inv_e,'fvm_mesh_errors':meshes}
    return {'status':'PASS_continuum_room_reference_not_building_validation','scope':'Independent mesh-free continuum solution of the F3B hypothetical civilian room heat balance; fixed films and outdoor temperature','acceptance_limits':{'air_K':.01,'surface_K':.01,'interval_energy_J':2000.,'inversion_temperature_K':1e-6,'inversion_energy_J':.1},'cases':results,'limitations':['Uses the same hypothetical geometry, constant properties, fixed films, and prescribed heater schedule as F3B.','Continuum equations are independent of spatial discretization; numerical Laplace inversion is checked by contour refinement and elementary transform self-tests, not an experimental validation.','Fabric storage is inferred from integrated flux difference.','No whole-building prediction or equipment-sizing qualification.']}


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--walls',default='geometry/reproducibility/ep06f2/wall_layers.json'); p.add_argument('--room',default='geometry/reproducibility/ep06f3/coupled_air.json'); p.add_argument('--output',required=True); a=p.parse_args()
    self_test(); w,wh=load(a.walls); room,rh=load(a.room)
    require(room['wall_report_sha256']==wh,'F3B source wall report checksum mismatch')
    result=run(w,room); result['input_sha256']={'walls':wh,'room':rh}; result['numpy_version']=np.__version__
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8',newline='\n') as f: json.dump(result,f,indent=2,allow_nan=False); f.write('\n')
    print(result['status'])
    for name,r in result['cases'].items():
        m=r['fvm_mesh_errors'][-1]
        print(name,'continuum air endpoints C:', ' '.join(f"{v['air_endpoint_C']:.6f}" for v in r['continuum_intervals']),f"FVM max air error={m['air_error_K']:.3e} K surface error={m['surface_error_K']:.3e} K energy error={m['energy_error_J']:.3e} J")
    print('Saved:',out)

if __name__=='__main__': main()
