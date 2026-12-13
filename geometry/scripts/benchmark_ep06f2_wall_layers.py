"""EP06-F2: hypothetical civilian wall assemblies; indoor heating-load sensitivity.
Reuses the existing unit-area FVM benchmark, with independent continuum harmonic
reference. No modification of the frozen network, actual material identification,
or whole-building calibration.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from benchmark_building_slab_fvm import slab, steady

SOURCE = 'https://help.iesve.com/ve2026/table_6_thermal_conductivity__specific_heat_capacity_and_density.htm'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    raw = Path(path).read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def layer(name, d, props):
    vals = [d, props['k_W_mK'], props['rho_kg_m3'], props['cp_J_kgK']]
    require(all(np.isfinite(v) and v > 0 for v in vals), 'Invalid layer properties')
    return {'material': name, 'thickness_m': float(d), **{k: float(props[k]) for k in ('k_W_mK','rho_kg_m3','cp_J_kgK')}}


def matched_thickness(total, U, films, k_mass, k_ins):
    require(all(np.isfinite(v) and v > 0 for v in (total,U,k_mass,k_ins)) and k_mass != k_ins, 'Invalid fit inputs')
    require(len(films) == 2 and all(np.isfinite(v) and v >= 0 for v in films), 'Invalid films')
    d_ins = (1/U-sum(films)-total/k_mass)/(1/k_ins-1/k_mass)
    require(0 < d_ins < total, 'No positive two-layer solution')
    return d_ins


def film_matrix(R):
    return np.array([[1.,-R],[0.,1.]], dtype=complex)


def continuum_admittance(layers, films, omega):
    # q positive from indoor to outdoor. Exp(i*omega*t) convention.
    M = film_matrix(films[0])
    for l in layers:
        k, d = l['k_W_mK'], l['thickness_m']
        gamma = np.sqrt(1j*omega*l['rho_kg_m3']*l['cp_J_kgK']/k)
        z = gamma*d
        H = np.array([[np.cosh(z), -np.sinh(z)/(k*gamma)],
                      [-k*gamma*np.sinh(z), np.cosh(z)]])
        M = H @ M
    M = film_matrix(films[1]) @ M
    # Indoor air perturbation 1 K, outdoor air perturbation zero.
    return -M[0,0]/M[0,1]


def discrete(layers, films, omega, n):
    dx, k, rho, cp = (np.concatenate([np.full(n, l[key]/n if key == 'thickness_m' else l[key]) for l in layers]) for key in ('thickness_m','k_W_mK','rho_kg_m3','cp_J_kgK'))
    c,g,K = slab(dx,k,rho,cp,films)
    s = steady(g,K,20.,0.)
    q = g*(np.r_[20.,s]-np.r_[s,0.])
    b = np.zeros(len(c)); b[0] = g[0]
    T = np.linalg.solve(K+1j*omega*np.diag(c),b)
    y = g[0]*(1-T[0]); qout = g[-1]*T[-1]
    residual = abs(y-qout-1j*omega*(c@T))
    return float(np.max(np.abs(q-q.mean()))), float(q.mean()/20), y, float(residual)


def describe(y):
    return {'real_W_m2K': float(y.real), 'imag_W_m2K': float(y.imag),
            'amplitude_W_m2K': float(abs(y)), 'phase_lead_deg': float(np.angle(y,deg=True))}


def run(audit, materials):
    require(audit['status']=='PASS_inventory_not_physical_validation','F1 audit not passed')
    ext = audit['wall_consistency']['external_wall']
    d,U = ext['thickness_m'],ext['declared_U_W_m2K']
    require(np.isclose(d,.3,rtol=0,atol=1e-12) and np.isclose(U,.4,rtol=0,atol=1e-12) and np.isclose(ext['assumed_film_R_m2K_W'],.17,rtol=0,atol=1e-12),'Unexpected F1 external wall target')
    films = (.13,.04)
    refs = materials['reference_candidates']
    # Additional illustrative reference, IES VE Table 6, Mineral Fibre Slab.
    ins = {'k_W_mK': .035, 'rho_kg_m3': 30., 'cp_J_kgK': 1000.}
    mass = refs['lightweight_cast']
    di = matched_thickness(d,U,films,mass['k_W_mK'],ins['k_W_mK'])
    m,i = layer('lightweight_cast',d-di,mass),layer('mineral_fibre_slab',di,ins)
    cases = {'homogeneous_low': [layer('lightweight_low',d,refs['lightweight_low'])],
             'homogeneous_cast': [layer('lightweight_cast',d,mass)],
             'external_insulation': [m,i], 'internal_insulation': [i,m]}
    omega=2*np.pi/86400
    results={}
    for name,layers in cases.items():
        u=1/(sum(films)+sum(l['thickness_m']/l['k_W_mK'] for l in layers))
        cap=sum(l['thickness_m']*l['rho_kg_m3']*l['cp_J_kgK'] for l in layers)
        ref=continuum_admittance(layers,films,omega)
        mesh=[]
        for n in (8,16,32,64):
            spread,uf,y,res=discrete(layers,films,omega,n)
            error=abs(y-ref)
            row={'cells_per_layer':n,'steady_U_error_W_m2K':abs(uf-u),'steady_flux_spread_W_m2':spread,'harmonic_energy_residual_W_m2':res,'complex_admittance_error_W_m2K':float(error),**describe(y)}
            if mesh: row['observed_order']=float(np.log2(mesh[-1]['complex_admittance_error_W_m2K']/error))
            require(spread<1e-8 and abs(uf-u)<1e-9 and res<1e-8,'FVM balance or steady check failed')
            mesh.append(row)
        require(mesh[-1]['complex_admittance_error_W_m2K']<.01 and all(1.8<r['observed_order']<2.2 for r in mesh[1:]),'Harmonic mesh convergence failed: '+name)
        results[name]={'layers_indoor_to_outdoor': layers,'total_thickness_m':sum(l['thickness_m'] for l in layers),'U_W_m2K':u,'areal_capacity_J_m2K':cap,'steady_heat_loss_W_m2_at_20K':20*u,'continuum_indoor_admittance':describe(ref),'mesh':mesh}
    for name in ('external_insulation','internal_insulation'):
        require(abs(results[name]['U_W_m2K']-U)<1e-12 and abs(results[name]['total_thickness_m']-d)<1e-12,'Matched assembly fit failed')
    require(abs(results['external_insulation']['areal_capacity_J_m2K']-results['internal_insulation']['areal_capacity_J_m2K'])<1e-9,'Matched assembly capacity differs')
    return {'status':'PASS_hypothetical_wall_benchmark_not_building_validation','scope':'Civilian indoor heating-load sensitivity; no actual construction identified','target':{'thickness_m':d,'U_W_m2K':U,'film_R_m2K_W_indoor_outdoor':list(films)},'mineral_fibre_slab_reference':{**ins,'source_url':SOURCE,'source_table':'Table 6, Mineral Fibre Slab','status':'scenario_only'},'forcing':{'period_h':24,'indoor_mean_C':20,'indoor_amplitude_K':1,'outdoor_C':0,'convention':'steady periodic; exp(i omega t); indoor heat flux positive into wall'},'cases':results,'limitations':['Layer thicknesses fitted to declared U and total thickness, not measured.','Film resistances are illustrative combined boundary resistances.','One-dimensional constant-property sensible conduction; no solar, moisture, thermal bridges, finishes or whole-building transient calculation.','Indoor sinusoidal heating-load sensitivity is not a thermostat recovery or equipment sizing test.']}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',default='geometry/reproducibility/ep06f1/construction_audit.json')
    p.add_argument('--materials',default='geometry/processed/FZK_material_candidates_v0_1.json')
    p.add_argument('--output',required=True)
    a=p.parse_args(); audit,ah=load(a.audit); materials,mh=load(a.materials)
    require(audit['input_sha256']['materials']==mh,'Material register hash mismatch')
    r=run(audit,materials); r['input_sha256']={'audit':ah,'materials':mh}; r['numpy_version']=np.__version__
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8',newline='\n') as f: json.dump(r,f,indent=2,allow_nan=False); f.write('\n')
    print(r['status'])
    for name,c in r['cases'].items():
        print(name, f"U={c['U_W_m2K']:.9f} W/m2K C={c['areal_capacity_J_m2K']/1000:.6f} kJ/m2K Y={c['continuum_indoor_admittance']['amplitude_W_m2K']:.6f} W/m2K",f"mesh error={c['mesh'][-1]['complex_admittance_error_W_m2K']:.3e}")
    print('Saved:',out)

if __name__=='__main__': main()
