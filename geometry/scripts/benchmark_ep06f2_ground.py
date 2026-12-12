"""EP06-F2D: civilian floor/soil sensible conduction, unit area, hypothetical.
No identification of actual soil, ground U, or whole-building validation.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import solve_banded
from benchmark_building_slab_fvm import slab
from benchmark_ep06f2_wall_layers import load, require, layer, SOURCE


def complex_pair(z):
    return {'real':float(z.real),'imag':float(z.imag),'magnitude':float(abs(z))}


def reference(layers, soil, omega, film, depth=None):
    # Exp(i omega t); q positive toward soil. Stable input-admittance recursion.
    k=soil['k_W_mK']; gamma=np.sqrt(1j*omega*soil['rho_kg_m3']*soil['cp_J_kgK']/k)
    y=k*gamma if depth is None else k*gamma/np.tanh(gamma*depth)
    for l in reversed(layers):
        k=l['k_W_mK']; gam=np.sqrt(1j*omega*l['rho_kg_m3']*l['cp_J_kgK']/k)
        z=np.tanh(gam*l['thickness_m']); g=k*gam
        y=(y+g*z)/(1+y*z/g)
    return y/(1+film*y)


def discrete(layers, soil, omega, film, depth, n, delta):
    soil_layer=layer('synthetic_soil',depth,soil)
    stack=layers+[soil_layer]; counts=[n]*len(layers)+[round(depth/delta*n)]
    dx,k,rho,cp=(np.concatenate([np.full(m,l[key]/m if key=='thickness_m' else l[key]) for l,m in zip(stack,counts)]) for key in ('thickness_m','k_W_mK','rho_kg_m3','cp_J_kgK'))
    c,g,K=slab(dx,k,rho,cp,(film,0.))
    rhs=np.zeros(len(c)); rhs[0]=g[0]
    ab=np.zeros((3,len(c)),complex); ab[0,1:]=np.diag(K,1); ab[1]=np.diag(K)+1j*omega*c; ab[2,:-1]=np.diag(K,-1)
    t=solve_banded((1,1),ab,rhs)
    # Positive downward, 1 K room perturbation, 0 K deep boundary.
    q=g*(np.r_[1.,t]-np.r_[t,0.]); j=sum(counts[:-1]); s=1j*omega*c*t
    ab[1]=np.diag(K); steady_t=solve_banded((1,1),ab,rhs)
    U=float((g[0]*(1-steady_t[0])).real)
    expected=1/(film+sum(l['thickness_m']/l['k_W_mK'] for l in stack))
    residual=max(abs(q[0]-q[j]-s[:j].sum()),abs(q[j]-q[-1]-s[j:].sum()),abs(q[0]-q[-1]-s.sum()))
    return {'cells':len(c),'Y':q[0],'soil_flux':q[j],'deep_flux':q[-1],'slab_storage_rate':s[:j].sum(),'soil_storage_rate':s[j:].sum(),'residual':float(residual),'steady_error':abs(U-expected)}


def run(audit,materials):
    require(audit['status']=='PASS_inventory_not_physical_validation','F1 audit not passed')
    rows=[p for p in audit['paths'] if p['family']=='ground_slab']
    require(len(rows)==6 and len({p['element_id'] for p in rows})==1,'Unexpected ground inventory')
    require(all(p['declared_U_W_m2K']==.4 and p['baseline_storage_mode']=='lumped_ground_proxy' and len(p['layers'])==1 and p['layers'][0]['material_step_id']==34513 and p['layers'][0]['thickness_m']==.2 for p in rows),'Unexpected ground construction evidence')
    area=sum(p['area_m2'] for p in rows); baseline_H=sum(p['H_W_K'] for p in rows); baseline_C=sum(p['baseline_storage_J_K'] for p in rows)
    require(abs(area-101.3856)<1e-8 and abs(baseline_H-.4*area)<1e-8,'Ground inventory mismatch')
    mass=materials['reference_candidates']['reinforced_reference']; concrete=layer('reinforced_reference',.2,mass)
    require(abs(baseline_C-area*.2*mass['rho_kg_m3']*mass['cp_J_kgK'])<1e-6,'Baseline capacity mismatch')
    ins=layer('mineral_fibre_reference',.08,{'k_W_mK':.035,'rho_kg_m3':30.,'cp_J_kgK':1000.})
    cases={'bare_concrete':[concrete],'insulation_below':[concrete,ins],'insulation_above':[ins,concrete]}
    # Deliberately hypothetical parameter sweep, not identified soil classes.
    soils={name:{'k_W_mK':k,'rho_kg_m3':rho,'cp_J_kgK':1000.} for name,k,rho in [('S1',.8,1500.),('S2',1.5,2000.),('S3',2.5,2500.)]}
    film=.17; results=[]
    for name,layers in cases.items():
        for soil_name,soil in soils.items():
            for period_h in (24,8760):
                omega=2*np.pi/(period_h*3600); delta=float(np.sqrt(2*soil['k_W_mK']/(omega*soil['rho_kg_m3']*soil['cp_J_kgK'])))
                y=reference(layers,soil,omega,film); yf=reference(layers,soil,omega,film,8*delta); y4=reference(layers,soil,omega,film,4*delta)
                require(y.real>0 and abs(yf-y)<1e-5 and abs(yf-y)<abs(y4-y)+1e-12,'Deep boundary convergence failed')
                mesh=[]
                for n in (8,16,32,64):
                    d=discrete(layers,soil,omega,film,8*delta,n,delta); err=float(abs(d['Y']-yf))
                    m={'cells_per_slab_layer_and_soil_skin_depth':n,'cells':d['cells'],'complex_error_W_m2K':err,'harmonic_balance_residual_W_m2':d['residual'],'steady_error_W_m2K':d['steady_error']}
                    if mesh: m['observed_order']=float(np.log2(mesh[-1]['complex_error_W_m2K']/err))
                    require(d['residual']<1e-8 and d['steady_error']<1e-8,'FVM balance or steady limit failed')
                    mesh.append(m)
                require(mesh[-1]['complex_error_W_m2K']<.01 and all(1.7<m['observed_order']<2.3 for m in mesh[1:]),'Mesh convergence failed: '+name+' '+soil_name+' '+str(period_h))
                results.append({'construction':name,'soil':soil_name,'period_h':period_h,'skin_depth_m':delta,'finite_depth_m':8*delta,'semi_infinite_Y_W_m2K':complex_pair(y),'finite_depth_Y_W_m2K':complex_pair(yf),'depth_4delta_error_W_m2K':float(abs(y4-y)),'depth_8delta_error_W_m2K':float(abs(yf-y)),'finest_mesh':{k:complex_pair(d[k]) for k in ('Y','soil_flux','deep_flux','slab_storage_rate','soil_storage_rate')},'mesh':mesh})
    # Steady conduction through a finite column is depth-dependent, not a
    # ground-floor U-value. Preserve identical slab/insulation thicknesses.
    steady=[]
    for name,layers in cases.items():
        for sn,soil in soils.items():
            for depth in (1.,3.,10.):
                U=1/(film+sum(l['thickness_m']/l['k_W_mK'] for l in layers)+depth/soil['k_W_mK'])
                steady.append({'construction':name,'soil':sn,'depth_m':depth,'finite_column_U_W_m2K':U})
    require(all(abs(sum(l['thickness_m']*l['rho_kg_m3']*l['cp_J_kgK'] for l in cases[n])-420000-2400)<1e-8 for n in ('insulation_above','insulation_below')),'Reversed construction capacity mismatch')
    return {'status':'PASS_hypothetical_floor_soil_benchmark_not_building_validation','scope':'Civilian residential floor heat exchange; one-dimensional prescribed room-temperature harmonic forcing','baseline':{'paths':6,'unique_elements':1,'area_m2':area,'equivalent_U_W_m2K':.4,'H_W_K':baseline_H,'lumped_capacity_J_K':baseline_C},'assumed_room_film_R_m2K_W':film,'insulation_reference_source':SOURCE,'constructions':cases,'synthetic_soils':soils,'harmonic_cases':results,'finite_column_steady_sensitivity':steady,'limitations':['Soil parameters are synthetic; no site identification or moisture-dependent properties.','Insulated cases add 80 mm to the IFC 200 mm slab; not actual constructions or structural designs.','Daily and annual perturbations are independent unit-amplitude signals around an unspecified equilibrium, not EPW-driven annual loads.','No perimeter heat flow, lateral ground spreading, groundwater, foundation geometry, or standardized ground-loss calculation. Finite-column steady U is depth dependent and not comparable as a physical identification of BIM U.','No modification of frozen building network.']}


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--audit',default='geometry/reproducibility/ep06f1/construction_audit.json'); p.add_argument('--materials',default='geometry/processed/FZK_material_candidates_v0_1.json'); p.add_argument('--output',required=True); a=p.parse_args()
    audit,ah=load(a.audit); materials,mh=load(a.materials); require(audit['input_sha256']['materials']==mh,'Material register hash mismatch')
    result=run(audit,materials); result['input_sha256']={'audit':ah,'materials':mh}; result['numpy_version']=np.__version__
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8',newline='\n') as f: json.dump(result,f,indent=2,allow_nan=False); f.write('\n')
    print(result['status']); print('Ground paths:',result['baseline']['paths'],'area m2:',result['baseline']['area_m2'])
    for r in result['harmonic_cases']:
        print(r['construction'],r['soil'],f"period={r['period_h']}h delta={r['skin_depth_m']:.6f}m |Y|={r['semi_infinite_Y_W_m2K']['magnitude']:.6f} W/m2K mesh error={r['mesh'][-1]['complex_error_W_m2K']:.3e}")
    print('Saved:',out)

if __name__=='__main__': main()
