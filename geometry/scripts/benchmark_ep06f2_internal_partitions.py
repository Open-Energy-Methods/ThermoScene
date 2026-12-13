"""EP06-F2B: civilian residential partition two-room sensible heat exchange.
Hypothetical material sensitivity; not an identification of IFC constructions.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from benchmark_building_slab_fvm import slab
from benchmark_ep06f2_wall_layers import load, require, layer, matched_thickness, film_matrix


def continuum(layers, films, omega):
    M = film_matrix(films[0])
    for l in layers:
        k, d = l['k_W_mK'], l['thickness_m']
        gamma = np.sqrt(1j*omega*l['rho_kg_m3']*l['cp_J_kgK']/k)
        z = gamma*d
        M = np.array([[np.cosh(z), -np.sinh(z)/(k*gamma)],
                      [-k*gamma*np.sinh(z), np.cosh(z)]]) @ M
    M = film_matrix(films[1]) @ M
    # Both boundary fluxes positive INTO the partition.
    return np.array([[-M[0,0], 1], [1, -M[1,1]]])/M[0,1]


def discrete(layers, films, omega, n):
    dx,k,rho,cp = (np.concatenate([np.full(n, l[key]/n if key=='thickness_m' else l[key]) for l in layers]) for key in ('thickness_m','k_W_mK','rho_kg_m3','cp_J_kgK'))
    c,g,K = slab(dx,k,rho,cp,films)
    B = np.zeros((len(c),2)); B[0,0]=g[0]; B[-1,1]=g[-1]
    D = np.diag([g[0],g[-1]])
    T = np.linalg.solve(K+1j*omega*np.diag(c), B)
    Y = D-B.T@T
    steady = D-B.T@np.linalg.solve(K,B)
    residual = float(np.max(np.abs(Y.sum(axis=0)-1j*omega*(c@T))))
    return Y, steady, residual


def encode(x):
    return {'real':np.asarray(x.real).tolist(),'imag':np.asarray(x.imag).tolist(), 'magnitude':np.asarray(abs(x)).tolist()}


def run(audit,materials):
    require(audit['status']=='PASS_inventory_not_physical_validation','F1 audit not passed')
    target=audit['wall_consistency']['internal_wall']; d=target['thickness_m']; u=target['declared_U_W_m2K']; films=(.13,.13)
    require(np.allclose([d,u,target['assumed_film_R_m2K_W']],[.24,1.5,.26],rtol=0,atol=1e-12),'Unexpected F1 partition target')
    refs=materials['reference_candidates']; cases={name:[layer(name,d,refs[name])] for name in ('lightweight_low','lightweight_cast','medium_block')}
    # Effective homogeneous conductivity is fitted, not a measured material value.
    eff={**refs['lightweight_cast'],'k_W_mK':d/(1/u-sum(films))}
    cases['effective_U_matched_cast_capacity']=[layer('effective_not_identified',d,eff)]
    a,b=refs['lightweight_cast'],refs['reinforced_reference']
    db=matched_thickness(d,u,films,a['k_W_mK'],b['k_W_mK'])
    L,R=layer('lightweight_cast',d-db,a),layer('reinforced_reference',db,b)
    cases['cast_reinforced']=[L,R]; cases['reinforced_cast']=[R,L]
    omega=2*np.pi/86400; results={}
    for name,layers in cases.items():
        U=1/(sum(films)+sum(l['thickness_m']/l['k_W_mK'] for l in layers)); cap=sum(l['thickness_m']*l['rho_kg_m3']*l['cp_J_kgK'] for l in layers)
        Y=continuum(layers,films,omega); Y0=U*np.array([[1,-1],[-1,1]])
        require(np.max(abs(Y-Y.T))<1e-10 and np.linalg.eigvalsh(Y.real).min()>0,'Continuum reciprocity/passivity failure')
        mesh=[]
        for n in (8,16,32,64):
            yy,ss,rr=discrete(layers,films,omega,n); err=float(np.max(abs(yy-Y)))
            row={'cells_per_layer':n,'complex_matrix_max_error_W_m2K':err,'steady_matrix_max_error_W_m2K':float(np.max(abs(ss-Y0))), 'harmonic_balance_residual_W_m2':rr,'reciprocity_error_W_m2K':float(np.max(abs(yy-yy.T)))}
            if mesh: row['observed_order']=float(np.log2(mesh[-1]['complex_matrix_max_error_W_m2K']/err))
            require(row['steady_matrix_max_error_W_m2K']<1e-9 and rr<1e-8 and row['reciprocity_error_W_m2K']<1e-9,'FVM balance or reciprocity failed')
            mesh.append(row)
        require(mesh[-1]['complex_matrix_max_error_W_m2K']<.01 and all(1.8<r['observed_order']<2.2 for r in mesh[1:]),'Mesh convergence failed: '+name)
        results[name]={'layers_A_to_B':layers,'U_W_m2K':U,'areal_capacity_J_m2K':cap,'harmonic_matrix_W_m2K':encode(Y),'room_A_only_flux_amplitudes_W_m2':abs(Y[:,0]).tolist(),'common_mode_flux_amplitudes_W_m2':abs(Y@np.array([1.,1.])).tolist(),'differential_mode_flux_amplitudes_W_m2':abs(Y@np.array([.5,-.5])).tolist(),'mesh':mesh}
    for name in ('effective_U_matched_cast_capacity','cast_reinforced','reinforced_cast'):
        require(abs(results[name]['U_W_m2K']-u)<1e-12,'U match failed')
    forward=continuum(cases['cast_reinforced'],films,omega); reverse=continuum(cases['reinforced_cast'],films,omega)
    reversal=float(np.max(abs(forward[::-1,::-1]-reverse)))
    require(reversal<1e-10,'Layer reversal failed')
    return {'status':'PASS_hypothetical_partition_benchmark_not_building_validation','scope':'Civilian indoor two-room heat transfer only','target':{'thickness_m':d,'U_W_m2K':u,'film_R_m2K_W':list(films),'internal_wall_area_m2':audit['families']['internal_wall']['area_m2']},'forcing':{'period_h':24,'room_A_only':[1,0],'common_mode':[1,1],'differential_mode':[.5,-.5],'units':'K phasors; both fluxes positive into partition'},'cases':results,'layer_reversal_error_W_m2K':reversal,'limitations':['Reference properties are scenarios only; reinforced concrete layer is a mathematical hypothesis, not a structural specification.','No actual partition identification, whole-building integration, moisture, thermal bridges, or room convection/radiation split.','A and B are arbitrary side labels, not mapped IFC orientations.']}


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--audit',default='geometry/reproducibility/ep06f1/construction_audit.json'); p.add_argument('--materials',default='geometry/processed/FZK_material_candidates_v0_1.json'); p.add_argument('--output',required=True); a=p.parse_args()
    audit,ah=load(a.audit); materials,mh=load(a.materials); require(audit['input_sha256']['materials']==mh,'Material register hash mismatch')
    result=run(audit,materials); result['input_sha256']={'audit':ah,'materials':mh}; result['numpy_version']=np.__version__
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8',newline='\n') as f: json.dump(result,f,indent=2,allow_nan=False); f.write('\n')
    print(result['status'])
    for name,c in result['cases'].items():
        x,y=c['room_A_only_flux_amplitudes_W_m2']; print(name,f"U={c['U_W_m2K']:.9f} C={c['areal_capacity_J_m2K']/1000:.6f} Y_AA={x:.6f} |Y_BA|={y:.6f} mesh error={c['mesh'][-1]['complex_matrix_max_error_W_m2K']:.3e}")
    print('Layer reversal error:',result['layer_reversal_error_W_m2K']); print('Saved:',out)

if __name__=='__main__': main()
