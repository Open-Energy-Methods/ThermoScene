"""EP06-F2C: hypothetical civilian roof and inter-floor slab conduction.
Fixed boundary resistances and prescribed indoor temperature perturbations.
No physical identification or change to the qualified whole-building model.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from benchmark_ep06f2_wall_layers import load, require, layer, matched_thickness, SOURCE
from benchmark_ep06f2_internal_partitions import continuum, discrete, encode


def evaluate(layers, films):
    omega = 2*np.pi/86400
    U = 1/(sum(films)+sum(l['thickness_m']/l['k_W_mK'] for l in layers))
    cap = sum(l['thickness_m']*l['rho_kg_m3']*l['cp_J_kgK'] for l in layers)
    Y = continuum(layers, films, omega)
    Y0 = U*np.array([[1.,-1.],[-1.,1.]])
    require(np.max(abs(Y-Y.T))<1e-10 and np.linalg.eigvalsh(Y.real).min()>0,
            'Continuum reciprocity/passivity failure')
    mesh=[]
    for n in (8,16,32,64):
        yy,ss,rr=discrete(layers,films,omega,n)
        err=float(np.max(abs(yy-Y)))
        row={'cells_per_layer':n,'complex_matrix_max_error_W_m2K':err,
             'steady_matrix_max_error_W_m2K':float(np.max(abs(ss-Y0))),
             'harmonic_balance_residual_W_m2':rr,
             'reciprocity_error_W_m2K':float(np.max(abs(yy-yy.T)))}
        if mesh:
            row['observed_order']=float(np.log2(mesh[-1]['complex_matrix_max_error_W_m2K']/err))
        require(row['steady_matrix_max_error_W_m2K']<1e-9 and rr<1e-8 and row['reciprocity_error_W_m2K']<1e-9,
                'FVM balance or reciprocity failed')
        mesh.append(row)
    require(mesh[-1]['complex_matrix_max_error_W_m2K']<.01 and all(1.8<r['observed_order']<2.2 for r in mesh[1:]),
            'Harmonic mesh convergence failed')
    return {'layers_A_to_B':layers,'film_R_m2K_W':list(films),'U_W_m2K':U,
            'areal_capacity_J_m2K':cap,'harmonic_matrix_W_m2K':encode(Y),
            'side_A_only_flux_amplitudes_W_m2':abs(Y[:,0]).tolist(), 'mesh':mesh}


def run(audit,materials):
    require(audit['status']=='PASS_inventory_not_physical_validation','F1 audit not passed')
    refs=materials['reference_candidates']
    ins={'k_W_mK':.035,'rho_kg_m3':30.,'cp_J_kgK':1000.}
    mass=refs['reinforced_reference']
    groups={}
    for name,count,u,films,alternate in [('roof',2,.3,(.10,.04),(.17,.04)),
                                        ('intermediate_slab',7,.5,(.10,.10),(.17,.17))]:
        rows=[p for p in audit['paths'] if p['family']==name]
        require(len(rows)==count,'Unexpected horizontal path count')
        require(all(p['declared_U_W_m2K']==u and p['baseline_storage_mode']=='resistance_only'
                    and p['baseline_storage_J_K']==0 and len(p['layers'])==1
                    and p['layers'][0]['material_step_id']==59294 and p['layers'][0]['thickness_m']==.2
                    and not p['layers'][0]['scenario_candidate_ids'] for p in rows),
                'Unexpected F1 construction evidence')
        area=sum(p['area_m2'] for p in rows); d=.2
        require(np.isclose(area,audit['families'][name]['area_m2'],rtol=0,atol=1e-10),'Area mismatch')
        # Reference films are assumed constant combined resistances; not a
        # convection correlation or a claim of standards compliance.
        di=matched_thickness(d,u,films,mass['k_W_mK'],ins['k_W_mK'])
        m=layer('reinforced_reference',d-di,mass); i=layer('mineral_fibre_slab',di,ins)
        eff={**refs['lightweight_cast'],'k_W_mK':d/(1/u-sum(films))}
        cases={'homogeneous_reinforced':[layer('reinforced_reference',d,mass)],
               'effective_U_matched_cast_capacity':[layer('effective_not_identified',d,eff)],
               'insulation_side_B':[m,i], 'insulation_side_A':[i,m]}
        results={}
        for case,layers in cases.items():
            require(abs(sum(l['thickness_m'] for l in layers)-d)<1e-12,'Thickness mismatch')
            r=evaluate(layers,films)
            if case!='homogeneous_reinforced':
                require(abs(r['U_W_m2K']-u)<1e-12,'U match failed')
            # Keep construction identical: alternate films only. Never refit layers.
            alt=evaluate(layers,alternate)
            expected=1/(1/r['U_W_m2K']-sum(films)+sum(alternate))
            require(abs(alt['U_W_m2K']-expected)<1e-12,'Alternate film check failed')
            r['alternate_fixed_films']=alt
            r['hypothetical_total_capacity_MJ_K']=area*r['areal_capacity_J_m2K']/1e6
            results[case]=r
        a,b=results['insulation_side_A'],results['insulation_side_B']
        require(abs(a['areal_capacity_J_m2K']-b['areal_capacity_J_m2K'])<1e-9,'Capacity mismatch')
        # Swap both film resistances along with the layers when checking reversal.
        reversal=float(np.max(abs(continuum(cases['insulation_side_B'],films,2*np.pi/86400)[::-1,::-1]
                   -continuum(cases['insulation_side_A'],films[::-1],2*np.pi/86400))))
        require(reversal<1e-10,'Layer and film reversal failed')
        groups[name]={'path_count':count,'unique_elements':len({p['element_id'] for p in rows}),
                      'area_m2':area,'declared_U_W_m2K':u,'thickness_m':d,
                      'baseline_storage_J_K':0.,'baseline_resistance_only_matrix_W_m2K':(u*np.array([[1.,-1.],[-1.,1.]])).tolist(),
                      'reference_film_R_m2K_W':list(films),'alternate_film_R_m2K_W':list(alternate),
                      'side_labels':'A lower/indoor, B upper/outdoor' if name=='roof' else 'A lower room, B upper room; hypothetical labels not mapped to IFC paths',
                      'layer_and_film_reversal_error_W_m2K':reversal,'cases':results}
    return {'status':'PASS_hypothetical_horizontal_benchmark_not_building_validation',
            'scope':'Civilian indoor heating load and inter-room heat exchange sensitivity',
            'forcing':{'period_h':24,'side_A_only_K':[1,0],'flux_sign':'positive into construction on both sides'},
            'mineral_fibre_slab_reference':{**ins,'source_url':SOURCE,'status':'scenario_only'},
            'families':groups,'limitations':['Both IFC material definitions remain unresolved. All layers are hypothetical; no structural suitability or code compliance asserted.',
            'Fixed reference films (upward-like) and alternate films (downward-like) are illustrative combined resistance assumptions, not time-varying convection or measured values. Actual roof inclination is not modeled.',
            'No whole-building integration, solar, moisture, thermal bridges, finishes or ground model. Only harmonic 1D prescribed boundary sensible conduction.',
            'Total hypothetical thermal capacity is an area-scaled inventory quantity, not thermally accessible mass or annual heating demand.']}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',default='geometry/reproducibility/ep06f1/construction_audit.json')
    p.add_argument('--materials',default='geometry/processed/FZK_material_candidates_v0_1.json')
    p.add_argument('--output',required=True); a=p.parse_args()
    audit,ah=load(a.audit); materials,mh=load(a.materials)
    require(audit['input_sha256']['materials']==mh,'Material register hash mismatch')
    r=run(audit,materials); r['input_sha256']={'audit':ah,'materials':mh}; r['numpy_version']=np.__version__
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8',newline='\n') as f: json.dump(r,f,indent=2,allow_nan=False); f.write('\n')
    print(r['status'])
    for family,g in r['families'].items():
        print(family,'paths:',g['path_count'],'area m2:',g['area_m2'])
        for name,c in g['cases'].items():
            print(name,f"U={c['U_W_m2K']:.9f} C={c['areal_capacity_J_m2K']/1000:.6f} Y_AA={c['side_A_only_flux_amplitudes_W_m2'][0]:.6f} alternate U={c['alternate_fixed_films']['U_W_m2K']:.9f} mesh error={c['mesh'][-1]['complex_matrix_max_error_W_m2K']:.3e}")
        print('Layer and film reversal error:',g['layer_and_film_reversal_error_W_m2K'])
    print('Saved:',out)

if __name__=='__main__': main()
