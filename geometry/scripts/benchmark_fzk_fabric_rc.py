"""Civilian building energy: effective fabric storage sensitivity benchmark.
Run alongside benchmark_fzk_zone_rc.py. No calibrated material properties.
Uses BIM U-values for total resistance; reference rho and cp for storage only.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from benchmark_fzk_zone_rc import read, sha, require, network, exact, backward_euler, RHO, CP

SCENARIOS = ('lightweight_low','lightweight_cast','medium_block')

def build(bim,tr,mat,scenario):
    ids,names,vol,ho,hg,L=network(bim,tr)
    n=len(ids); ix={g:i for i,g in enumerate(ids)}
    elements={e['step_id']:e for e in bim['elements']}
    boundaries={r['step_id']:r for r in bim['space_boundaries']}
    sets={s['step_id']:s for s in bim['material_layer_sets']}
    maps={m['step_id']:m['candidate_ids'] for m in mat['ifc_material_mapping']}
    caps=list(RHO*CP*vol); edges=[]; sinks=[]; nodes=[]; unresolved=[]
    def add(r, a, b=None, sink=None):
        keys=r['ids'] if b is not None else [r['id']]
        eids={boundaries[k]['element']['step_id'] for k in keys}
        require(len(eids)==1,'Mismatched element pair')
        e=elements[eids.pop()]; md=e.get('material_definition') or {}; layers=sets.get(md.get('step_id'),{}).get('layers',[])
        H=float(r['H_W_K']); area=float(r['area_m2']); selected=[]; cap=0.
        for layer in layers:
            mid=layer['material']['step_id']; candidates=maps.get(mid,[])
            chosen=scenario if scenario in candidates else 'reinforced_reference' if 'reinforced_reference' in candidates else None
            if chosen is None: break
            m=mat['reference_candidates'][chosen]; d=float(layer['thickness_m']); val=area*d*m['rho_kg_m3']*m['cp_J_kgK']; require(np.isfinite(val) and val>0,'Invalid capacity'); cap+=val; selected.append(chosen)
        if not layers or len(selected)!=len(layers):
            unresolved.append({'element':e['name'],'boundary_ids':keys,'reason':'no complete mapped layer storage','area_m2':area})
            if b is not None: edges.append((a,b,H))
            else: sinks.append((a,sink,H))
            return
        k=len(caps); caps.append(cap); edges.append((a,k,2*H))
        if b is not None: edges.append((k,b,2*H))
        else: sinks.append((k,sink,2*H))
        nodes.append({'node':k,'element':e['name'],'boundary_ids':keys,'area_m2':area,'capacity_J_K':cap,'candidate_ids':selected,'zone_a':ids[a],'zone_b':ids[b] if b is not None else None,'sink':sink})
    for r in tr['outdoor_records']: add(r,ix[r['zone']],sink='outdoor')
    for r in tr['ground_records']: add(r,ix[r['zone']],sink='ground')
    for r in tr['internal_links']: add(r,ix[r['zone_a']],ix[r['zone_b']])
    C=np.array(caps); K=np.zeros((len(C),len(C))); O=np.zeros(len(C)); G=O.copy()
    for i,j,h in edges:
        K[i,i]+=h;K[j,j]+=h;K[i,j]-=h;K[j,i]-=h
    for i,s,h in sinks:
        K[i,i]+=h; (O if s=='outdoor' else G)[i]+=h
    require(np.allclose(K.sum(axis=1),O+G) and np.linalg.eigvalsh(K).min()>0,'Invalid passive network')
    # Eliminate mass nodes to compare the original steady-state network.
    A=K[:n,:n]; B=K[:n,n:]; D=K[n:,n:]
    reduced=A-B@np.linalg.solve(D,B.T)
    require(np.allclose(reduced,L+np.diag(ho+hg),atol=1e-10),'Reduced conductance mismatch')
    for s,ref in [(O,ho),(G,hg)]: require(np.allclose(s[:n]-B@np.linalg.solve(D,s[n:]),ref,atol=1e-10),'Reduced forcing mismatch')
    return ids,names,vol,C,K,O,G,nodes,unresolved

def tests():
    # Series resistance with one storage node: capacity must not alter DC conductance.
    K=np.array([[8.,-8.],[-8.,16.]])
    require(np.isclose(K[0,0]-K[0,1]**2/K[1,1],4),'Series resistance')
    # Two isolated capacitances exchange heat but conserve energy.
    C=np.array([100.,200.]); T,_=exact(C,[[4.,-4.],[-4.,4.]],[0.,0.],[30.,10.],[0,20,500]); require(np.allclose(T@C,5000),'Insulated conservation')
    # Equilibrium with one intermediate node and one prescribed reservoir.
    T,_=exact([100.,200.],K,[80.,80.],[30.,20.],[0,100]); require(np.allclose(T,[[30.,20.],[30.,20.]]),'Maintained equilibrium')
    return 3

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('bim');p.add_argument('transmission');p.add_argument('materials');p.add_argument('output');a=p.parse_args()
    count=tests();bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]);require(sha(a.bim)==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch');require(bim['sha256']==mat['source_ifc_sha256'],'IFC hash mismatch')
    result={'status':'civilian_building_effective_fabric_storage_sensitivity_not_prediction','source_sha256':bim['sha256'],'input_sha256':{k:sha(getattr(a,k)) for k in ('bim','transmission','materials')},'synthetic_tests':count,'assumptions':{'indoor_initial_C':20,'outdoor_C':0,'ground_reference_C':10,'fabric_initialization':'steady state with prescribed air temperatures','resistance':'BIM U retained, equal resistance halves around each storage node','air_density_kg_m3':RHO,'air_cp_J_kgK':CP},'scenarios':{},'limitations':['Hybrid effective RC: candidate material conductivity is not used; rho and cp are scenario values only.','Storage uses candidate net boundary area times layer thickness; not independently measured material volume.','One midpoint per boundary or internal pair; no resolved temperature gradients.','Unmapped constructions retain resistance but no storage. Ground is a prescribed proxy.','Excluded boundaries, airflow, gains, bridges and HVAC dynamics remain omitted.','Bulk air energy benchmark, not surface temperatures or a validated building forecast.']}
    print('Synthetic tests:',count)
    for scenario in SCENARIOS:
        ids,names,vol,C,K,O,G,nodes,unresolved=build(bim,tr,mat,scenario);n=len(ids); b=10*G;T0=np.full(len(C),20.);T0[n:]=np.linalg.solve(K[n:,n:],b[n:]-K[n:,:n]@T0[:n]);hold=K@T0-b
        require(np.max(np.abs(hold[n:]))<1e-8 and np.isclose(hold[:n].sum(),tr['cases']['reference_20_0_10']['partial_transmission_total_W']),'Hold mismatch')
        ts=np.arange(73)*3600.;T,I=exact(C,K,b,T0,ts); residual=(T-T0)@C+I@(O+G)-ts*10*G.sum()
        require(np.max(np.abs(residual))<1e-3 and np.min(T)>=-1e-8 and np.max(T)<=20+1e-8,'Energy or passive bound failure')
        Ht,_=exact(C,K,b+hold,T0,[0,86400]);require(np.max(np.abs(Ht-T0))<1e-8,'Hold failed')
        conv=[]
        for dt in (600,300,150):
            end,_=backward_euler(C,K,b,T0,21600.,dt);conv.append({'dt_s':dt,'max_abs_error_K':float(np.max(np.abs(end-T[6])))})
        require(all(x['max_abs_error_K']>y['max_abs_error_K'] for x,y in zip(conv,conv[1:])),'Convergence failed')
        mean=T[:,:n]@vol/vol.sum(); s={'fabric_nodes':nodes,'unmapped_storage_records':unresolved,'air_capacity_J_K':float(C[:n].sum()),'fabric_capacity_J_K':float(C[n:].sum()),'hold_power_W':float(hold[:n].sum()),'max_energy_residual_J':float(np.max(np.abs(residual))),'convergence':conv,'hourly':[{'hour':float(t/3600),'volume_weighted_air_C':float(m),'zone_air_C':dict(zip(ids,map(float,row[:n])))} for t,m,row in zip(ts,mean,T)],'equilibrium_air_C':dict(zip(ids,map(float,np.linalg.solve(K,b)[:n])))};result['scenarios'][scenario]=s
        print(f'{scenario}: nodes={len(nodes)} | fabric={C[n:].sum()/1e6:.3f} MJ/K | mean 6h={mean[6]:.3f} C | 24h={mean[24]:.3f} C | 72h={mean[72]:.3f} C | hold={hold[:n].sum():.3f} W | residual={np.max(np.abs(residual)):.3e} J')
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8');print('Saved:',out)
if __name__=='__main__':main()
