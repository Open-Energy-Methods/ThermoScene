"""Civilian building-energy benchmark: coupled room air and 1-D wall storage.
Uses previous verified network and slab assembly. Two explicit resistance modes.
Ground remains a lumped effective proxy; unidentified constructions resistive only.
No radiation, airflow, HVAC, or missing-boundary reconstruction.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from benchmark_fzk_zone_rc import read, sha, require, exact
from benchmark_fzk_fabric_rc import build as build_rc, SCENARIOS
from benchmark_building_slab_fvm import slab


def coupled(bim, tr, mat, scenario, cells, mode):
    require(isinstance(cells,int) and cells>0 and mode in ('matched_U','material_k'), 'Invalid configuration')
    ids,names,vol,oldC,oldK,oldO,oldG,nodes,unresolved=build_rc(bim,tr,mat,scenario)
    n=len(ids); ix={g:i for i,g in enumerate(ids)}
    lookup={tuple(sorted(r['boundary_ids'])):r for r in nodes}
    elements={e['step_id']:e for e in bim['elements']}
    boundaries={r['step_id']:r for r in bim['space_boundaries']}
    sets={s['step_id']:s for s in bim['material_layer_sets']}
    C=list(oldC[:n]); edges=[]; sinks=[]; assemblies=[]
    # Independent reduced air-network reference from series resistances.
    R=np.zeros((n,n)); ro=np.zeros(n); rg=np.zeros(n)
    def add(r,a,b=None,sink=None):
        keys=tuple(sorted(r['ids'] if b is not None else [r['id']]))
        prior=lookup.get(keys); area=float(r['area_m2']); H=float(r['H_W_K']); g=np.array([H]); indices=[]; rule='BIM_resistance_only'
        if prior is not None:
            if sink=='ground':
                cc=np.array([prior['capacity_J_K']]); g=np.array([2*H,2*H]); rule='lumped_ground_proxy'
            else:
                e=elements[boundaries[keys[0]]['element']['step_id']]
                require(e['ifc_class'].startswith('IfcWall'),'Unexpected mapped nonwall')
                layers=sets[e['material_definition']['step_id']]['layers']; require(len(layers)==1,'Expected single-layer FZK wall')
                d=float(layers[0]['thickness_m']); m=mat['reference_candidates'][prior['candidate_ids'][0]]
                # Zero explicit films in regression mode reproduces the equal-half RC model at N=1.
                if mode=='matched_U': k=d*H/area; films=(0.,0.); rule='effective_U_matched_not_material_k'
                else: k=float(m['k_W_mK']); films=(.13,.13 if b is not None else .04); rule='reference_material_k_with_assumed_films'
                cc,g,_=slab(np.full(cells,d/cells),np.full(cells,k),np.full(cells,m['rho_kg_m3']),np.full(cells,m['cp_J_kgK']),films)
                cc=cc*area; g=g*area
                require(np.isclose(cc.sum(),prior['capacity_J_K'],rtol=1e-12),'Capacity mismatch')
            indices=list(range(len(C),len(C)+len(cc))); C.extend(cc.tolist())
        chain=[a]+indices
        if b is not None: chain.append(b)
        for i,j,h in zip(chain,chain[1:],g): edges.append((i,j,float(h)))
        if b is None: sinks.append((chain[-1],sink,float(g[-1])))
        hseries=float(1/np.sum(1/g))
        if b is not None:
            R[a,a]+=hseries; R[b,b]+=hseries; R[a,b]-=hseries; R[b,a]-=hseries
        else:
            R[a,a]+=hseries; (ro if sink=='outdoor' else rg)[a]+=hseries
        assemblies.append({'boundary_ids':list(keys),'mode':rule,'cells':len(indices),'area_m2':area,'H_W_K':hseries,'BIM_H_W_K':H})
    for r in tr['outdoor_records']: add(r,ix[r['zone']],sink='outdoor')
    for r in tr['ground_records']: add(r,ix[r['zone']],sink='ground')
    for r in tr['internal_links']: add(r,ix[r['zone_a']],ix[r['zone_b']])
    C=np.array(C); K=np.zeros((len(C),len(C))); O=np.zeros(len(C)); G=O.copy()
    for i,j,h in edges:
        K[i,i]+=h;K[j,j]+=h;K[i,j]-=h;K[j,i]-=h
    for i,s,h in sinks:
        K[i,i]+=h; (O if s=='outdoor' else G)[i]+=h
    require(np.allclose(K.sum(axis=1),O+G,atol=1e-10) and np.linalg.eigvalsh(K).min()>0,'Passive matrix failure')
    B=K[:n,n:]; D=K[n:,n:]
    require(np.allclose(K[:n,:n]-B@np.linalg.solve(D,B.T),R,atol=1e-9),'Series conductance reduction failed')
    for s,target in [(O,ro),(G,rg)]: require(np.allclose(s[:n]-B@np.linalg.solve(D,s[n:]),target,atol=1e-9),'Reduced reservoir forcing failed')
    require(np.isclose(C.sum(),oldC.sum(),rtol=1e-12),'Total capacity mismatch')
    if mode=='matched_U' and cells==1:
        for a,b in [(C,oldC),(K,oldK),(O,oldO),(G,oldG)]: require(np.allclose(a,b,atol=1e-10),'One-cell RC regression failed')
    if mode=='matched_U': require(np.isclose(ro.sum(),tr['outdoor_H_W_K']) and np.isclose(rg.sum(),tr['ground_proxy_H_W_K']),'BIM H regression failed')
    return ids,names,vol,C,K,O,G,ro,rg,assemblies


def simulate(model):
    ids,names,vol,C,K,O,G,ro,rg,assemblies=model; n=len(ids); b=10*G
    T0=np.full(len(C),20.); T0[n:]=np.linalg.solve(K[n:,n:],b[n:]-K[n:,:n]@T0[:n]); hold=K@T0-b
    require(np.max(np.abs(hold[n:]))<1e-8 and np.isclose(hold[:n].sum(),20*ro.sum()+10*rg.sum()),'Hold power mismatch')
    times=np.arange(73)*3600.; T,I=exact(C,K,b,T0,times)
    E=(T-T0)@C; Q=I@(O+G)-times*10*G.sum(); res=E+Q
    require(np.max(np.abs(res))<1e-2 and T.min()>=-1e-8 and T.max()<=20+1e-8,'Energy/bounds failure')
    keep,_=exact(C,K,b+hold,T0,[0,86400.]); require(np.max(np.abs(keep-T0))<1e-7,'Equilibrium failure')
    mean=T[:,:n]@vol/vol.sum()
    return {'states':len(C),'outdoor_H_W_K':float(ro.sum()),'ground_proxy_H_W_K':float(rg.sum()),'fabric_capacity_J_K':float(C[n:].sum()),'hold_power_W':float(hold[:n].sum()),'max_energy_residual_J':float(np.max(np.abs(res))),'assemblies':assemblies,'hourly':[{'hour':float(t/3600),'volume_weighted_air_C':float(m),'zone_air_C':dict(zip(ids,map(float,row[:n])))} for t,m,row in zip(times,mean,T)]}, T, T0


def temporal(model, ref, initial):
    _,_,_,C,K,O,G,*_=model; b=10*G; errors=[]
    for dt in (600,300,150):
        # Solve once for the constant backward Euler affine update, then march.
        M=K+np.diag(C/dt); update=np.linalg.solve(M,np.column_stack([np.diag(C/dt),b])); P=update[:,:-1]; f=update[:,-1]
        T=initial.copy(); integral=np.zeros_like(T)
        for _ in range(round(21600/dt)): T=P@T+f; integral+=T*dt
        err=float(np.max(np.abs(T-ref))); res=float((T-initial)@C+integral@(O+G)-21600*10*G.sum())
        require(abs(res)<.01,'Backward Euler energy failure'); errors.append({'dt_s':dt,'max_error_K':err,'energy_residual_J':res})
    require(all(a['max_error_K']>b['max_error_K'] for a,b in zip(errors,errors[1:])),'Temporal refinement failed')
    return errors


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('bim','transmission','materials','output'): p.add_argument(x)
    a=p.parse_args(); bim,tr,mat=map(read,[a.bim,a.transmission,a.materials]); require(sha(a.bim)==tr['input_sha256']['bim']==mat['input_export_sha256'],'BIM hash mismatch'); require(bim['sha256']==mat['source_ifc_sha256'],'IFC hash mismatch')
    result={'status':'civilian_partial_building_energy_numerical_benchmark_not_prediction','source_sha256':bim['sha256'],'input_sha256':{k:sha(getattr(a,k)) for k in ('bim','transmission','materials')},'assumptions':{'initial_air_C':20,'outdoor_C':0,'ground_reference_C':10,'initial_fabric':'steady with air held at 20 C','matched_U':'effective k=d*U, zero explicit films, exactly reproduces old midpoint model at one cell','material_k':'candidate wall conductivity with assumed interior 0.13 and exterior 0.04 m2 K/W films; other resistances unchanged'},'cases':{},'wall_mesh_sensitivity':{},'limitations':['Candidate areas and material properties not calibrated. Excludes unresolved boundaries, ventilation, thermal bridges, solar gains and HVAC.','Ground proxy retains one lumped storage node per record and BIM U; no soil conduction solution.','Roof, intermediate slab, doors and windows retain resistive paths without explicit storage.','Bulk air energy benchmark only. Grid refinement of zone response is not proof of spatial order for coupled building.']}
    for mode in ('matched_U','material_k'):
        for scenario in SCENARIOS:
            counts=(1,4,8,16) if mode=='matched_U' and scenario=='lightweight_cast' else (4,8,16) if scenario=='lightweight_cast' else (8,)
            history=[]
            for cells in counts:
                model=coupled(bim,tr,mat,scenario,cells,mode); s,T,T0=simulate(model); key=f'{mode}/{scenario}/N{cells}'; result['cases'][key]=s
                if cells==8 and scenario=='lightweight_cast': s['time_refinement_6h']=temporal(model,T[6],T0)
                history.append((cells,T[:,:7].copy()))
                means=[s['hourly'][h]['volume_weighted_air_C'] for h in (6,24,72)]
                print(f'{key}: states={s["states"]} | Hout={s["outdoor_H_W_K"]:.6f} W/K | hold={s["hold_power_W"]:.3f} W | mean 6/24/72h={means[0]:.3f}/{means[1]:.3f}/{means[2]:.3f} C | residual={s["max_energy_residual_J"]:.3e} J')
            if len(history)>1:
                ref=history[-1][1]; result['wall_mesh_sensitivity'][mode]=[{'cells':c,'max_hourly_zone_difference_vs_N16_K':float(np.max(np.abs(v-ref)))} for c,v in history]
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8');print('Saved:',out)
if __name__=='__main__':main()
