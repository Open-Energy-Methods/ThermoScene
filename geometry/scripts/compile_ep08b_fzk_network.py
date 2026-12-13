#!/usr/bin/env python3
"""Compile the audited FZK-Haus IFC into a candidate surface-resolved thermal graph.
Controlled linear transmission verification only; no empirical or LWIR validation.
No writes to EP07 or existing FZK outputs. Requires numpy, scipy, shapely.
"""
import argparse, hashlib, json, math, re, tempfile, os
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.linalg import solve
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix, bmat
from shapely.geometry import Polygon
from shapely.ops import unary_union
import audit_fzk_shell_closure as shell
import benchmark_fzk_transmission as tr

TOL=1e-6
STATUS='PASS_EP08B_candidate_network_linear_verification_not_building_validation'
LIMITS={'mesh':{'air_mean_max_K':.05,'air_end_max_K':.05,'surface_end_max_K':.1,'window_state_max_K':.1,'wall_mean_max_K':.05,'wall_flux_mean_max_W_m2':.25,'heating_relative':.005},'tight':{'air_mean_max_K':.002,'air_end_max_K':.002,'surface_end_max_K':.005,'window_state_max_K':.005,'wall_mean_max_K':.002,'wall_flux_mean_max_W_m2':.02,'heating_relative':.0005}}
def check(ok,msg):
    if not ok: raise ValueError(msg)
def read(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def unique(seq,key):
    d={x[key]:x for x in seq};check(len(d)==len(seq),'Duplicate '+key);return d
def close(a,b,tol=TOL): return math.isclose(a,b,abs_tol=tol,rel_tol=1e-10)
def publish(p,data):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',encoding='utf-8',dir=p.parent,delete=False) as f:
        name=f.name;json.dump(data,f,indent=2,ensure_ascii=False,allow_nan=False);f.write('\n')
    os.replace(name,p)

def freeze(root):
    p=root/'validation/annex58/experiment1/audit'; scripts=root/'geometry/scripts'; out={}
    cpath=p/'Annex58_EP07G4A_consolidated.json';con=read(cpath);check(con['status']=='PASS_G4A_consolidation_accuracy_not_qualified' and con['hours']==888 and con['scoring_script_sha256']==sha(scripts/'qualify_ep07g4.py'),'Consolidated lineage');out['consolidated']=sha(cpath)
    for minutes in (60,10):
        path=p/f'Annex58_EP07G4_{minutes}min_numerical.json';d=read(path)
        check(d['status']=='PASS_G4_same_input_numerical_screen_accuracy_not_qualified' and d['hours']==888 and d['minutes']==minutes,'Invalid G4 status')
        check(d['qualification_script_sha256']==sha(scripts/'qualify_ep07g4.py') and d['limits']==LIMITS,'G4 script or limit mismatch')
        gp=p/f'Annex58_EP07G3B_{minutes}min.json';g=read(gp);check(g['status']=='PASS_G3B_coupled_window_scoring_accuracy_not_qualified' and g['hours']==888 and g['minutes']==minutes and g['identity']==d['reference_identity'],'G3B lineage mismatch');out[f'G3B_{minutes}']=sha(gp)
        if minutes==60:check(con['identity']==g['identity'],'G4A identity mismatch')
        for h in ('N2','O5'):
            for k in ('mesh','tight'):
                c=d['comparisons'][h][k]; gates=d['gates'][h][k]
                phases={'all':888,'initialization':48,'constant_30':168,'ROLBS':360,'reinitialization':144,'free_float_to_logged_end':168}
                check(set(c)==set(gates)==set(phases),'G4 incomplete phases')
                for ph,hrs in phases.items():
                    check(c[ph]['hours']==hrs and c[ph]['intervals']==hrs*60//minutes,'G4 duration')
                    for key,lim in d['limits'][k].items():
                        v=c[ph][key];check(math.isfinite(v) and 0<=v<=lim and gates[ph][key] is True,'G4 criterion failed')
        out[str(minutes)]=sha(path)
    return out

def compile_network(root,scenario,cells):
    p=root/'geometry/processed'; source=root/'geometry/source/AC20-FZK-Haus.ifc'
    files={k:p/f'{v}.json' for k,v in {'bim':'FZK_BIM','areas':'FZK_boundary_area_audit','adjacency':'FZK_boundary_adjacency_audit','net':'FZK_net_area_audit','solids':'FZK_space_solid_audit','coverage':'FZK_solid_coverage_audit','materials':'FZK_material_candidates_v0_1','transmission':'FZK_transmission_benchmark','reconciliation':'FZK_BIM_reconciliation'}.items()}
    d={k:read(v) for k,v in files.items()};hashes={k:sha(v) for k,v in files.items()}; ssha=sha(source)
    for k in ('areas','adjacency','net','solids','coverage','transmission'):check(d[k]['source_sha256']==ssha,'IFC lineage '+k)
    for k in ('net','coverage','transmission'):
        for key,val in d[k]['input_sha256'].items():check(hashes[key]==val,'Input lineage '+k+'/'+key)
    check(d['materials']['source_ifc_sha256']==ssha and d['materials']['input_export_sha256']==hashes['bim'],'Material lineage')
    check(d['reconciliation']['ifc_source_sha256']==ssha and d['reconciliation']['input_export_sha256']['FZK_BIM.json']==hashes['bim'],'Unreal reconciliation lineage')
    geom,bim=shell.load_geometry(source,files['bim'],files['areas']);net=d['net']; rows=unique(net['boundary_records'],'boundary_step_id'); check(set(rows)==set(geom),'Boundary identity')
    names,ext,ground,links,excluded=tr.prepare(bim,net)
    for k,items in [('outdoor_records',ext),('ground_records',ground),('internal_links',links),('excluded_records',excluded)]:check(items==d['transmission'][k],'Transmission register mismatch '+k)
    solids=unique(d['solids']['spaces'],'global_id');cov=unique(d['coverage']['spaces'],'global_id'); elems=unique(bim['elements'],'step_id'); bmap=unique(bim['space_boundaries'],'step_id'); sets=unique(bim['material_layer_sets'],'step_id'); mat=d['materials']; mapping=unique(mat['ifc_material_mapping'],'step_id')
    zones=[]
    for e in sorted((e for e in elems.values() if e['ifc_class']=='IfcSpace'),key=lambda e:int(e['name'])):
        gid=e['global_id'];s=solids[gid];v=s['candidate_volume_m3'];decl=e['properties_raw']['BaseQuantities']['NetVolume'];check(s['edge_closed'] and s['single_connected_consistently_oriented'] and close(v,decl,1e-5),'Room solid volume mismatch')
        zones.append({'guid':gid,'step_id':e['step_id'],'space_number':e['name'],'label':names[gid],'volume_m3':v,'declared_net_volume_m3':decl,'air_capacity_J_K':1.2*1005*v,'uncovered_solid_m2':cov[gid]['uncovered_solid_area_m2']})
    check(set(names)==set(solids)==set(cov)=={z['guid'] for z in zones},'Zone coverage')
    # Model context TrueNorth, not an assumed +Y direction. Source-specific STEP parser.
    raw=source.read_text(encoding='utf-8-sig'); ent={int(i):(k,a) for i,k,a in re.findall(r'#(\d+)\s*=\s*(\w+)\((.*?)\);',raw,re.S)}
    contexts=[a for k,a in ent.values() if k=='IFCGEOMETRICREPRESENTATIONCONTEXT' and "'Model'" in a];check(len(contexts)==1,'Expected model context'); ctx=contexts[0].split(',');wcs=int(ctx[-2][1:]);check(ent[wcs][0]=='IFCAXIS2PLACEMENT3D','Model WCS');wrefs=[int(x) for x in re.findall(r'#(\d+)',ent[wcs][1])];check(len(wrefs)==3,'WCS axes');vec=lambda q:np.array(list(map(float,ent[q][1].strip('()').split(','))));check(np.allclose(vec(wrefs[0]),[0,0,0]) and np.allclose(vec(wrefs[1]),[0,0,1]) and np.allclose(vec(wrefs[2]),[1,0,0]),'Nonidentity model WCS unsupported');nid=int(ctx[-1][1:]);kind,ns=ent[nid];check(kind=='IFCDIRECTION','TrueNorth missing'); north=np.array(list(map(float,ns.strip('()').split(','))));check(north.shape==(2,) and np.linalg.norm(north)>0,'Invalid TrueNorth');north/=np.linalg.norm(north);east=np.array([north[1],-north[0]])
    hosts=defaultdict(list); assignments=unique(net['opening_assignments'],'opening_boundary_step_id')
    for i,a in assignments.items():
        j=a['host_boundary_step_id'];h=geom[j];g=geom[i];t=h['t'];v=(g['pts']-t[:3,3])@t[:3,:3];pg=Polygon(v[:,:2]);check(pg.is_valid and pg.difference(h['polygon']).area<TOL and close(pg.area,a['projected_area_m2']) and close(float(v[:,2].mean()),a['plane_offset_m']),'Opening projection mismatch');hosts[j].append(pg)
    def rings(pg,t):
        def world(r):
            v=np.asarray(r.coords);return (v@t[:3,:2].T+t[:3,3]).tolist()
        parts=[pg] if pg.geom_type=='Polygon' else list(pg.geoms)
        check(all(x.geom_type=='Polygon' and x.is_valid for x in parts),'Unsupported net polygon')
        return [{'exterior_xyz_m':world(x.exterior),'holes_xyz_m':[world(r) for r in x.interiors]} for x in parts]
    surfaces={};
    for i,g in sorted(geom.items()):
        r=rows[i];b=bmap[i];t=g['t'];pg=g['polygon'];cut=unary_union(hosts[i]) if i in hosts else None
        if cut is not None:
            check(close(sum(x.area for x in hosts[i]),cut.area) and close(cut.area,r['opening_union_m2']),'Host union mismatch');pg=pg.difference(cut)
        if r['candidate_net_area_m2'] is not None:check(close(pg.area,r['candidate_net_area_m2']),'Net area mismatch '+str(i))
        normal=-t[:3,2]; # source physical planes point into rooms, verified for ground/roof below
        category=r['category'];az=None;tilt=None
        if category.startswith('outdoor_'):
            tilt=math.degrees(math.acos(float(np.clip(normal[2],-1,1))))
            if np.linalg.norm(normal[:2])>TOL:az=math.degrees(math.atan2(float(normal[:2]@east),float(normal[:2]@north)))%360
            check((normal[2]>.5 if category=='outdoor_roof_candidate' else abs(normal[2])<TOL),'Unexpected exterior normal')
        if category=='ground_candidate':check(normal[2]<-.999,'Ground inward normal convention')
        surfaces[i]={'id':f'ifc-boundary-{i}','boundary_guid':b['global_id'],'step_id':i,'space_guid':r['space_global_id'],'element_guid':b['element']['global_id'] if b['element'] else None,'element_name':r['element_name'],'category':category,'raw_area_m2':r['raw_area_m2'],'net_area_m2':r['candidate_net_area_m2'],'source_plane_normal_xyz':t[:3,2].tolist(),'candidate_room_outward_normal_xyz':normal.tolist() if r['classification'].startswith('PHYSICAL') else None,'candidate_azimuth_from_ifc_north_deg':az,'candidate_tilt_from_up_deg':tilt,'room_boundary_plane_polygons':rings(pg,t),'opening_host_boundary_step_id':assignments[i]['host_boundary_step_id'] if i in assignments else None,'active':category not in tr.EXCLUDED}
    paths=[]; used=set()
    for rec in ext+ground+links:
        ids=rec.get('ids',[rec.get('id')]); i=ids[0];b=bmap[i];e=elems[b['element']['step_id']];a=rec['area_m2'];u=rec['U_W_m2K'];category=rows[i]['category'];z=rows[i]['space_global_id'];other=rows[ids[1]]['space_global_id'] if len(ids)==2 else ('ground_proxy' if category=='ground_candidate' else 'outdoor');check(not used.intersection(ids),'Duplicate path');used.update(ids)
        if len(ids)==2:check(np.linalg.norm(np.array(surfaces[i]['source_plane_normal_xyz'])+np.array(surfaces[ids[1]]['source_plane_normal_xyz']))<TOL,'Internal normal mismatch')
        films=[.13,.13 if len(ids)==2 else .04];rc=1/u-sum(films);check(rc>0,'Nonpositive core resistance');defn=e.get('material_definition') or {};layers=sets[defn['step_id']]['layers'] if defn.get('ifc_class')=='IfcMaterialLayerSet' else []
        storage=[];mode='effective_massless_core_missing_material_data';candidate=None; material_R=rc; extra_R=0.
        if layers and len(layers)==1:
            l=layers[0];mid=l['material']['step_id']; opts=mapping[mid]['candidate_ids'];candidate=scenario if e['ifc_class'].startswith('IfcWall') else ('reinforced_reference' if category=='ground_candidate' else None)
            if candidate:
                check(candidate in opts,'Unmapped material candidate');m=mat['reference_candidates'][candidate];th=l['thickness_m'];k=th/rc
                if category=='ground_candidate':
                    k=m['k_W_mK'];material_R=th/k;extra_R=rc-material_R;check(extra_R>0,'Nonpositive residual ground proxy R')
                storage=[{'thickness_m':th,'cells':cells,'effective_k_W_mK':k,'candidate_k_W_mK':m['k_W_mK'],'candidate_rho_kg_m3':m['rho_kg_m3'],'candidate_cp_J_kgK':m['cp_J_kgK'],'candidate_id':candidate,'capacity_J_K':a*th*m['rho_kg_m3']*m['cp_J_kgK']}];mode='matched_declared_U_candidate_storage' if category!='ground_candidate' else 'matched_ground_proxy_U_candidate_slab_storage_not_soil'
        paths.append({'id':'path-'+'-'.join(map(str,ids)),'element_guid':e['global_id'],'element_step_id':e['step_id'],'element_class':e['ifc_class'],'element_name':e['name'],'category':category,'boundary_step_ids':ids,'zone_a':z,'zone_b_or_reservoir':other,'area_m2':a,'declared_U_W_m2K':u,'H_W_K':a*u,'reference_film_R_m2K_W':films,'core_R_m2K_W':rc,'material_R_m2K_W':material_R,'reservoir_extra_R_m2K_W':extra_R,'storage_mode':mode,'source_layers':layers,'candidate_storage_layers':storage,'surface_ids':[surfaces[i]['id'],surfaces[ids[1]]['id'] if len(ids)==2 else f'proxy-exterior-{i}'],'external_side_geometry_status':'not_applicable_internal' if len(ids)==2 else 'thermal_proxy_only_not_exterior_mesh'})
    check(used=={i for i,s in surfaces.items() if s['active']} and len(used)==69,'Active boundary coverage');check(len(paths)==52 and len(zones)==7,'Path inventory');check(len({s for pth in paths for s in pth['surface_ids']})==2*len(paths),'Surface identity')
    actor_index=unique(d['reconciliation']['elements'],'ifc_global_id');active_elements=sorted({p['element_guid'] for p in paths});actor_candidates=[]
    for gid in active_elements:
        r=actor_index[gid];check(r['ifc_step_id']==next(p['element_step_id'] for p in paths if p['element_guid']==gid),'Unreal element identity');actor_candidates.append({'element_guid':gid,'actor_paths_from_prior_inventory':r['unreal_actor_paths'],'mesh_component_count_from_prior_inventory':r['mesh_component_count'],'status':'prior_inventory_candidate_not_live_mapping'})
    nodes=[]
    for path in paths:
        for side,sid in enumerate(path['surface_ids']):
            bound=path['boundary_step_ids'][side] if side<len(path['boundary_step_ids']) else None
            nodes.append({'id':sid,'path_id':path['id'],'side_index':side,'element_guid':path['element_guid'],'adjacent_environment':path['zone_a'] if side==0 else path['zone_b_or_reservoir'],'area_m2':path['area_m2'],'boundary_step_id':bound,'geometry_reference':surfaces[bound]['id'] if bound is not None else None,'geometry_status':'ifc_room_side_candidate' if bound is not None else 'thermal_proxy_no_exterior_mesh'})
    check(len(nodes)==104 and len({n['id'] for n in nodes})==104,'Thermal node registry')
    return {'status':STATUS,'ifc_sha256':ssha,'input_sha256':hashes,'ep07_reports_sha256':freeze(root),'compiler_sha256':sha(Path(__file__)),'dependency_sha256':{name:sha(root/'geometry/scripts'/name) for name in ('audit_fzk_shell_closure.py','benchmark_fzk_transmission.py')},'scenario':scenario,'cells_per_mapped_layer':cells,'ifc_true_north_xy':north.tolist(),'zones':zones,'boundary_surfaces':list(surfaces.values()),'thermal_surface_nodes':nodes,'unreal_element_candidates':actor_candidates,'paths':paths,'excluded_records':excluded,'virtual_coincidence_diagnostics':net['virtual_coincidence_diagnostics'],'summary':{'zones':len(zones),'volume_m3':sum(z['volume_m3'] for z in zones),'boundary_records':len(surfaces),'active_boundary_records':len(used),'excluded_boundary_records':len(excluded),'paths':len(paths),'unique_active_elements':len(active_elements),'elements_with_prior_actor_candidates':sum(bool(a['actor_paths_from_prior_inventory']) for a in actor_candidates),'surface_nodes':2*len(paths),'path_categories':dict(Counter(p['category'] for p in paths)),'storage_modes':dict(Counter(p['storage_mode'] for p in paths)),'uncovered_solid_m2':d['coverage']['summary']['total_uncovered_solid_m2']},'limitations':['Source-specific IFC audit; no general IFC support. Room-side boundary geometry is not the exterior render mesh. Prior Unreal actor paths are candidate inventory links, not verified live mesh assignments. Exterior normals inferred from physical plane convention; geographic alignment beyond IFC TrueNorth unverified.','Candidate net areas and U values are not measured. Six material records lack required physical properties; effective conductivities preserve declared U and are not material identifications.','Reference films are total effective resistances for linear transmission only. Do not combine with separate longwave radiation. Ground has candidate concrete conductivity plus residual massless reservoir resistance, not identified soil.','No explicit glazing/frame split, blind data, roof/slab storage for unresolved Solid material, actual soil, solar, airflow, thermal bridges, nonlinear radiation, HVAC or empirical prediction.','Virtual faces and unresolved external slab have no assigned heat flow; uncovered solid area left unfilled. No closed radiation enclosure claim.','G4 reports checked, not raw predictions; prior local EP08A verification attested cache checks. FZK does not inherit empirical or numerical qualification.']}

def verify_network(d):
    # Assemble energy-conserving conductance graph with explicit massless surfaces.
    z=d['zones']; ix={x['guid']:i for i,x in enumerate(z)}; C=[x['air_capacity_J_K'] for x in z]; edges=[]; sinks=[]; labels=[]; expected=np.zeros((len(z),len(z))); expectedB=np.zeros((len(z),2)); nmat=0
    for p in d['paths']:
        a=ix[p['zone_a']];b=ix.get(p['zone_b_or_reservoir']);area=p['area_m2'];H=p['H_W_K'];sinks_idx=0 if p['zone_b_or_reservoir']=='outdoor' else 1
        expected[a,a]+=H
        if b is None:expectedB[a,sinks_idx]+=H
        else:expected[b,b]+=H;expected[a,b]-=H;expected[b,a]-=H
        left=('s',p['surface_ids'][0]);right=('s',p['surface_ids'][1]);labels.extend([left,right]);edges.append((a,left,area/p['reference_film_R_m2K_W'][0]));layers=p['candidate_storage_layers']
        if layers:
            l=layers[0];n=l['cells'];ids=list(range(len(C),len(C)+n));C.extend([l['capacity_J_K']/n]*n);nmat+=n;g=area*n/p['material_R_m2K_W'];chain=[left]+ids+[right]
            for i,(v,w) in enumerate(zip(chain,chain[1:])):edges.append((v,w,g*(2 if i in (0,n) else 1)))
        else:edges.append((left,right,area/p['core_R_m2K_W']))
        h=area/(p['reference_film_R_m2K_W'][1]+p['reservoir_extra_R_m2K_W'])
        if b is None:sinks.append((right,sinks_idx,h))
        else:edges.append((right,b,h))
    N=len(C);sidx={x:N+i for i,x in enumerate(labels)};L=np.zeros((N+len(labels),N+len(labels)));B=np.zeros((len(L),2));idx=lambda i:i if isinstance(i,int) else sidx[i]
    for v,w,h in edges:
        i,j=idx(v),idx(w);L[i,i]+=h;L[j,j]+=h;L[i,j]-=h;L[j,i]-=h
    for v,k,h in sinks:i=idx(v);L[i,i]+=h;B[i,k]+=h
    check(np.max(abs(L.sum(axis=1)-B.sum(axis=1)))<1e-8,'Graph row conservation');check(np.max(abs(L-L.T))<1e-12,'Graph reciprocity')
    # Independent series reduction: eliminate all non-air unknowns, recover old U network.
    nz=len(z);D=L[nz:,nz:];X=solve(D,np.column_stack([L[nz:,:nz],B[nz:]]),assume_a='pos');R=L[:nz,:nz]-L[:nz,nz:]@X[:,:nz];RB=B[:nz]-L[:nz,nz:]@X[:,nz:];dr=float(np.max(abs(R-expected)));db=float(np.max(abs(RB-expectedB)));check(max(dr,db)<1e-8,'Declared U Schur regression')
    # Eliminate massless surface nodes only. Exact conservation checked on the reduced system.
    D=L[N:,N:];X=solve(D,np.column_stack([L[N:,:N],B[N:]]),assume_a='pos');K=L[:N,:N]-L[:N,N:]@X[:,:N];F=B[:N]-L[:N,N:]@X[:,N:];C=np.asarray(C);check(np.min(C)>0 and np.max(abs(K.sum(axis=1)-F.sum(axis=1)))<1e-8,'Reduced graph conservation')
    check(np.max(abs(K@np.full(N,20.)-F@np.array([20.,20.])))<1e-7,'Isothermal equilibrium')
    # With all air held at 20 C, outside 0 C, ground proxy 10 C.
    res=np.array([0.,10.]);T0=np.full(N,20.);T0[nz:]=solve(K[nz:,nz:],F[nz:]@res-K[nz:,:nz]@T0[:nz],assume_a='pos');hold=K@T0-F@res;expected_hold=expected@T0[:nz]-expectedB@res;check(np.max(abs(hold[:nz]-expected_hold))<1e-7 and np.max(abs(hold[nz:]))<1e-7,'Hold regression')
    # 24 h free cooling; integrate the net reservoir power ledger in joules.
    Q=F@res; fsum=F.sum(axis=1);A=csc_matrix(-K/C[:,None]);J=bmat([[A,csc_matrix((N,1))],[-csc_matrix(fsum[None,:]),csc_matrix((1,1))]],format='csc');
    def rhs(t,y):return np.r_[(Q-K@y[:N])/C,Q.sum()-fsum@y[:N]]
    sol=solve_ivp(rhs,(0,86400),np.r_[T0,0.],method='BDF',jac=J,rtol=2e-8,atol=np.r_[np.full(N,1e-9),1e-4],max_step=600,t_eval=np.arange(25)*3600.);check(sol.success and np.isfinite(sol.y).all(),'Cooling solve failed');resid=(sol.y[:N]-T0[:,None]).T@C-sol.y[N];err=float(np.max(abs(resid)));check(err<.02 and sol.y[:N].min()>=-1e-7 and sol.y[:N].max()<=20+1e-7,'Cooling energy/bounds')
    surface_final=-X[:,:N]@sol.y[:N,-1]+X[:,N:]@res;check(np.isfinite(surface_final).all() and np.max(abs(L[N:,:N]@sol.y[:N,-1]+L[N:,N:]@surface_final-B[N:]@res))<1e-7,'Surface residual')
    return {'dynamic_air_states':nz,'dynamic_material_states':nmat,'algebraic_surface_states':len(labels),'steady_air_matrix_max_delta_W_K':dr,'steady_reservoir_matrix_max_delta_W_K':db,'outdoor_H_W_K':float(expectedB[:,0].sum()),'ground_proxy_H_W_K':float(expectedB[:,1].sum()),'internal_H_W_K_once':float(sum(p['H_W_K'] for p in d['paths'] if p['zone_b_or_reservoir'] in ix)),'hold_power_W':float(hold[:nz].sum()),'max_24h_energy_residual_J':err,'final_air_C':dict(zip([x['guid'] for x in z],sol.y[:nz,-1].tolist())),'final_surface_C':dict(zip([x[1] for x in labels],surface_final.tolist())),'scope':'linear prescribed reservoir, no solar or ventilation; not full EP07 physics transfer'}

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=Path('.'));ap.add_argument('--scenario',choices=['lightweight_low','lightweight_cast','medium_block'],default='lightweight_cast');ap.add_argument('--cells',type=int,default=16);ap.add_argument('--output',type=Path);a=ap.parse_args();check(1<=a.cells<=64,'Invalid mesh');d=compile_network(a.root,a.scenario,a.cells);d['verification']=verify_network(d);p=a.output or a.root/'geometry/processed/EP08B_FZK_candidate_network.json';publish(p,d);print(json.dumps(d['summary'],indent=2));print(json.dumps({k:v for k,v in d['verification'].items() if k!='final_surface_C'},indent=2));print(STATUS);print('Saved:',p)
if __name__=='__main__':main()
