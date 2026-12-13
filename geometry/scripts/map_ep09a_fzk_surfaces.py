#!/usr/bin/env python3
"""EP09A: conservative patch geometry + verified EP08C temperature playback.
Optional source-solid exterior projection, not live Unreal mesh correspondence.
"""
import argparse,csv,json,math,os,tempfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import shapely
from shapely.geometry import Polygon
from shapely.ops import unary_union
from shapely.geometry import box
from shapely.errors import GEOSException
import compile_ep08b_fzk_network as b8
import simulate_ep08c_fzk as sim
import qualify_ep08c_refined_mesh as qual
check=b8.check
EPS=1e-9
COVERAGE=0.99
GRID=1e-10 # metres, overlay precision only; not a coverage tolerance
WINDOW_MIN_OFFSET=-.10 # FZK source window reference planes can be on the exterior frame

def load(root):
    d,src=sim.read_network(root);p=root/'geometry/processed/ep08c_refined/24h_10min/EP08C_FZK_refined_10min_report.json';r=b8.read(p);scripts=root/'geometry/scripts'
    check(r['status']==qual.PASS and r['network_sha256']==src and r['ifc_sha256']==d['ifc_sha256'] and r['hours']==24 and r['minutes']==10,'Refinement report lineage/grid')
    for k,f in [('script_sha256','qualify_ep08c_refined_mesh.py'),('solver_sha256','simulate_ep08c_fzk.py'),('graded_script_sha256','screen_ep08c_graded_mesh.py')]:check(r[k]==b8.sha(scripts/f),'Refinement script lineage '+k)
    tables={};ids=sorted(x['id'] for x in d['thermal_surface_nodes']);check(len(ids)==len(set(ids))==104,'Surface ID inventory')
    for k,c,rtol in [('n32',32,2e-7),('n64',64,2e-7),('tight32',32,2e-8)]:
        q=r['reports'][k];f=p.parent/f'{k}_10min.csv';check(q['csv_path']==f.relative_to(root).as_posix() and q['csv_sha256']==b8.sha(f) and q['cells']==c and q['rtol']==rtol and q['heated'] and q['intervals']==144 and q['physical_states']==7+27*c+22 and q['max_interval_energy_residual_J']<.02,'Refinement case identity '+k)
        with f.open(newline='',encoding='utf-8') as fp:
            reader=csv.DictReader(fp);check(len(reader.fieldnames)==len(set(reader.fieldnames)),'Duplicate CSV field');rows=[{key:float(v) for key,v in row.items()} for row in reader]
        check(len(rows)==144 and all(abs(x['hour_end']-(i+1)/6)<1e-10 and x['interval_minutes']==10 and all(math.isfinite(v) for v in x.values()) and abs(x['energy_residual_J'])<.02 for i,x in enumerate(rows)),'Prediction grid or conservation')
        check({x[:-6] for x in rows[0] if x.endswith('_end_C') and not x.endswith('_air_end_C')}==set(ids),'Surface CSV channels');check(all(abs(rows[-1][sid+'_end_C']-q['final_surface_C'][sid])<1e-9 for sid in ids),'Final temperatures mismatch');tables[k]=rows
    limits={'n64':dict(air_mean_max_K=.05,air_end_max_K=.05,surface_end_max_K=.1,heating_relative=.005),'tight32':dict(air_mean_max_K=.002,air_end_max_K=.002,surface_end_max_K=.005,heating_relative=.0005)}
    check(r['limits']==limits,'Changed criteria')
    for k,lim in limits.items():
        actual=sim.compare(tables['n32'],tables[k]);check(all(0<=actual[v]<=limit and r['gates'][k][v] is True and math.isclose(actual[v],r['comparisons'][k][v],abs_tol=1e-12,rel_tol=1e-9) for v,limit in lim.items()),'Recomputed refinement failed '+k)
    return d,tables['n32'],ids,{'network_sha256':src,'ifc_sha256':d['ifc_sha256'],'refinement_report_sha256':b8.sha(p),'n32_csv_sha256':r['reports']['n32']['csv_sha256']}

def basis(n,origin):
    n=np.asarray(n,float);check(n.shape==(3,) and np.isfinite(n).all() and abs(np.linalg.norm(n)-1)<1e-6,'Invalid normal');n/=np.linalg.norm(n);ref=np.eye(3)[np.argmin(abs(n))];u=np.cross(ref,n);u/=np.linalg.norm(u);v=np.cross(n,u);return np.asarray(origin,float),np.stack([u,v,n],axis=1)

def project(points,o,B):return (np.asarray(points,float)-o)@B

def polygons(pg):
    if pg.is_empty:return []
    if pg.geom_type=='Polygon':return [pg] if pg.area>EPS else []
    if hasattr(pg,'geoms'):return [p for g in pg.geoms for p in polygons(g)]
    return []

class TriangulationFailure(ValueError):
    def __init__(self, polygon, attempts):
        super().__init__('Triangulation lost/duplicated area; see triangulation_failure.json')
        self.details={'polygon_wkt':polygon.wkt,'polygon_area_m2':polygon.area,
                      'polygon_valid':polygon.is_valid,'attempts':attempts,
                      'shapely_version':shapely.__version__,'geos_version':shapely.geos_version_string}

def all_polygons(pg):
    # Do not silently drop positive-area slivers within a polygon being tessellated.
    if pg.is_empty:return []
    if pg.geom_type=='Polygon':return [pg] if pg.area>0 else []
    if hasattr(pg,'geoms'):return [p for g in pg.geoms for p in all_polygons(g)]
    return []

def cdt(p):
    return all_polygons(shapely.constrained_delaunay_triangles(p))

def validate_tess(p,cand):
    tol=max(1e-7,p.area*1e-9)
    if not cand:return {'count':0,'missing_m2':p.area,'outside_m2':0.,'overlap_m2':0.,'ok':False}
    triangles_ok=all(t.is_valid and t.area>0 and len(t.exterior.coords)==4 and not t.interiors for t in cand)
    u=unary_union(cand);total=math.fsum(t.area for t in cand)
    missing=p.difference(u).area;outside=u.difference(p).area;overlap=max(0.,total-u.area)
    # Retain original area limits and additionally test geometric coverage and overlap.
    ok=triangles_ok and all(t.difference(p).area<1e-9 for t in cand) and abs(total-p.area)<tol and abs(u.area-p.area)<tol and missing+outside<tol and overlap<tol
    return {'count':len(cand),'missing_m2':missing,'outside_m2':outside,'overlap_m2':overlap,'sum_area_m2':total,'union_area_m2':u.area,'ok':bool(ok)}

def split_cdt(p,axis):
    # Axis-aligned exact intersection partition; no buffering, snapping or coordinate rounding.
    coords=np.concatenate([np.asarray(r.coords) for r in [p.exterior,*p.interiors]])
    cuts=np.unique(coords[:,axis]);xmin,ymin,xmax,ymax=p.bounds;pad=max(xmax-xmin,ymax-ymin,1.)
    cand=[]
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        if hi<=lo:continue
        clip=box(lo,ymin-pad,hi,ymax+pad) if axis==0 else box(xmin-pad,lo,xmax+pad,hi)
        for part in all_polygons(p.intersection(clip)):cand.extend(cdt(part))
    return cand

def tess(pg):
    """Constrained Delaunay, with exact slab partition fallback and strict area checks."""
    check(hasattr(shapely,'constrained_delaunay_triangles'),'EP09A fix requires Shapely >= 2.1 with constrained Delaunay; install shapely==2.1.2 in .venv-ep06')
    out=[]
    for p in all_polygons(pg):
        if not p.is_valid:raise TriangulationFailure(p,[{'method':'input','error':'invalid polygon'}])
        attempts=[]
        for method,fn in [('constrained_delaunay',cdt),('x_slab_cdt',lambda q:split_cdt(q,0)),('y_slab_cdt',lambda q:split_cdt(q,1))]:
            try:
                cand=fn(p);metrics=validate_tess(p,cand);attempts.append({'method':method,**metrics})
                if metrics['ok']:
                    out.extend(np.asarray(t.exterior.coords)[:3] for t in cand);break
            except (GEOSException,ValueError) as exc:attempts.append({'method':method,'error':str(exc)})
        else:raise TriangulationFailure(p,attempts)
    return out

def boundary(b):
    rings=b['room_boundary_plane_polygons'];check(rings,'Missing room polygon');o,B=basis(b['candidate_room_outward_normal_xyz'],rings[0]['exterior_xyz_m'][0]);ps=[]
    for r in rings:
        ext=project(r['exterior_xyz_m'],o,B);holes=[project(h,o,B) for h in r['holes_xyz_m']];check(max(abs(ext[:,2]))<1e-6 and all(max(abs(h[:,2]))<1e-6 for h in holes),'Nonplanar room polygon');p=Polygon(ext[:,:2],[h[:,:2] for h in holes]);check(p.is_valid,'Invalid room polygon');ps.append(p)
    p=unary_union(ps);check(abs(sum(x.area for x in ps)-p.area)<1e-7 and abs(p.area-b['net_area_m2'])<1e-6,'Net boundary area mismatch '+b['id']);return o,B,p

def triangle_world(t,o,B,z,normal):
    xyz=o+np.c_[t,z]@B.T
    if np.dot(np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]),normal)<0:xyz=xyz[[0,2,1]]
    return xyz.tolist()

def room_patch(node,b):
    o,B,p=boundary(b);ts=[triangle_world(t,o,B,np.zeros(3),-B[:,2]) for t in tess(p)]
    return dict(surface_id=node['id'],element_guid=node['element_guid'],environment=node['adjacent_environment'],geometry_kind='IFC_room_boundary_polygon',projected_area_m2=p.area,thermal_area_m2=node['area_m2'],triangles_xyz_m=ts,normal_points_toward='room')

def exterior(node,b,mesh,registry):
    o,B,p=boundary(b);original=p;p=shapely.set_precision(p,GRID);tol_ref=max(1e-7,original.area*1e-9)
    check(original.symmetric_difference(p).area<tol_ref,'Overlay grid changed reference footprint ' + node['id']);v=np.asarray(mesh['vertices_m'],float);f=np.asarray(mesh['triangles']);check(v.ndim==2 and v.shape[1]==3 and np.isfinite(v).all() and f.ndim==2 and f.shape[1]==3 and np.issubdtype(f.dtype,np.integer) and f.min()>=0 and f.max()<len(v),'Invalid source triangles');local=project(v,o,B);candidates=[]
    min_offset=WINDOW_MIN_OFFSET if mesh.get('element_class')=='IfcWindow' else -.03
    for i,face in enumerate(f):
        xyz=local[face];n=np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]);norm=np.linalg.norm(n)
        if norm<1e-12 or abs(n[2])/norm<.99999 or xyz[:,2].min()<min_offset or xyz[:,2].max()>.65:continue
        pp=shapely.set_precision(Polygon(xyz[:,:2]),GRID);over=pp.intersection(p)
        if over.area<=EPS:continue
        # Nearly parallel only, solve exact source plane for resulting clipped vertices.
        zfit=np.linalg.solve(np.c_[xyz[:,:2],np.ones(3)],xyz[:,2]);candidates.append((float(xyz[:,2].mean()),i,over,zfit,face))
    # Frontmost along room outward normal. Never assign a lower layer twice.
    candidates.sort(key=lambda t:(-t[0],t[1]));covered=shapely.set_precision(Polygon(),GRID);triangles=[];offsets=[];pieces=[];selected=[];outside_source=[];source_plane_errors=[];coverage_growth_errors=[];degenerate_world=0
    for depth,i,over,zfit,face in candidates:
        # Fail closed if slightly sloped competing planes invalidate the depth ordering.
        for old_piece,old_zfit in selected:
            if not over.intersects(old_piece):continue
            for shared in polygons(over.intersection(old_piece)):
                xy=np.asarray(shared.exterior.coords);check(np.min(np.c_[xy,np.ones(len(xy))]@(old_zfit-zfit))>=-1e-5,'Ambiguous projected depth order '+node['id'])
        piece=over.difference(covered);parts=polygons(piece)
        if not parts:continue
        for part in parts:
            # Source triangle barycentric footprint: cross-boundary overlap guard.
            tri=local[face,:2];M=np.stack([tri[1]-tri[0],tri[2]-tri[0]],axis=1)
            def bary(r):return (np.asarray(r.coords)-tri[0])@np.linalg.inv(M).T
            bp=Polygon(bary(part.exterior),[bary(h) for h in part.interiors]);key=(node['element_guid'],i)
            for sid,old in registry[key]:check(bp.intersection(old).area<1e-7,'Exterior source triangle assigned twice: '+sid+' / '+node['id'])
            registry[key].append((node['id'],bp));pieces.append(i);selected.append((part,zfit))
            try:clipped_triangles=tess(part)
            except TriangulationFailure as exc:
                exc.details.update(surface_id=node['id'],element_guid=node['element_guid'],source_triangle_index=i,source_triangle_local_xyz=local[face].tolist(),clipped_projected_area_m2=part.area,depth_m=depth)
                raise
            for t in clipped_triangles:
                z=np.c_[t,np.ones(3)]@zfit;world=triangle_world(t,o,B,z,B[:,2]);back=project(world,o,B);outpoly=Polygon(back[:,:2])
                if outpoly.area==0:
                    degenerate_world+=1;continue
                check(outpoly.is_valid,'Invalid emitted world triangle '+node['id'])
                outside_source.append(outpoly.difference(Polygon(tri)).area)
                source_plane_errors.append(float(np.max(abs(back[:,2]-np.c_[back[:,:2],np.ones(3)]@zfit))))
                triangles.append(world);offsets.extend(z.tolist())
        prev_area=covered.area;covered=shapely.union_all([covered,*parts],grid_size=GRID)
        growth_error=math.fsum(q.area for q in parts)-(covered.area-prev_area)
        coverage_growth_errors.append(abs(growth_error))
        check(abs(growth_error)<tol_ref,'Incremental overlay area mismatch '+node['id'])
    # Validate the actual generated world-space triangles, not just clipped footprints.
    emitted=[Polygon(project(t,o,B)[:,:2]) for t in triangles];emitted_area=math.fsum(t.area for t in emitted);tol=max(1e-7,covered.area*1e-9)
    # Compare against an independently assembled eligible footprint and world-space union.
    eligible=shapely.union_all([c[2] for c in candidates],grid_size=GRID) if candidates else Polygon()
    missing_eligible=eligible.difference(covered).area
    extra_eligible=covered.difference(eligible).area
    check(missing_eligible+extra_eligible<tol,'Exterior eligible footprint mismatch '+node['id'])
    check(abs(emitted_area-covered.area)<tol,f"Exterior emitted triangle area mismatch {node['id']}: sum={emitted_area:.16g}, covered={covered.area:.16g}, tolerance={tol:.16g}")
    check(math.fsum(outside_source)<tol,f"Emitted triangles outside source faces {node['id']}: outside={math.fsum(outside_source):.16g}, tolerance={tol:.16g}")
    check(max(source_plane_errors,default=0.)<1e-8,'Emitted triangles left source plane '+node['id'])
    union=unary_union(emitted) if emitted else Polygon()
    covered_double=shapely.from_wkb(shapely.to_wkb(covered)) # remove grid metadata for independent double-precision audit
    union_difference=covered_double.symmetric_difference(union).area
    overlap=max(0.,emitted_area-union.area)
    check(union_difference<tol and overlap<tol,f"Exterior emitted coverage/overlap mismatch {node['id']}: symdiff={union_difference:.16g}, overlap={overlap:.16g}, tolerance={tol:.16g}")
    check(union.difference(original).area<tol_ref,'Exterior exceeds original unsnapped boundary '+node['id'])
    fraction=covered.area/original.area;check(fraction<=1+1e-7,'Exterior overcoverage')
    return dict(surface_id=node['id'],element_guid=node['element_guid'],environment='outdoor',geometry_kind='IFC_source_solid_frontmost_parallel_projection_candidate',projected_area_m2=covered.area,reference_projected_area_m2=original.area,thermal_area_m2=node['area_m2'],coverage_fraction=fraction,coverage_status='candidate_coverage_pass' if fraction>=COVERAGE else 'partial_or_unmatched',overlay_diagnostics={'grid_m':GRID,'minimum_search_offset_m':min_offset,'maximum_search_offset_m':.65,'original_to_grid_symdiff_m2':original.symmetric_difference(p).area,'emitted_sum_area_m2':emitted_area,'emitted_union_area_m2':union.area,'emitted_overlap_m2':overlap,'covered_emitted_symdiff_m2':union_difference,'uncovered_reference_m2':original.difference(union).area,'outside_reference_m2':union.difference(original).area,'eligible_missing_m2':missing_eligible,'eligible_extra_m2':extra_eligible,'outside_source_faces_sum_m2':math.fsum(outside_source),'max_source_plane_error_m':max(source_plane_errors,default=0.),'max_incremental_growth_error_m2':max(coverage_growth_errors,default=0.),'degenerate_world_triangles_omitted':degenerate_world,'area_tolerance_m2':tol},source_triangle_indices=sorted(set(pieces)),offset_range_m=[min(offsets),max(offsets)] if offsets else None,triangles_xyz_m=triangles,normal_points_toward='outdoor')

def mesh_load(root,d,identity):
    p=root/'geometry/processed/ep09a_ifc_mesh.json';m=b8.read(p);expected={x['element_guid'] for x in d['paths'] if x['zone_b_or_reservoir']=='outdoor'};check(m['schema_version']==1 and m['ifc_sha256']==identity['ifc_sha256'] and m['network_sha256']==identity['network_sha256'] and m['export_script_sha256']==b8.sha(root/'geometry/scripts/export_ep09a_ifc_mesh.py') and m['coordinate_system']=='IFC world XYZ metres' and set(m['expected_elements'])==expected and set(m['meshes'])|set(m['errors'])==expected and not(set(m['meshes'])&set(m['errors'])),'Source mesh provenance or inventory');paths={x['element_guid']:x for x in d['paths'] if x['zone_b_or_reservoir']=='outdoor'};check(all(v['step_id']==paths[k]['element_step_id'] and v['element_class']==paths[k]['element_class'] for k,v in m['meshes'].items()),'Source mesh element identity');return m,b8.sha(p)

def field(rows,ids):
    t=[600*(i+1) for i in range(len(rows))];vals=[[r[s+'_end_C'] for s in ids] for r in rows];check(np.isfinite(vals).all() and np.min(vals)>-273.15,'Invalid temperatures');return {'schema_version':1,'temperature_unit':'degC','time_unit':'s','sample_kind':'interval_end','time_s':t,'surface_ids':ids,'temperature_C':vals,'interpolation':'linear_visualization_only; no extrapolation or periodic wrap'}

def sample(f,t):
    times=f['time_s'];check(math.isfinite(t) and times[0]<=t<=times[-1],'Playback outside recorded interval');return np.array([np.interp(t,times,col) for col in np.asarray(f['temperature_C']).T])

def ply(path,patches,f,time):
    # Face-owned vertices deliberately not welded: thermal discontinuities remain sharp.
    vals=dict(zip(f['surface_ids'],sample(f,time)));vertices=[];faces=[]
    for p in patches:
        T=vals[p['surface_id']];color=np.asarray([np.interp(T,[-10,0,10,20,30,50],[30,35,20,240,240,255]),np.interp(T,[-10,0,10,20,30,50],[30,90,180,210,90,250]),np.interp(T,[-10,0,10,20,30,50],[130,220,210,40,25,240])],int)
        for tri in p['triangles_xyz_m']:
            i=len(vertices);vertices.extend([(*v,*color,float(T),f['surface_ids'].index(p['surface_id'])) for v in tri]);faces.append((i,i+1,i+2))
    with tempfile.NamedTemporaryFile('w',encoding='ascii',dir=path.parent,delete=False) as fp:
        tmp=fp.name;fp.write(f'ply\nformat ascii 1.0\ncomment IFC metres; physical temperature visualization, NOT infrared\nelement vertex {len(vertices)}\nproperty double x\nproperty double y\nproperty double z\nproperty uchar red\nproperty uchar green\nproperty uchar blue\nproperty double temperature_C\nproperty int surface_index\nelement face {len(faces)}\nproperty list uchar int vertex_indices\nend_header\n');fp.writelines(' '.join(map(str,v))+'\n' for v in vertices);fp.writelines('3 '+' '.join(map(str,f))+'\n' for f in faces)
    os.replace(tmp,path)

def self_test():
    b={'id':'fixture','net_area_m2':3.,'candidate_room_outward_normal_xyz':[0,0,1.],'room_boundary_plane_polygons':[{'exterior_xyz_m':[[0,0,0],[2,0,0],[2,2,0],[0,2,0],[0,0,0]],'holes_xyz_m':[[[.5,.5,0],[1.5,.5,0],[1.5,1.5,0],[.5,1.5,0],[.5,.5,0]]]}]};node={'id':'outer','element_guid':'g','area_m2':3.,'adjacent_environment':'outdoor'}
    check(len(room_patch(node,b)['triangles_xyz_m'])>=8,'Hole test');v=[[0,0,.1],[2,0,.1],[2,2,.1],[0,2,.1],[0,0,.3],[1,0,.3],[1,2,.3],[0,2,.3]];m={'vertices_m':v,'triangles':[[0,1,2],[0,2,3],[4,5,6],[4,6,7]]};reg=defaultdict(list);e=exterior(node,b,m,reg);check(abs(e['projected_area_m2']-3)<1e-8 and np.allclose(e['offset_range_m'],[.1,.3]),'Frontmost coverage');area=sum(np.linalg.norm(np.cross(np.array(t[1])-t[0],np.array(t[2])-t[0]))/2 for t in e['triangles_xyz_m']);check(abs(area-3)<1e-8,'Exterior area');
    try:exterior({**node,'id':'duplicate'},b,m,reg)
    except ValueError as exc:check('assigned twice' in str(exc),'Wrong overlap rejection')
    else:raise ValueError('Duplicate exterior assignment accepted')
    e=exterior(node,b,{'vertices_m':v,'triangles':[[4,5,6],[4,6,7]]},defaultdict(list));check(abs(e['coverage_fraction']-.5)<1e-8,'Partial coverage test');f={'time_s':[600,1200],'temperature_C':[[10,20],[20,10]]};check(np.allclose(sample(f,900),[15,15]),'Interpolation');
    try:sample(f,0)
    except ValueError:pass
    else:raise ValueError('Extrapolation accepted')
    # Near-coincident, concave, and holed geometries; tiny positive triangles must survive.
    fixtures=[Polygon([(0,0),(2,0),(2,2),(1,2),(1,1e-10),(0,1e-10)]),
              Polygon([(0,0),(4,0),(4,4),(0,4)],holes=[[(1,1),(3,1),(3,3),(1,3)]]),
              Polygon([(0,0),(1,0),(1,1),(0,1),(0,1e-10),(-1e-10,1e-10)])]
    for p in fixtures:
        check(validate_tess(p,[Polygon(t) for t in tess(p)])['ok'],'Sliver/concavity triangulation test')
        for axis in (0,1):check(validate_tess(p,split_cdt(p,axis))['ok'],'Slab fallback test')
    check(not validate_tess(fixtures[1],[Polygon([(0,0),(4,0),(4,4)])])['ok'],'Missing coverage accepted')
    check(not validate_tess(fixtures[1],cdt(fixtures[1])+cdt(fixtures[1]))['ok'],'Duplicate coverage accepted')
    # Concrete regression for the old >1e-9 m2 per-triangle filter: 400 small teeth.
    teeth=Polygon([(0,0),(1,0),(1,1)]+[(x,1+h) for i in range(400) for x,h in [(1-i/400-.0005,0),(1-i/400-.00125,1e-6),(1-i/400-.002,0)]]+[(0,1)])
    good=[Polygon(t) for t in tess(teeth)];old=[t for t in good if t.area>EPS]
    check(teeth.area-math.fsum(t.area for t in old)>1e-7,'Sliver regression no longer exercises original filter')
    check(not validate_tess(teeth,old)['ok'] and validate_tess(teeth,good)['ok'],'Cumulative small-triangle coverage regression')
    # A window boundary can lie on the exterior frame, ahead of the actual glazing.
    recessed={'vertices_m':[[0,0,-.08],[2,0,-.08],[2,2,-.08],[0,2,-.08]],'triangles':[[0,1,2],[0,2,3]],'element_class':'IfcWindow'}
    win=exterior(node,b,recessed,defaultdict(list));wall=exterior(node,b,{**recessed,'element_class':'IfcWallStandardCase'},defaultdict(list))
    check(abs(win['coverage_fraction']-1)<1e-8 and np.allclose(win['offset_range_m'],[-.08,-.08]) and wall['coverage_fraction']==0,'Window-specific inward search regression')
    # Near-coincident layered footprints; actual exported union and original face membership audited.
    near={'vertices_m':[[0,0,.1],[2,0,.1],[2,2,.1],[0,2,.1],[1e-13,0,.3],[1+1e-13,0,.3],[1+1e-13,2,.3],[1e-13,2,.3]],'triangles':[[0,1,2],[0,2,3],[4,5,6],[4,6,7]]}
    q=exterior(node,b,near,defaultdict(list));check(abs(q['coverage_fraction']-1)<1e-8 and q['overlay_diagnostics']['emitted_overlap_m2']<1e-7,'Near-coincident layered overlay regression')
    print('PASS_EP09A_fixed_precision_overlay_and_recessed_window_self_tests')
    print('PASS_EP09A_holes_frontmost_partial_overlap_playback_self_tests')
    print('PASS_EP09A_constrained_triangulation_sliver_and_coverage_self_tests')

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=Path('.'));ap.add_argument('--with-ifc-mesh',action='store_true');a=ap.parse_args();root=a.root;self_test();d,rows,ids,identity=load(root);bs={b['id']:b for b in d['boundary_surfaces']};nodes={n['id']:n for n in d['thermal_surface_nodes']};paths={p['id']:p for p in d['paths']};actor={x['element_guid']:x for x in d['unreal_element_candidates']};patches=[];unresolved=[];m=None;mesh_sha=None;reg=defaultdict(list)
    if a.with_ifc_mesh:m,mesh_sha=mesh_load(root,d,identity)
    for sid in ids:
        n=nodes[sid];gid=n['element_guid'];p=paths[n['path_id']]
        if n['geometry_reference'] is not None:q=room_patch(n,bs[n['geometry_reference']])
        elif n['adjacent_environment']=='outdoor' and m is not None and gid in m['meshes']:
            try:q=exterior(n,bs[p['surface_ids'][0]],m['meshes'][gid],reg)
            except TriangulationFailure as exc:
                diagnostic=root/'geometry/processed/ep09a/triangulation_failure.json';diagnostic.parent.mkdir(parents=True,exist_ok=True)
                b8.publish(diagnostic,{'status':'FAIL_EP09A_exterior_triangulation','provenance':identity,'ifc_mesh_sha256':mesh_sha,**exc.details});print('Saved diagnostic:',diagnostic,flush=True);raise
            except (GEOSException,ValueError,np.linalg.LinAlgError) as exc:
                diagnostic=root/'geometry/processed/ep09a/exterior_mapping_failure.json';diagnostic.parent.mkdir(parents=True,exist_ok=True)
                b8.publish(diagnostic,{'status':'FAIL_EP09A_exterior_mapping','surface_id':sid,'element_guid':gid,'error_type':type(exc).__name__,'error':str(exc),'shapely_version':shapely.__version__,'geos_version':shapely.geos_version_string,'provenance':identity,'ifc_mesh_sha256':mesh_sha});print('Saved diagnostic:',diagnostic,flush=True);raise
            if q['coverage_status']!='candidate_coverage_pass':unresolved.append({'surface_id':sid,'reason':'partial_source_solid_coverage','coverage_fraction':q['coverage_fraction']})
        else:
            unresolved.append({'surface_id':sid,'reason':'ground_proxy_not_rendered' if n['adjacent_environment']=='ground_proxy' else 'source_solid_not_available'});continue
        q['surface_index']=ids.index(sid);q['prior_actor_paths']=actor[gid]['actor_paths_from_prior_inventory'];patches.append(q)
    f=field(rows,ids);interior=[p for p in patches if p['geometry_kind']=='IFC_room_boundary_polygon'];outside=[p for p in patches if p['environment']=='outdoor'];check(len(interior)==69 and len({p['surface_id'] for p in patches})==len(patches),'Patch inventory');check(set(ids)=={p['surface_id'] for p in patches}|{x['surface_id'] for x in unresolved},'Missing surface disposition')
    out=root/'geometry/processed/ep09a'/('source_solid' if a.with_ifc_mesh else 'room_boundary');out.mkdir(parents=True,exist_ok=True);identity.update(ifc_mesh_sha256=mesh_sha,mapping_script_sha256=b8.sha(Path(__file__)),shapely_version=shapely.__version__,geos_version=shapely.geos_version_string,triangulation_method='constrained_delaunay_with_slab_fallback',exterior_overlay_grid_m=GRID,window_minimum_search_offset_m=WINDOW_MIN_OFFSET);f['provenance']=identity;b8.publish(out/'temperature_field.json',f);b8.publish(out/'surface_geometry.json',{'schema_version':1,'coordinates':'IFC world XYZ metres, right-handed; no Unreal transform applied','provenance':identity,'patches':patches,'unresolved':unresolved,'excluded_ifc_records':d['excluded_records'],'limitations':['One temperature per thermal surface, not within-surface CFD or thermal bridging.','Room-side geometry is IFC boundary geometry, not original render triangles.','Exterior clips use frontmost parallel faces of same element along outward normal; no global occlusion or live Unreal verification.','Ground proxy not rendered; 12 excluded records and uncovered shell unchanged.']})
    for t in (600,43200,86400):ply(out/f'room_{t}s.ply',interior,f,t)
    if outside and any(p['triangles_xyz_m'] for p in outside):
        for t in (600,43200,86400):ply(out/f'exterior_{t}s.ply',outside,f,t)
    else:
        for t in (600,43200,86400):
            stale=out/f'exterior_{t}s.ply'
            if stale.exists():stale.unlink()
    temps=np.array(f['temperature_C']);summary={'surface_temperature_channels':len(ids),'time_samples':len(rows),'room_boundary_patches':len(interior),'room_boundary_triangles':sum(len(p['triangles_xyz_m']) for p in interior),'room_boundary_area_m2':sum(p['projected_area_m2'] for p in interior),'max_room_geometry_vs_thermal_area_delta_m2':max(abs(p['projected_area_m2']-p['thermal_area_m2']) for p in interior),'outdoor_candidate_patches':len(outside),'outdoor_coverage_pass':sum(p['coverage_status']=='candidate_coverage_pass' for p in outside),'outdoor_coverage_area_fraction':sum(p['projected_area_m2'] for p in outside)/sum(n['area_m2'] for n in nodes.values() if n['adjacent_environment']=='outdoor'),'unresolved_surface_entries':len(unresolved),'temperature_range_C':[float(temps.min()),float(temps.max())]};status='PASS_EP09A_room_field_export_not_render_mesh_validation' if m is None else 'COMPLETE_EP09A_source_solid_mapping_diagnostic_not_unreal_validation';report={'status':status,'provenance':identity,'summary':summary,'unresolved':unresolved,'outdoor_diagnostics':[{k:v for k,v in p.items() if k!='triangles_xyz_m'} for p in outside],'output_sha256':{p.name:b8.sha(p) for p in sorted(out.iterdir()) if p.is_file() and p.name!='report.json'}};b8.publish(out/'report.json',report);print(json.dumps(summary,indent=2));print(status);print('Saved:',out/'report.json')
if __name__=='__main__':main()
