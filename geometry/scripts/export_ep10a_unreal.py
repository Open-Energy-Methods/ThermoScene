#!/usr/bin/env python3
"""EP10A: standalone Unreal mesh + surface playback payload, no thermal rerun."""
import argparse, json
from pathlib import Path
import numpy as np
import shapely
from shapely.geometry import Polygon
import render_ep09b_lwir as cam
import map_ep09a_fzk_surfaces as a9
import compile_ep08b_fzk_network as b8
check=b8.check
GRID=1e-10
STATUS='PASS_EP10A_offline_unreal_payload_not_live_engine_validation'

def area(t):
    return .5*np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)

def source_remainder(src,sl,tri,labels,reg):
    # Subtract mapped coplanar portions from source triangles, instead of using a depth offset.
    # Source geometry and thermal area ledger remain unchanged.
    pe=np.array([p['source_element_index'] for p in reg]);out=[];removed=0.;errors=[];modified=0
    for e in sorted(set(sl)):
        m=tri[pe[labels]==e];mn=m.min(axis=1);mx=m.max(axis=1)
        for t in src[sl==e]:
            v=np.cross(t[1]-t[0],t[2]-t[0]);norm=np.linalg.norm(v)
            if norm==0:continue
            n=v/norm;keep=np.all(mx>=t.min(axis=0)-1e-8,axis=1)&np.all(mn<=t.max(axis=0)+1e-8,axis=1)&(np.max(abs((m-t[0])@n),axis=1)<1e-8)
            if not keep.any():out.append(t);continue
            o,B=a9.basis(n,t[0]);p=Polygon(((t-o)@B)[:,:2]);parts=[]
            for q in (m[keep]-o)@B:
                g=Polygon(q[:,:2]);
                if g.area>0 and g.is_valid:parts.append(g)
            if not parts:out.append(t);continue
            u=shapely.union_all(parts,grid_size=GRID);cut=shapely.intersection(p,u,grid_size=GRID)
            if cut.area<1e-15:out.append(t);continue
            rem=shapely.difference(p,u,grid_size=GRID);ts=a9.tess(rem);ar=sum(Polygon(x).area for x in ts);err=abs(ar+cut.area-p.area);check(err<max(1e-7,p.area*1e-9),'Source remainder area closure');errors.append(err);modified+=1;removed+=cut.area
            out.extend(np.array(a9.triangle_world(q,o,B,np.zeros(3),n)) for q in ts)
    return np.array(out),{'modified_source_triangles':modified,'removed_coplanar_area_m2':removed,'max_source_partition_area_error_m2':max(errors,default=0.)}

def transform(t,origin):
    # Unreal standalone frame: +X model axis, +Y reflected, +Z up; cm.
    return ((t-origin)*np.array([100.,-100.,100.]))[:,[0,2,1],:]

def section(t,origin):
    ue=transform(t,origin);render=ue.astype(np.float32).astype(float);a=area(t);ar=area(render)/1e4;keep=ar>1e-16
    lost=float(a[~keep].sum());err=float(abs(ar[keep].sum()-a.sum()));check(lost<1e-6 and err<max(1e-5,a.sum()*2e-6),'Render quantization area budget')
    return render[keep].reshape(-1,3).tolist(),render[keep],{'input_triangles':len(t),'render_triangles':int(keep.sum()),'dropped_area_m2':lost,'area_delta_m2':err}

def prepare(root,report):
    rows,f,reg,tri,lab,src,sl,elements,prov=cam.load(root);r=b8.read(report);p=report.parent
    check(r['status']==cam.STATUS and r['visible_surface_count']==29 and all(r['provenance'][k]==v for k,v in prov.items()),'EP09B report lineage')
    check(r['provenance']['renderer_sha256']==b8.sha(root/'geometry/scripts/render_ep09b_lwir.py') and r['provenance']['attenuation_m_inverse']==0.,'Require unattenuated reference camera')
    for name,digest in r['output_sha256'].items():check(Path(name).name==name and b8.sha(p/name)==digest,'Camera output checksum '+name)
    rad=b8.read(p/'surface_radiance.json');check(rad['provenance']==r['provenance'] and rad['surface_registry']==reg and rad['time_s']==f['time_s'],'Radiance registry lineage')
    T=np.array(rad['physical_temperature_C']);L=np.array(rad['leaving_band_W_m2_sr']);A=np.array(rad['apparent_blackbody_C_no_atmosphere']);check(T.shape==L.shape==A.shape==(144,29) and all(np.isfinite(v).all() for v in (T,L,A)) and np.all(L>0),'Invalid playback samples')
    B=cam.Band();check(np.max(abs(T-np.array(f['temperature_C'])[:,[q['surface_index'] for q in reg]]))<1e-9 and np.max(abs(B(A+273.15)-L))<1e-8,'Thermal/radiance identity')
    rem,stats=source_remainder(src,sl,tri,lab,reg);origin=(src.min(axis=(0,1))+src.max(axis=(0,1)))/2;origin[2]=src.min(axis=(0,1))[2];sections=[];audit=[];world=[];labels=[]
    for i,q in enumerate(reg):
        vertices,rt,st=section(tri[lab==i],origin);sections.append({'id':q['surface_id'],'guid':q['element_guid'],'vertices_cm':vertices});audit.append(st);world.extend(rt*np.array([.01,-.01,.01])+origin);labels.extend([i]*len(rt))
    verts,rt,st=section(rem,origin);sections.append({'id':'unmodelled_source_remainder','guid':'','vertices_cm':verts});audit.append(st);world.extend(rt*np.array([.01,-.01,.01])+origin);labels.extend([-2]*len(rt))
    # Ray audit of float32 geometry, not an actual Unreal rasterization.
    world=np.array(world);labels=np.array(labels);views=[]
    for q in sorted(p.glob('*_camera.json')):
        v=b8.read(q);cc=cam.camera(v['origin_IFC_m'],v['target_IFC_m'],v['width'],v['height'],v['horizontal_fov_deg']);z,ix=cam.trace(cc,world,labels);stem=q.name.removesuffix('_camera.json');frame=next(p.glob(stem+'_*s.npz'))
        with np.load(frame) as old:
            ref=np.where(old['mask']==1,old['patch_index'],np.where(old['mask']==2,-2,-1));new=np.where(np.isfinite(z),ix,-1);same=float(np.mean(ref==new));bld=(ref!=-1)|(new!=-1);building_agreement=float(np.mean(ref[bld]==new[bld]));diff=int(np.count_nonzero(ref!=new));wrong=int(np.count_nonzero((ref>=0)&(new>=0)&(ref!=new)));check(same>.999 and building_agreement>.999 and wrong<=2,'Render geometry pixel correspondence '+stem);views.append({'view':stem,'all_pixel_agreement':same,'building_pixel_agreement':building_agreement,'different_pixels':diff,'wrong_mapped_patch_pixels':wrong,'reference_building_pixels':int((ref!=-1).sum())})
    payload={'schema_version':1,'coordinate_frame':'standalone IFC world to UE local cm: (X-X0,-(Y-Y0),Z-Z0)*100, reflected winding','ifc_origin_m':origin.tolist(),'time_s':rad['time_s'],'surface_ids':[q['surface_id'] for q in reg],'sections':sections,'physical_C':T.tolist(),'apparent_C':A.tolist(),'leaving_band_W_m2_sr':L.tolist(),'temperature_display_range_C':[-10,40],'radiance_display_range_W_m2_sr':[20,80],'provenance':{'ep09b_report_sha256':b8.sha(report),'surface_radiance_sha256':b8.sha(p/'surface_radiance.json'),**prov},'limitations':'Standalone IFC-derived render mesh; no imported Datasmith alignment or live UE validation. Unattenuated apparent temperature, endpoint linear playback only.'}
    return payload,{'status':STATUS,'surface_sections':29,'unmodelled_sections':1,'samples':144,'mesh_audit':audit,'source_partition':stats,'total_dropped_area_m2':sum(q['dropped_area_m2'] for q in audit),'total_render_triangles':sum(q['render_triangles'] for q in audit),'offline_view_comparison':views}

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=Path('.'));ap.add_argument('--camera-report',type=Path,required=True);a=ap.parse_args();payload,report=prepare(a.root,a.camera_report);dest=a.root/'unreal/Content/ThermoScene/Generated/EP10A_SurfacePlayback.json';dest.parent.mkdir(parents=True,exist_ok=True);b8.publish(dest,payload);check(b8.read(dest)==payload,'Payload JSON round-trip');report['payload_sha256']=b8.sha(dest);out=a.root/'geometry/processed/EP10A_unreal_export_report.json';b8.publish(out,report);print(json.dumps({k:v for k,v in report.items() if k!='mesh_audit'},indent=2));print(STATUS);print('Saved:',dest)
if __name__=='__main__':main()
