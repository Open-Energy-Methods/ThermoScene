#!/usr/bin/env python3
"""EP09B: idealized spectral band radiance and exterior pinhole camera."""
import argparse, hashlib, json, math, os, struct, tempfile, zlib, shutil
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.constants import h, c, k
import map_ep09a_fzk_surfaces as a9
import compile_ep08b_fzk_network as b8

STATUS='PASS_EP09B_idealized_LWIR_camera_numerical_screen_not_radiometric_validation'
check=b8.check
NEAR=1e-5
OCCLUSION_TOL=1e-6 # m along ray

def planck(w,T):
    w=np.asarray(w,float); T=np.asarray(T,float)
    check(np.all(np.isfinite(w)) and np.all(w>0) and np.all(np.isfinite(T)) and np.all(T>0),'Invalid Planck inputs')
    return (2*h*c*c/w**5)/np.expm1(h*c/(w*k*T))

class Band:
    def __init__(self,n=64):
        x,w=np.polynomial.legendre.leggauss(n);self.lam=(11+3*x)*1e-6;self.weight=3e-6*w
    def __call__(self,T):
        a=np.asarray(T,float)
        if a.size<=8192:return planck(self.lam,a[...,None])@self.weight
        flat=a.ravel();out=np.empty(flat.shape)
        for i in range(0,len(flat),8192):out[i:i+8192]=planck(self.lam,flat[i:i+8192,None])@self.weight
        return out.reshape(a.shape)
    def inverse(self,L):
        L=np.asarray(L,float);check(np.isfinite(L).all() and np.all(L>0),'Invalid band radiance')
        lo=np.full(L.shape,100.);hi=np.full(L.shape,1000.)
        check(np.all(L>=self(lo)) and np.all(L<=self(hi)),'Radiance outside inversion range 100–1000 K')
        for _ in range(40):
            mid=(lo+hi)/2;low=self(mid)<L;lo=np.where(low,mid,lo);hi=np.where(low,hi,mid)
        return (lo+hi)/2

def leaving(B,T,eps,sky,env,F):
    check(np.all((eps>=0)&(eps<=1)) and np.all((F>=0)&(F<=1)),'Invalid radiance coefficients')
    return eps*B(T),(1-eps)*(F*B(sky)+(1-F)*B(env))

def received(L,ambient_band,distance,attenuation):
    check(attenuation>=0 and math.isfinite(attenuation) and np.all(np.isfinite(distance)) and np.all(distance>=0),'Invalid atmospheric path')
    tau=np.exp(-attenuation*distance);return tau*L+(1-tau)*ambient_band,tau

def unit(v):
    v=np.asarray(v,float);norm=np.linalg.norm(v);check(np.isfinite(v).all() and norm>1e-12,'Invalid camera vector');return v/norm

def camera(origin,target,w,height,fov=55.):
    o=np.asarray(origin,float);f=unit(np.asarray(target)-o);r=unit(np.cross(f,[0,0,1]));u=np.cross(r,f);B=np.stack([r,u,f],axis=1);focal=w/(2*math.tan(math.radians(fov)/2))
    xx,yy=np.meshgrid((np.arange(w)+.5-w/2)/focal,(height/2-np.arange(height)-.5)/focal);d=np.stack([xx,yy,np.ones_like(xx)],-1);d/=np.linalg.norm(d,axis=-1,keepdims=True)
    return dict(origin=o,basis=B,rays=d,width=w,height=height,focal=focal,hfov_deg=fov)

def intersections(tri,rays):
    v,e1,e2=tri[0],tri[1]-tri[0],tri[2]-tri[0];scale=np.linalg.norm(e1)*np.linalg.norm(e2)
    if scale==0:return np.full(rays.shape[:-1],np.inf)
    p=np.cross(rays,e2);det=p@e1;ok=abs(det)>1e-14*scale;safe=np.where(ok,det,1.)
    tvec=-v;u=(p@tvec)/safe;q=np.cross(tvec,e1);vbar=(rays@q)/safe;dist=(e2@q)/safe
    ok &= (u>=-1e-10)&(vbar>=-1e-10)&(u+vbar<=1+1e-10)&(dist>NEAR)
    return np.where(ok,dist,np.inf)

def trace(cam,triangles,labels):
    w,ht=cam['width'],cam['height'];z=np.full((ht,w),np.inf);idx=np.full((ht,w),-1,np.int32);R=cam['rays'];f=cam['focal'];ts=(triangles-cam['origin'])@cam['basis']
    for tri,label in zip(ts,labels):
        if np.max(tri[:,2])<=0:continue
        if np.min(tri[:,2])>NEAR:
            px=f*tri[:,0]/tri[:,2]+w/2-.5;py=ht/2-.5-f*tri[:,1]/tri[:,2]
            x0=max(0,math.floor(px.min())-1);x1=min(w,math.ceil(px.max())+2);y0=max(0,math.floor(py.min())-1);y1=min(ht,math.ceil(py.max())+2)
        else:x0,x1,y0,y1=0,w,0,ht
        if x1<=x0 or y1<=y0:continue
        sl=np.s_[y0:y1,x0:x1];distance=intersections(tri,R[sl]);better=distance<z[sl];z[sl][better]=distance[better];idx[sl][better]=label
    return z,idx

def brute(cam,triangles,ray):
    # Independent plane and cross-product half-space intersection.
    ts=(triangles-cam['origin'])@cam['basis'];a=ts[:,0];e=ts[:,1]-a;f=ts[:,2]-a;n=np.cross(e,f);den=n@ray;norm=np.linalg.norm(n,axis=1);valid=(norm>0)&(abs(den)>1e-14*norm)
    d=np.divide(np.einsum('ij,ij->i',n,a),den,out=np.zeros(len(a)),where=valid);p=d[:,None]*ray-a
    nn=np.einsum('ij,ij->i',n,n);safe=np.where(nn>0,nn,1.);u=np.einsum('ij,ij->i',np.cross(p,f),n)/safe;v=np.einsum('ij,ij->i',np.cross(e,p),n)/safe
    valid &= (d>NEAR)&(u>=-1e-10)&(v>=-1e-10)&(u+v<=1+1e-10)
    return float(np.min(np.where(valid,d,np.inf)))

def audit_trace(cam,triangles,z):
    rng=np.random.default_rng(42);pixels=list(zip(rng.integers(0,cam['height'],96),rng.integers(0,cam['width'],96)));hits=np.argwhere(np.isfinite(z))
    if len(hits):pixels+=list(map(tuple,hits[np.linspace(0,len(hits)-1,min(48,len(hits)),dtype=int)]))
    err=0.
    for y,x in pixels:
        q=brute(cam,triangles,cam['rays'][y,x]);v=z[y,x];check(np.isfinite(q)==np.isfinite(v),'Independent ray hit mismatch')
        if np.isfinite(q):err=max(err,abs(q-v));check(abs(q-v)<1e-7,'Independent ray depth mismatch')
    return {'rays_checked':len(pixels),'max_distance_delta_m':err}

def classify(z,idx,source_z,source_idx,patch_element):
    geom=np.isfinite(z);src=np.isfinite(source_z);same=np.zeros(geom.shape,bool);same[geom]=source_idx[geom]==patch_element[idx[geom]]
    delta=np.full(z.shape,np.inf);both=geom&src;delta[both]=abs(z[both]-source_z[both]);valid=both&same&(delta<=OCCLUSION_TOL)
    mask=np.where(valid,1,np.where(src|geom,2,0)).astype(np.uint8)
    return mask,np.where(valid,idx,-1).astype(np.int32)

def png(path,rgb):
    rgb=np.ascontiguousarray(rgb,dtype=np.uint8);ht,w,_=rgb.shape
    def chunk(tag,data):return struct.pack('>I',len(data))+tag+data+struct.pack('>I',zlib.crc32(tag+data)&0xffffffff)
    raw=b''.join(b'\x00'+row.tobytes() for row in rgb);path.write_bytes(b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',w,ht,8,2,0,0,0))+chunk(b'IDAT',zlib.compress(raw,9))+chunk(b'IEND',b''))

PALETTE=np.array([[10,10,35],[35,28,92],[99,36,125],[174,49,94],[231,91,60],[250,166,63],[251,234,155],[255,255,245]],float)
def preview(T,mask,lo=-10,hi=40):
    im=np.zeros((*mask.shape,3),np.uint8);im[mask==0]=[25,29,36];im[mask==2]=[110,110,110];ok=mask==1;f=np.clip((T[ok]-lo)/(hi-lo),0,1)*(len(PALETTE)-1);i=np.minimum(f.astype(int),len(PALETTE)-2);im[ok]=np.rint(PALETTE[i]+(f-i)[:,None]*(PALETTE[i+1]-PALETTE[i])).astype(np.uint8);return im

def self_test():
    B=Band();temps=np.array([200.,273.15,300.,373.15,500.]);ref=np.array([quad(lambda x:float(planck(x,T)),8e-6,14e-6,epsabs=1e-11,epsrel=1e-12)[0] for T in temps]);err=float(np.max(abs(B(temps)-ref)));check(err<1e-9 and np.all(np.diff(B(temps))>0),'Band quadrature/monotonicity');check(np.max(abs(B.inverse(B(temps))-temps))<1e-8,'Blackbody inversion')
    e,r=leaving(B,300.,np.array(.84),300.,300.,np.array(.5));check(abs(e+r-B(300.))<1e-11,'Isothermal reflection');e,r=leaving(B,300.,np.array(1.),250.,280.,np.array(.5));check(r==0 and abs(e-B(300.))<1e-11,'Blackbody emissivity');e,r=leaving(B,300.,np.array(0.),250.,280.,np.array(1.));check(e==0 and abs(r-B(250.))<1e-11,'Perfect reflector');L,tau=received(B(300.),B(280.),np.array([0.,10.,20.]),.02);check(L[0]==B(300.) and np.all(np.diff(L)<0) and np.allclose(tau,np.exp(-.02*np.array([0.,10.,20.]))),'Atmosphere');L,_=received(B(300.),B(300.),np.array([0.,10.,100.]),.2);check(np.max(abs(L-B(300.)))<1e-11,'Atmospheric equilibrium')
    cam=camera([0,-4,1],[0,0,1],51,41);front=np.array([[[-1,0,0],[1,0,0],[1,0,2]],[[-1,0,0],[1,0,2],[-1,0,2]]]);back=front+[0,1,0];z,ix=trace(cam,back,np.array([0,0]));sz,si=trace(cam,np.concatenate([front,back]),np.array([1,1,0,0]));mask,_=classify(z,ix,sz,si,np.array([0]));check(mask[20,25]==2 and abs(z[20,25]-5)<1e-12 and abs(sz[20,25]-4)<1e-12,'Foreground occlusion');sz,si=trace(cam,back,np.array([0,0]));mask,_=classify(z,ix,sz,si,np.array([0]));check(mask[20,25]==1 and mask[0,0]==0,'Matched surface visibility');audit_trace(cam,back,z)
    print('PASS_EP09B_Planck_quadrature_inversion_reflection_atmosphere_ray_occlusion',flush=True);return {'quadrature_max_abs_W_m2_sr':err,'blackbody_300K_W_m2_sr':float(B(300.))}

def load(root):
    d,rows,ids,lineage=a9.load(root);m,mesh_sha=a9.mesh_load(root,d,lineage);p=root/'geometry/processed/ep09a/source_solid';r=b8.read(p/'report.json');g=b8.read(p/'surface_geometry.json');f=b8.read(p/'temperature_field.json');check(r['status']=='COMPLETE_EP09A_source_solid_mapping_diagnostic_not_unreal_validation','EP09A source solid report required');prov=r['provenance'];check(prov==g['provenance']==f['provenance'] and all(prov[k]==v for k,v in lineage.items()) and prov['ifc_mesh_sha256']==mesh_sha and prov['mapping_script_sha256']==b8.sha(root/'geometry/scripts/map_ep09a_fzk_surfaces.py'),'EP09A provenance mismatch')
    for name in ('surface_geometry.json','temperature_field.json'):check(r['output_sha256'][name]==b8.sha(p/name),'EP09A output hash '+name)
    expected=a9.field(rows,ids);check(all(f[k]==v for k,v in expected.items()),'Temperature field differs from qualified N32 predictions')
    summary=r['summary'];check(summary['outdoor_candidate_patches']==summary['outdoor_coverage_pass']==29 and summary['unresolved_surface_entries']==6 and summary['outdoor_coverage_area_fraction']>=.99,'EP09A incomplete exterior coverage');check(len(g['patches'])==98 and len({p['surface_id'] for p in g['patches']})==98 and len(g['unresolved'])==6 and g['unresolved']==r['unresolved'] and all(x['reason']=='ground_proxy_not_rendered' for x in g['unresolved']),'EP09A disposition');check({p['surface_id'] for p in g['patches']}|{p['surface_id'] for p in g['unresolved']}==set(ids),'Surface inventory mismatch')
    nodes={n['id']:n for n in d['thermal_surface_nodes']};paths={x['id']:x for x in d['paths']};bs={x['step_id']:x for x in d['boundary_surfaces']};patches=sorted([p for p in g['patches'] if p['environment']=='outdoor'],key=lambda x:x['surface_index']);check(len(patches)==29,'Exterior inventory');elements=sorted(m['meshes']);ei={v:i for i,v in enumerate(elements)};check(len(elements)==23 and not m['errors'],'Incomplete exterior occluders')
    reg=[];tri=[];labels=[];src=[];sl=[]
    for e in elements:
        mesh=m['meshes'][e];v=np.array(mesh['vertices_m'],float);ix=np.array(mesh['triangles'],int);check(v.ndim==2 and v.shape[1]==3 and np.isfinite(v).all() and ix.ndim==2 and ix.shape[1]==3 and np.min(ix)>=0 and np.max(ix)<len(v),'Invalid source mesh');src.extend(v[ix]);sl.extend([ei[e]]*len(ix))
    for i,patch in enumerate(patches):
        sid=patch['surface_id'];node=nodes[sid];path=paths[node['path_id']];b=bs[path['boundary_step_ids'][0]];check(node['adjacent_environment']=='outdoor' and patch['surface_index']==ids.index(sid) and patch['element_guid']==node['element_guid']==path['element_guid'] and patch['coverage_status']=='candidate_coverage_pass' and .99<=patch['coverage_fraction']<=1.0000001,'Exterior identity or coverage')
        t=np.array(patch['triangles_xyz_m'],float);check(t.ndim==3 and t.shape[1:]==(3,3) and np.isfinite(t).all() and np.all(np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)>0),'Invalid mapped triangles');tri.extend(t);labels.extend([i]*len(t));tilt=b['candidate_tilt_from_up_deg'];reg.append(dict(patch_index=i,surface_index=patch['surface_index'],surface_id=sid,element_guid=patch['element_guid'],element_name=path['element_name'],element_class=path['element_class'],source_element_index=ei[patch['element_guid']],emissivity=.84 if path['element_class']=='IfcWindow' else .9,sky_view_fraction=(1+math.cos(math.radians(tilt)))/2,tilt_deg=tilt,area_m2=patch['projected_area_m2']))
    return rows,f,reg,np.array(tri),np.array(labels),np.array(src),np.array(sl),elements,{**prov,'ep09a_report_sha256':b8.sha(p/'report.json'),'geometry_sha256':r['output_sha256']['surface_geometry.json'],'temperature_field_sha256':r['output_sha256']['temperature_field.json']}

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=Path('.'));ap.add_argument('--width',type=int,default=320);ap.add_argument('--height',type=int,default=240);ap.add_argument('--attenuation-m-inverse',type=float,default=0.);ap.add_argument('--times',type=int,nargs='+',default=[600,43200,86400]);ap.add_argument('--self-test-only',action='store_true');a=ap.parse_args();tests=self_test()
    if a.self_test_only:return
    check(16<=a.width<=1280 and 16<=a.height<=960 and math.isfinite(a.attenuation_m_inverse) and a.attenuation_m_inverse>=0,'Camera parameters');check(len(set(a.times))==len(a.times) and all(t in range(600,86401,600) for t in a.times),'Use recorded interval endpoints only')
    rows,f,reg,tri,labels,src,sl,elements,prov=load(a.root);B=Band();T=np.array(f['temperature_C'])[:,[p['surface_index'] for p in reg]]+273.15;eps=np.array([p['emissivity'] for p in reg]);F=np.array([p['sky_view_fraction'] for p in reg]);sky=np.array([r['sky_C']+273.15 for r in rows])[:,None];amb=np.array([r['outdoor_C']+273.15 for r in rows])[:,None];em,refl=leaving(B,T,eps,sky,amb,F);leav=em+refl;app=B.inverse(leav)-273.15
    check(np.max(abs(B(app+273.15)-leav))<1e-8,'Surface radiance closure')
    pe=np.array([p['source_element_index'] for p in reg]);lo=src.min(axis=(0,1));hi=src.max(axis=(0,1));center=(lo+hi)/2;size=max(hi[:2]-lo[:2]);out=a.root/'geometry/processed/ep09b';out.mkdir(parents=True,exist_ok=True)
    identity={**prov,'renderer_sha256':b8.sha(Path(__file__)),'width':a.width,'height':a.height,'attenuation_m_inverse':a.attenuation_m_inverse,'times':a.times};runid=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()[:16];dest=out/runid
    if dest.exists():
        old=b8.read(dest/'report.json');check(old['provenance']==identity and old['status']==STATUS and all(b8.sha(dest/name)==sha for name,sha in old['output_sha256'].items()),'Existing output checksum or identity mismatch');print('REUSE verified existing output',dest);print(STATUS);print('Saved:',dest/'report.json');return
    tmp=Path(tempfile.mkdtemp(prefix='.ep09b-',dir=out));records=[]
    try:
        b8.publish(tmp/'surface_radiance.json',{'schema_version':1,'provenance':identity,'time_s':f['time_s'],'surface_registry':reg,'source_element_guids':elements,'physical_temperature_C':(T-273.15).tolist(),'emitted_band_W_m2_sr':em.tolist(),'reflected_band_W_m2_sr':refl.tolist(),'leaving_band_W_m2_sr':leav.tolist(),'apparent_blackbody_C_no_atmosphere':app.tolist(),'sky_temperature_C':(sky[:,0]-273.15).tolist(),'ambient_temperature_C':(amb[:,0]-273.15).tolist(),'forcing_semantics':'temperature endpoint; sky and ambient are midpoint-held forcing of ending interval','spectral_response':'unity from 8 to 14 micrometres, zero elsewhere; energy-weighted','limitations':'Grey emissivity shared with EP08C; no material-specific spectral measurements; diffuse sky/ambient surrogate, not directional environment ray tracing.'})
        for level in ('high','low'):
          for name,sx,sy in [('view_xneg_yneg',-1,-1),('view_xpos_yneg',1,-1),('view_xpos_ypos',1,1),('view_xneg_ypos',-1,1)]:
            origin=center+np.array([sx*size*1.35,sy*size*1.35,size*.40]);name+='_'+level
            if level=='low':origin[2]=lo[2]+1.6
            cam=camera(origin,center,a.width,a.height);z,idx=trace(cam,tri,labels);sz,si=trace(cam,src,sl);audit={'mapped':audit_trace(cam,tri,z),'source':audit_trace(cam,src,sz)};mask,ix=classify(z,idx,sz,si,pe);ok=mask==1;check(np.count_nonzero(ok)>0,'Empty exterior camera');pix=np.count_nonzero(ok);print(f'{name}: {pix} mapped pixels | {np.count_nonzero(mask==2)} unmodelled | {np.count_nonzero(mask==0)} background',flush=True)
            b8.publish(tmp/(name+'_camera.json'),{'origin_IFC_m':origin.tolist(),'target_IFC_m':center.tolist(),'camera_basis_columns_right_up_forward':cam['basis'].tolist(),'width':a.width,'height':a.height,'horizontal_fov_deg':cam['hfov_deg'],'pixel_center_convention':'top-left row 0 column 0; ray through centre','mask_codes':{'0':'background_no_source_hit','1':'mapped_visible_surface','2':'unmodelled_or_source_mismatch'},'ray_audit':audit,'source_hit_pixels':int(np.count_nonzero(np.isfinite(sz))),'source_only_pixels':int(np.count_nonzero(np.isfinite(sz)&~np.isfinite(z))),'both_hits_not_matched_pixels':int(np.count_nonzero(np.isfinite(sz)&np.isfinite(z)&~ok)),'mapped_hit_without_source_pixels':int(np.count_nonzero(np.isfinite(z)&~np.isfinite(sz)))})
            for t in a.times:
                j=t//600-1;sel=ix[ok];depth=np.where(np.isfinite(sz),sz,np.nan);physical=np.full(mask.shape,np.nan);physical[ok]=T[j,sel]-273.15;emit=np.full(mask.shape,np.nan);emit[ok]=em[j,sel];reflect=np.full(mask.shape,np.nan);reflect[ok]=refl[j,sel];L=np.full(mask.shape,np.nan);tau=np.full(mask.shape,np.nan);L[ok],tau[ok]=received(leav[j,sel],float(B(amb[j,0])),z[ok],a.attenuation_m_inverse);apparent=np.full(mask.shape,np.nan)
                uniq,inv=np.unique(L[ok],return_inverse=True);apparent[ok]=(B.inverse(uniq)-273.15)[inv];check(np.max(abs(B(apparent[ok]+273.15)-L[ok]))<1e-8,'Pixel radiance inversion')
                stem=f'{name}_{t}s';np.savez_compressed(tmp/(stem+'.npz'),mask=mask,patch_index=ix,source_element_index=si,source_distance_m=depth,physical_temperature_C=physical,emitted_band_W_m2_sr=emit,reflected_band_W_m2_sr=reflect,camera_band_W_m2_sr=L,apparent_blackbody_C=apparent,atmospheric_transmittance=tau);png(tmp/(stem+'_physical.png'),preview(physical,mask));png(tmp/(stem+'_apparent.png'),preview(apparent,mask));records.append({'view':name,'time_s':t,'mapped_pixels':int(pix),'unmodelled_pixels':int(np.count_nonzero(mask==2)),'background_pixels':int(np.count_nonzero(mask==0)),'visible_patches':int(len(np.unique(sel))),'visible_patch_indices':np.unique(sel).tolist(),'physical_range_C':[float(physical[ok].min()),float(physical[ok].max())],'apparent_range_C':[float(apparent[ok].min()),float(apparent[ok].max())],'camera_band_range_W_m2_sr':[float(L[ok].min()),float(L[ok].max())],'max_abs_apparent_minus_physical_K':float(np.max(abs(apparent[ok]-physical[ok]))),'ray_audit':audit})
        report={'status':STATUS,'provenance':identity,'self_tests':tests,'surface_count':len(reg),'mapped_triangles':len(tri),'source_triangles':len(src),'source_elements':len(set(sl)),'time_samples':len(T),'radiance_unit':'W m^-2 sr^-1 integrated 8–14 um','display_range_C':[-10,40],'preview_unmodelled_rgb':[110,110,110],'preview_background_rgb':[25,29,36],'frames':records,'visible_surface_count':len(set(i for r in records for i in r['visible_patch_indices'])),'never_visible_surface_ids':[p['surface_id'] for p in reg if not any(p['patch_index'] in r['visible_patch_indices'] for r in records)],'limitations':['Exterior candidate coverage only; occluders are 23 exported exterior IFC elements, not the whole scene.','Flat energy response, gray diffuse reflection; no measured emissivity, sensor spectral response, atmospheric spectrum, optics, noise, or calibration.','Window/frame effective temperatures and emissivity shared. No within-patch gradients.','Apparent blackbody temperature is not emissivity-corrected physical temperature.','No live Unreal validation. Synthetic weather and inherited EP08 limitations.'],'output_sha256':{p.name:b8.sha(p) for p in sorted(tmp.iterdir())}}
        b8.publish(tmp/'report.json',report);os.replace(tmp,dest)
        print(json.dumps({'mapped_triangles':len(tri),'source_triangles':len(src),'time_samples':len(T),'frames':len(records),'visible_surface_count':report['visible_surface_count'],'max_abs_apparent_minus_physical_K':max(r['max_abs_apparent_minus_physical_K'] for r in records),'minimum_mapped_pixels':min(r['mapped_pixels'] for r in records)},indent=2));print(STATUS);print('Saved:',dest/'report.json')
    finally:
        if tmp.exists():shutil.rmtree(tmp)

if __name__=='__main__':main()
