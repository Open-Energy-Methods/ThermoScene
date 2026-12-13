#!/usr/bin/env python3
"""Export original IFC solid triangles in metre world coordinates (IfcOpenShell environment)."""
import argparse, hashlib, json, os, math, tempfile
from pathlib import Path

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path('.'));a=p.parse_args();root=a.root
    import ifcopenshell, ifcopenshell.geom, ifcopenshell.util.unit
    net=root/'geometry/processed/EP08B_FZK_candidate_network.json';d=json.loads(net.read_text(encoding='utf-8-sig'));source=root/'geometry/source/AC20-FZK-Haus.ifc'
    if sha(source)!=d['ifc_sha256']:raise ValueError('IFC checksum mismatch')
    model=ifcopenshell.open(str(source));scale=ifcopenshell.util.unit.calculate_unit_scale(model)
    if not math.isclose(scale,1.,abs_tol=1e-12):raise ValueError('Expected source metre units')
    settings=ifcopenshell.geom.settings();settings.set('use-world-coords',True);settings.set('weld-vertices',True);settings.set('convert-back-units',False)
    ids=sorted({x['element_guid'] for x in d['paths'] if x['zone_b_or_reservoir']=='outdoor'});meshes={};errors={}
    for gid in ids:
        try:
            e=model.by_guid(gid);s=ifcopenshell.geom.create_shape(settings,e);v=list(s.geometry.verts);f=list(s.geometry.faces)
            if not v or not f or len(v)%3 or len(f)%3 or not all(math.isfinite(x) for x in v) or min(f)<0 or max(f)>=len(v)//3:raise ValueError('Invalid mesh arrays')
            meshes[gid]={'element_class':e.is_a(),'step_id':e.id(),'vertices_m':[v[i:i+3] for i in range(0,len(v),3)],'triangles':[f[i:i+3] for i in range(0,len(f),3)]};print(gid,len(f)//3,'triangles',flush=True)
        except Exception as exc:errors[gid]=f'{type(exc).__name__}: {exc}';print('UNRESOLVED',gid,errors[gid],flush=True)
    out=root/'geometry/processed/ep09a_ifc_mesh.json';out.parent.mkdir(parents=True,exist_ok=True)
    payload={'schema_version':1,'ifc_sha256':sha(source),'network_sha256':sha(net),'export_script_sha256':sha(Path(__file__)),'ifcopenshell_version':str(ifcopenshell.version),'coordinate_system':'IFC world XYZ metres','expected_elements':ids,'meshes':meshes,'errors':errors}
    with tempfile.NamedTemporaryFile('w',encoding='utf-8',dir=out.parent,delete=False) as fp:tmp=fp.name;json.dump(payload,fp,allow_nan=False);fp.write('\n')
    os.replace(tmp,out);print('IFC_MESH_EXPORT_COMPLETE' if not errors else 'IFC_MESH_EXPORT_PARTIAL',len(meshes),'/',len(ids));print('Saved:',out)
if __name__=='__main__':main()
