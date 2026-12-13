"""Reproducible, source-specific planar boundary audit for FZK-Haus IFC4.
Usage: python audit_fzk_boundary_areas.py SOURCE.ifc FZK_BIM.json OUTPUT.json
Requires shapely. Not a general IFC parser; deliberately rejects other sources.
"""
import argparse
import hashlib
import json
import math
import re
from collections import defaultdict, Counter
from pathlib import Path
from shapely.geometry import Polygon
import shapely

EXPECTED_SHA = '70cc8ff245fc0894201d96496c031005a5cbd7a96b22d8a1b87c5a883fb77994'

def check(condition, message):
    if not condition:
        raise ValueError(message)

def audit(source, bim):
    raw = Path(source).read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    x = json.loads(Path(bim).read_text(encoding='utf-8-sig'))
    check(sha == EXPECTED_SHA == x['sha256'], 'Source checksum mismatch')
    check(x['schema']=='IFC4' and x['length_scale_to_m']==1.0, 'Unexpected schema or units')
    entities = {}
    for i, kind, args in re.findall(r'#(\d+)\s*=\s*(\w+)\((.*?)\);',raw.decode('utf-8-sig'),re.S):
        i = int(i)
        check(i not in entities, f'Duplicate STEP ID {i}')
        entities[i] = kind,args
    def args(i, kind):
        check(entities[i][0]==kind, f'#{i}: expected {kind}')
        return entities[i][1]
    def refs(s):
        return [int(v) for v in re.findall(r'#(\d+)',s)]
    def ref(i,kind):
        ids=refs(args(i,kind)); check(len(ids)==1, f'#{i}: unsupported reference count');return ids[0]
    bs=x['space_boundaries']; ids=[b['step_id'] for b in bs]
    check(len(ids)==len(set(ids))==81 and set(ids)=={i for i,(k,a) in entities.items() if k=='IFCRELSPACEBOUNDARY'},'Boundary ID mismatch')
    rows=[]; sums=defaultdict(list); byelement=defaultdict(list)
    maxdiff=0.0
    for b in bs:
        i=b['step_id']; rel=args(i,'IFCRELSPACEBOUNDARY')
        check(rel.startswith("'"+b['global_id']+"',"), f'#{i}: global ID mismatch')
        check(rel.endswith('.'+b['physical_or_virtual']+'.,.'+b['internal_or_external']+'.'), f'#{i}: classification mismatch')
        g=b['connection_geometry']['step_id']; check(refs(rel)[-1]==g,f'#{i}: geometry reference mismatch')
        p=ref(g,'IFCCONNECTIONSURFACEGEOMETRY')
        check(args(g,'IFCCONNECTIONSURFACEGEOMETRY')==f'#{p},$',f'#{g}: unsupported connection geometry')
        a=args(p,'IFCCURVEBOUNDEDPLANE'); pp=refs(a)
        check(len(pp)==2 and re.fullmatch(r'#\d+,#\d+,\(\)',a),f'#{p}: unsupported boundary loops')
        ref(pp[0],'IFCPLANE')
        c=ref(pp[1],'IFCCOMPOSITECURVE'); poly=ref(c,'IFCCOMPOSITECURVESEGMENT')
        points=[tuple(map(float,args(j,'IFCCARTESIANPOINT').strip('()').split(','))) for j in refs(args(poly,'IFCPOLYLINE'))]
        check(len(points)>=4 and all(len(v)==3 and all(math.isfinite(z) for z in v) and abs(v[2])<=1e-8 for v in points),f'#{i}: invalid planar points')
        check(points[0]==points[-1],f'#{i}: open polygon')
        xy=[v[:2] for v in points]; pg=Polygon(xy)
        check(pg.is_valid and pg.area>0,f'#{i}: invalid polygon')
        area=abs(math.fsum(a[0]*b[1]-b[0]*a[1] for a,b in zip(xy,xy[1:])))/2
        diff=abs(area-pg.area);maxdiff=max(diff,maxdiff)
        check(math.isclose(area,pg.area,rel_tol=1e-10,abs_tol=1e-10),f'#{i}: area cross-check failed')
        k=b['physical_or_virtual']+'_'+b['internal_or_external']; el=b['element']; space=b['space']
        row={'boundary_global_id':b['global_id'],'boundary_step_id':i,'space_global_id':space['global_id'],'space_name':space['name'],'element_global_id':el['global_id'] if el else None,'element_name':el['name'] if el else None,'element_class':el['ifc_class'] if el else None,'classification':k,'raw_area_m2':area,'polygon_valid':True,'net_heat_transfer_area_m2':None}
        rows.append(row);sums[k].append(area);byelement[(k,row['element_global_id'],row['element_name'])].append(area)
    return {'schema_version':1,'source_sha256':sha,'shapely_version':shapely.__version__,'method':'Source-specific IFC STEP planar polyline area: shoelace cross-checked against Shapely; metre units.','boundary_count':len(rows),'valid_count':len(rows),'max_area_crosscheck_abs_difference_m2':maxdiff,'classification_summary':{k:{'count':len(v),'raw_area_m2':math.fsum(v)} for k,v in sorted(sums.items())},'element_summary':[{'classification':k[0],'element_global_id':k[1],'element_name':k[2],'count':len(v),'raw_area_m2':math.fsum(v)} for k,v in sorted(byelement.items(),key=lambda z:str(z[0]))],'boundaries':rows,'limitations':['No independent IFC tessellation or global placement validation.','No subtraction of overlapping openings, pairing of internal boundaries, thermal-zone assignment or ground-boundary modelling.','Raw areas are not approved heat-transfer areas.']}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source');p.add_argument('bim');p.add_argument('output');a=p.parse_args()
    result=audit(a.source,a.bim);out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f"Valid polygons: {result['valid_count']}/{result['boundary_count']}")
    for k,v in result['classification_summary'].items():print(f"{k}: {v['count']} | {v['raw_area_m2']:.6f} m2")
    print('Maximum independent area difference:',result['max_area_crosscheck_abs_difference_m2']);print('Saved:',out)
if __name__=='__main__':main()
