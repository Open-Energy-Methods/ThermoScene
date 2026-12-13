#!/usr/bin/env python3
"""Annex 58 Experiment 1 dimension transcription and geometry audit (stdlib only).
Source: Strachan & Heusler, v6 (2014), and supplementary plan sheet 3.
Not an automatic DWG reader; dimensions transcribed visually in metres.
"""
import argparse, hashlib, json, math, zipfile
from pathlib import Path
from itertools import combinations

ARCHIVE_SHA='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
# x east, y south; origin at NW inside face of original structural envelope.
# Coordinates are clear room faces, not wall centrelines.
RECTS={
 'kitchen': (0,0,2.835,2.625), 'lobby': (2.980,0,5.205,2.625),
 'living': (0,2.895,5.205,9.36), 'bedroom': (5.475,0,9.36,2.88),
 'corridor': (5.475,3.025,7.125,6.335), 'bath': (7.270,3.025,9.36,6.335),
 'child': (5.475,6.48,9.36,9.36)}
PRINTED={'kitchen':7.44,'lobby':5.84,'living':33.65,'bedroom':11.19,'corridor':5.46,'bath':6.92,'child':11.19}
SEALED={frozenset(x) for x in [('kitchen','living'),('lobby','living'),('bedroom','corridor')]}
OPEN={frozenset(x) for x in [('living','corridor'),('corridor','bath'),('corridor','child')]}
EXPECTED={frozenset(x) for x in [('kitchen','lobby'),('kitchen','living'),('lobby','living'),('lobby','bedroom'),('living','corridor'),('living','child'),('bedroom','corridor'),('bedroom','bath'),('corridor','bath'),('corridor','child'),('bath','child')]}
# Rounded specification Table 1 areas; dimensions are height x width.
TYPES={1:(1.74,1.54,1.23,2.14,1.89,1.29,.60,4.62),2:(2.57,2.37,1.11,2.85,2.63,1.84,.79,6.04),3:(1.74,1.54,3.34,5.81,5.14,4.11,1.03,14.4)}
WINDOWS=[('kitchen','W',1),('living','W',1),('bedroom','N',1),('bath','E',1),('child','S',1),('living','S',2),('living','S',3)]
H=2.495; B=9.36; STRUCT=10.05

def require(c,msg):
 if not c: raise ValueError(msg)

def close(a,b,tol=1e-8): return abs(a-b)<=tol

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
 return h.hexdigest()

def overlap(a,b,c,d): return max(0,min(b,d)-max(a,c))

def build(archive):
 require(sha(archive)==ARCHIVE_SHA,'Archive SHA-256 does not match EP07-A')
 with zipfile.ZipFile(archive) as z:
  require(z.testzip() is None,'ZIP CRC failure')
  names=[n for n in z.namelist() if not n.endswith('/')]
  require(len(names)==68,'Unexpected source file count')
  suffixes=['Empirical_Modelling_Specification_200514.pdf','_Plansatz.pdf','Construction_details/door_dimensions.jpg','Layout_drawings/Internal and external door.jpg']
  # The archive encodes umlaut as literal #U00e4; match suffix independent of platform extraction.
  sources={}
  for s in suffixes:
   matches=[n for n in names if n.endswith(s)]
   require(len(matches)==1,'Ambiguous or missing source: '+s)
   sources[matches[0]]=hashlib.sha256(z.read(matches[0])).hexdigest()
 rooms={}; ext=[]; partitions=[]
 for name,(x0,y0,x1,y1) in RECTS.items():
  w=x1-x0; l=y1-y0; a=w*l
  require(0<=x0<x1<=B and 0<=y0<y1<=B,'Room outside envelope')
  require(abs(a-PRINTED[name])<=.005+1e-9,'Printed area mismatch: '+name)
  rooms[name]={'bounds_xy_m':[x0,y0,x1,y1],'width_m':w,'length_m':l,'area_m2':a,'printed_area_m2':PRINTED[name],'air_volume_candidate_m3':a*H,'floor_area_m2':a,'ceiling_area_m2':a,'perimeter_m':2*(w+l)}
  for side,condition,length in [('N',close(y0,0),w),('S',close(y1,B),w),('W',close(x0,0),l),('E',close(x1,B),l)]:
   if condition:
    win=[TYPES[t] for r,f,t in WINDOWS if r==name and f==side]
    gross=length*H; glazing=sum(t[4] for t in win); housing=sum(t[3]-t[4] for t in win); door=.985*2.025 if (name,side)==('lobby','N') else 0
    require(gross>glazing+housing+door,'Nonpositive facade opaque area')
    row={'room':name,'facade':side,'length_m':length,'gross_internal_face_m2':gross,'window_assembly_without_housing_m2':glazing,'housing_projected_area_m2':housing,'entrance_measured_area_m2':door,'opaque_including_unresolved_housing_candidate_m2':gross-glazing-door,'opaque_if_full_housing_inside_face_candidate_m2':gross-glazing-housing-door}
    if side=='W':
     row['west_north_segment_m']=overlap(y0,y1,0,B/2);row['west_south_segment_m']=overlap(y0,y1,B/2,B)
    ext.append(row)
 for (a,A),(b,C) in combinations(RECTS.items(),2):
  xo=overlap(A[0],A[2],C[0],C[2]); yo=overlap(A[1],A[3],C[1],C[3]); require(xo*yo<1e-10,'Room overlap')
  candidates=[]
  for gap,length,axis in [(max(C[0]-A[2],A[0]-C[2]),yo,'x'),(max(C[1]-A[3],A[1]-C[3]),xo,'y')]:
   if length>1e-9 and any(close(gap,v) for v in (.145,.27)): candidates.append((gap,length,axis))
  if not candidates: continue
  require(len(candidates)==1,'Ambiguous shared boundary'); gap,length,axis=candidates[0]; pair=frozenset((a,b)); gross=length*H
  kind='sealed_door' if pair in SEALED else 'open_doorway' if pair in OPEN else 'none'
  # Plan labels 0.935 x 1.95 m; specification and measured sketch sealed leaf 0.935 x 1.98 m.
  opening=.935*1.95 if kind!='none' else 0; leaf=.935*1.98 if kind=='sealed_door' else None
  require(gross>opening,'Opening larger than partition')
  partitions.append({'rooms':[a,b],'wall_normal_axis':axis,'clear_overlap_length_m':length,'drawing_wall_gap_m':gap,'candidate_construction':'intwall_1' if close(gap,.27) else 'int_wall_2','gross_shared_area_m2':gross,'opening_kind':kind,'nominal_plan_opening_m2':opening,'measured_sealed_leaf_m2':leaf,'net_opaque_plan_basis_m2':gross-opening,'net_opaque_leaf_basis_candidate_m2':gross-leaf if leaf else None})
 require({frozenset(x['rooms']) for x in partitions}==EXPECTED,'Topology differs from dimensioned plan')
 require(sum(x['opening_kind']=='sealed_door' for x in partitions)==3,'Sealed door count')
 require(sum(x['opening_kind']=='open_doorway' for x in partitions)==3,'Open doorway count')
 for r,info in rooms.items():
  e=sum(x['length_m'] for x in ext if x['room']==r); p=sum(x['clear_overlap_length_m'] for x in partitions if r in x['rooms']); residue=info['perimeter_m']-e-p
  require(residue>=-1e-8,'Negative room boundary residual')
  info.update(external_clear_face_length_m=e,shared_clear_face_length_m=p,junction_end_face_residual_m=max(0,residue),junction_end_face_residual_m2=max(0,residue)*H)
 a=sum(r['area_m2'] for r in rooms.values()); require(close(a,81.689825),'Room area total'); require(close(STRUCT-2*.345,B),'Structural dimension chain')
 facades={}
 for f in 'NESW':
  rr=[x for x in ext if x['facade']==f]; clear=sum(x['length_m'] for x in rr)
  facades[f]={'room_clear_length_m':clear,'partition_end_gap_m':B-clear,'continuous_internal_reference_length_m':B,'gross_clear_face_m2':sum(x['gross_internal_face_m2'] for x in rr),'opaque_candidate_without_housing_deduction_m2':sum(x['opaque_including_unresolved_housing_candidate_m2'] for x in rr),'opaque_candidate_full_housing_deduction_m2':sum(x['opaque_if_full_housing_inside_face_candidate_m2'] for x in rr)}
  require(clear<=B+1e-9,'Facade does not close')
 ws=[{'room':r,'facade':f,'type':t,'height_with_housing_m':TYPES[t][0],'height_without_housing_m':TYPES[t][1],'width_m':TYPES[t][2],'area_with_housing_m2':TYPES[t][3],'area_without_housing_m2':TYPES[t][4],'glass_m2':TYPES[t][5],'frame_m2':TYPES[t][6],'glass_edge_m':TYPES[t][7],'housing_height_exceeds_clear_room_height':TYPES[t][0]>H} for r,f,t in WINDOWS]
 require(all(close(w['area_without_housing_m2'],w['glass_m2']+w['frame_m2']) for w in ws),'Window area closure')
 bridge={'external_wall_floor_and_ceiling_continuous_reference_length_each_m':4*B,'external_corner_vertical_length_candidate_m':4*H,'internal_wall_clear_overlap_length_by_drawing_gap_m':{str(g):sum(x['clear_overlap_length_m'] for x in partitions if close(x['drawing_wall_gap_m'],g)) for g in [.145,.27]},'window_sill_and_lintel_width_sum_each_candidate_m':sum(w['width_m'] for w in ws),'window_reveal_length_both_sides_without_housing_candidate_m':sum(2*w['height_without_housing_m'] for w in ws),'support_column_count':4,'note':'No psi multiplication: junction lengths and treatment of door cutouts, housing and mixed insulation require B2 review.'}
 return {'status':'PASS_drawing_geometry_consistency_not_solver_ready','source':{'doi':'10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228','attribution':'Paul Strachan and Ingo Heusler, Annex 58 Twin_House_1 modelling specification v6 (2014); Fraunhofer IBP drawings, University of Strathclyde dataset (2015), CC BY 4.0 as declared by publisher; third-party items may differ.','archive_sha256':ARCHIVE_SHA,'source_file_sha256':sources,'transcription':'Plan sheet 3, dimensions in metres; spec pp. 6–11 and 14–15 override outdated glazing and door layout.'},'coordinate_system':'NW interior origin; x east, y south','height':{'O5_measured_m':H,'N2_candidate_m':H,'N2_independent_measurement':None,'spec_layer_derived_m':2.483},'rooms':rooms,'partitions':partitions,'external_faces':ext,'facades':facades,'windows':ws,'entrance':{'room':'lobby','measured_dimensions_m':[.985,2.025],'measured_gross_m2':.985*2.025,'plan_dimensions_m':[1,2],'glass_dimensions_m':[.585,.535],'glass_m2':.585*.535},'bridge_length_candidates':bridge,'totals':{'structural_footprint_m2':STRUCT**2,'interior_bounding_area_m2':B**2,'room_area_m2':a,'partition_footprint_m2':B**2-a,'room_volume_candidate_m3':a*H,'external_clear_face_gross_m2':sum(x['gross_internal_face_m2'] for x in ext),'shared_partition_gross_one_side_m2':sum(x['gross_shared_area_m2'] for x in partitions),'shared_partition_net_plan_one_side_m2':sum(x['net_opaque_plan_basis_m2'] for x in partitions),'room_junction_end_faces_m2':sum(r['junction_end_face_residual_m2'] for r in rooms.values()),'window_without_housing_m2':sum(w['area_without_housing_m2'] for w in ws),'window_with_housing_m2':sum(w['area_with_housing_m2'] for w in ws)},'checks':['archive SHA/CRC/count','source file hashes','dimension chain','seven printed room areas within rounding','nonoverlap','11 adjacency pairs','three sealed doors and three open doorways','positive net candidate areas','facade length closure','window area closure'],'unresolved':['Drawing dimensions are not an as-built survey; N2 height and column displacement unknown.','Plan gap 0.145/0.27 m differs from layer sums 0.135/0.26 m; keep geometry and material thickness separate.','Opening rough sizes vs sealed leaf measurements differ; clear open doorway dimensions unverified.','Type 2 housing-inclusive height 2.57 m exceeds 2.495 m; do not subtract full housing blindly.','South living room as-built glazing overrides plan; exact sill/reveal/under-type-3 area and housing intersection unresolved.','Room junction end faces and thermal bridge length allocation not integrated.','DWG not parsed; no solver integration or empirical validation.']}

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();d=build(a.archive);a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n',encoding='utf-8');print(d['status']);print(json.dumps(d['totals'],indent=2));print('Saved:',a.output)
if __name__=='__main__': main()
