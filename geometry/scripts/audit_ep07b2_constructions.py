#!/usr/bin/env python3
"""Annex 58 Experiment 1 source-bound construction register (not solver-ready)."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import zipfile
import io
import xml.etree.ElementTree as ET

ARCHIVE_SHA = '0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
STATUS = 'PASS_construction_register_consistency_not_solver_ready'

def check(condition, message):
    if not condition:
        raise ValueError(message)

def close(a, b, tol=1e-8):
    return math.isclose(a, b, rel_tol=0, abs_tol=tol)

def layer(name, d, k, rho, cp, manufacturer_k=False, surface=None):
    result = dict(name=name, thickness_m=d, conductivity_W_mK=k, density_kg_m3=rho,
                  specific_heat_J_kgK=cp, provenance=dict(thickness='measured (Table 2 black)',
                  conductivity='manufacturer (Table 2 green)' if manufacturer_k else 'estimated/assumed (Table 2 blue)',
                  density='estimated/assumed', specific_heat='estimated/assumed'))
    if surface:
        result['surface'] = dict(shortwave_absorptance=surface, longwave_emissivity=0.9,
                                 provenance='absorptance measured; emissivity estimated/assumed (Table 2 colour key)')
    return result

def ext(ins, d, k, brick=.3):
    return [layer('exterior plaster', .01,.8,1200,1000,surface=.23),
            layer(ins,d,k,80,840,True),layer('former external plaster',.03,1,1200,1000),
            layer('honeycomb brick',brick,.22,800,1000),layer('interior plaster',.01,1,1200,1000,surface=.17)]

def internal(d):
    return [layer('interior plaster',.01,.35,1200,1000,surface=.17),layer('honeycomb brick',d,.331,1000,1000),
            layer('interior plaster',.01,.35,1200,1000,surface=.17)]

def assembly(layers, source_U, films, order, page):
    for l in layers:
        check(all(l[k]>0 for k in ('thickness_m','conductivity_W_mK','density_kg_m3','specific_heat_J_kgK')), 'nonpositive property')
    r=sum(l['thickness_m']/l['conductivity_W_mK'] for l in layers)
    c=sum(l['thickness_m']*l['density_kg_m3']*l['specific_heat_J_kgK'] for l in layers)
    u=1/(r+sum(films))
    return dict(layers=layers, order=order, source=f'Specification v6, Table 2, p. {page}',
                thickness_m=sum(l['thickness_m'] for l in layers), material_R_m2K_W=r,
                areal_heat_capacity_J_m2K=c, published_U_W_m2K=source_U,
                diagnostic_film_R_m2K_W=films, diagnostic_U_W_m2K=u,
                diagnostic_U_minus_published_W_m2K=None if source_U is None else u-source_U)

# p. 11–12: front incidence, at 0–90 degrees plus hemispherical value.
OPTICAL = {
 'NFRC': dict(visible=[.803,.807,.796,.782,.762,.722,.632,.459,.214,0,.671],
 solar_transmission=[.512,.515,.508,.498,.484,.458,.401,.293,.136,0,.427],
 solar_reflectance_front=[.292,.287,.285,.286,.293,.310,.351,.448,.644,1,.338],
 solar_reflectance_back=[.281,.275,.273,.275,.285,.303,.340,.423,.611,.999,.325],
 outer_absorptance=[.112,.112,.114,.117,.122,.127,.133,.137,.132,0,.123],
 inner_absorptance=[.084,.086,.093,.098,.100,.104,.115,.123,.087,0,.102],
 SHGC=[.571,.575,.572,.566,.554,.531,.481,.378,.197,0,.497]),
 'EN410':dict(visible=[.803,.808,.797,.782,.762,.722,.632,.459,.214,0,.671],
 solar_transmission=[.543,.546,.538,.528,.514,.486,.426,.310,.145,0,.452],
 solar_reflectance_front=[.264,.260,.258,.259,.267,.286,.329,.433,.640,1,.315],
 solar_reflectance_back=[.255,.249,.247,.249,.260,.279,.317,.404,.599,.999,.302],
 outer_absorptance=[.107,.108,.109,.112,.116,.121,.126,.130,.124,0,.118],
 inner_absorptance=[.085,.087,.094,.100,.102,.106,.119,.127,.091,0,.104],
 SHGC=[.602,.606,.604,.598,.585,.560,.508,.398,.208,0,.525])}

def build(archive, geometry):
    archive_sha=hashlib.sha256(archive.read_bytes()).hexdigest()
    check(archive_sha==ARCHIVE_SHA,'archive differs from EP07-A/B1')
    g=json.loads(geometry.read_text(encoding='utf-8-sig'))
    check(g['status']=='PASS_drawing_geometry_consistency_not_solver_ready','B1 not passed')
    check(g['source']['archive_sha256']==archive_sha,'B1 archive mismatch')
    check(len(g['rooms'])==7 and len(g['partitions'])==11 and len(g['windows'])==7,'geometry inventory mismatch')
    for key,value in dict(room_area_m2=81.689825,external_clear_face_gross_m2=90.306525,shared_partition_net_plan_one_side_m2=57.14905,window_without_housing_m2=17.22).items():
        check(close(g['totals'][key],value),'B1 total mismatch: '+key)
    with zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'ZIP CRC failure')
        files=[n for n in z.namelist() if not n.endswith('/')]
        check(len(files)==68,'unexpected source file count')
        suffixes=['Empirical_Modelling_Specification_200514.pdf','Window6.3_glazing_props_EN410.txt','Window6.3_glazing_props_NFRC.txt','THERM_PSI_tab.ods','thermal_bridge_drawings.pdf','Livingroom_under_window_construction.pdf']
        src={}
        payload={}
        for suffix in suffixes:
            matches=[n for n in files if n.endswith('/'+suffix)]
            check(len(matches)==1,'source missing/ambiguous: '+suffix)
            b=z.read(matches[0]); payload[suffix]=b
            src[matches[0]]=hashlib.sha256(b).hexdigest()
        for name,sha in g['source']['source_file_sha256'].items():
            check(hashlib.sha256(z.read(name)).hexdigest()==sha,'B1 source mismatch: '+name)
    # Independently check the two conflicting ODS floor-bridge values.
    ns={"t":"urn:oasis:names:tc:opendocument:xmlns:table:1.0","p":"urn:oasis:names:tc:opendocument:xmlns:text:1.0"}
    with zipfile.ZipFile(io.BytesIO(payload["THERM_PSI_tab.ods"])) as ods:
        root=ET.fromstring(ods.read("content.xml"))
    ods_values={}
    for row in root.findall(".//t:table-row",ns):
        cells=[" ".join("".join(p.itertext()) for p in c.findall(".//p:p",ns)) for c in row.findall("t:table-cell",ns)]
        if cells and cells[0] in ("IntWall-floor (1)","IntWall-floor (2)"):
            ods_values[cells[0]]=float(cells[10])
    check(ods_values=={"IntWall-floor (1)":.338,"IntWall-floor (2)":.198},"ODS bridge values differ")
    # Compare actual source text numeric optical rows rather than trusting filenames.
    def optical_export(raw):
        lines=raw.decode('ascii',errors='replace').splitlines()
        start=next(i for i,s in enumerate(lines) if s.startswith('Angle'))
        out=[]
        for s in lines[start+1:]:
            if s.startswith('Tdw'): break
            if ':' in s:
                key,values=s.split(':',1); out.append((key.strip(),[float(v) for v in values.split()]))
        return out
    exports=[optical_export(payload['Window6.3_glazing_props_'+s+'.txt']) for s in ('NFRC','EN410')]
    check(exports[0]==exports[1] and len(exports[0])==9,'optical exports not identical or unexpected row inventory')
    for i,k in [(0,'visible'),(3,'solar_transmission'),(4,'solar_reflectance_front'),(5,'solar_reflectance_back'),(6,'outer_absorptance'),(7,'inner_absorptance'),(8,'SHGC')]:
        check(exports[0][i][1]==OPTICAL['NFRC'][k],'export differs from transcribed NFRC: '+k)
    optical_residual={}
    hemispherical_residual={}
    for spectrum,props in OPTICAL.items():
        check(all(len(v)==11 and all(0<=a<=1 for a in v) for v in props.values()),'optical range')
        r=max(abs(sum(props[k][i] for k in ('solar_transmission','solar_reflectance_front','outer_absorptance','inner_absorptance'))-1) for i in range(10))
        hemispherical_residual[spectrum]=sum(props[k][10] for k in ('solar_transmission','solar_reflectance_front','outer_absorptance','inner_absorptance'))-1
        check(r<=.00200001,'optical balance exceeds rounding tolerance')
        check(all(a>=b for a,b in zip(props['SHGC'],props['solar_transmission'])),'SHGC below transmission')
        optical_residual[spectrum]=r
    a={}
    for name,layers,u in [('extwall_S_N',ext('PU',.12,.035),.2),('extwall_S_N_under_type3',ext('PU',.12,.035,.2),.22),('extwall_E',ext('PU',.08,.022),.19),('extwall_Ws',ext('EPS',.08,.04),.28),('extwall_Wn',ext('mineral wool',.08,.036),.26)]:
        a[name]=assembly(layers,u,[.04,.13],'outdoor to room',9)
    a['intwall_1']=assembly(internal(.24),None,[.13,.13],'room to room, symmetric',10)
    a['int_wall_2']=assembly(internal(.115),None,[.13,.13],'room to room, symmetric',10)
    a['ceiling']=assembly([layer('screed',.04,1.4,2000,1000,surface=.6),layer('insulation',.04,.04,80,840),layer('concrete',.22,2,2400,1000),layer('plaster',.01,1,1200,1000),layer('under-ceiling insulation',.10,.035,80,840,surface=.17)],.233,[.10,.10],'attic to room',10)
    a['Ground']=assembly([layer('concrete',.22,2.1,2400,1000,surface=.6),layer('levelling fill',.029,.06,80,840),layer('PUR Daemmplatte 025',.030,.025,80,840),layer('composite PUR panel',.033,.023,80,840),layer('screed',.065,1.4,2000,1000,surface=.6)],.29,[.17,.17],'cellar to room; not soil',10)
    wood=layer('wood',.04,.131,600,1000,surface=.6)
    glass=layer('single glazing',.004,1,2500,750)
    # Door components are parallel, never a serial wood/glass stack.
    a['external_door_wood']=assembly([wood],None,[.04,.13],'outdoor to room',10)
    a['internal_door_wood']=assembly([wood],None,[.13,.13],'room to room',10)
    a['internal_door_glass']=assembly([glass],None,[.13,.13],'room to room',10)
    u_error={n:v['diagnostic_U_minus_published_W_m2K'] for n,v in a.items() if v['published_U_W_m2K'] is not None}
    # Report rather than force agreement: nominal surface-film assumptions are not solver inputs.
    windows=[]
    for w in g['windows']:
        ag,af,l,area=(w[k] for k in ('glass_m2','frame_m2','glass_edge_m','area_without_housing_m2'))
        check(close(ag+af,area),'window area closure')
        parts={'glass_W_K':1.1*ag,'frame_W_K':af,'edge_W_K':.05*l}
        h=sum(parts.values())
        windows.append(dict(room=w['room'],facade=w['facade'],type=w['type'],area_m2=area,glass_area_m2=ag,frame_area_m2=af,glass_edge_m=l,components=parts,component_H_W_K=h,component_U_W_m2K=h/area,published_whole_window_H_W_K=1.2*area))
    # Candidate assignments, retaining special under-window and housing area unresolved.
    faces=[]
    for f in g['external_faces']:
        n=f['facade']; room=f['room']; gross=f['gross_internal_face_m2']; opaque=f['opaque_including_unresolved_housing_candidate_m2']; housing=f['housing_projected_area_m2']
        record=dict(room=room,facade=n,gross_m2=gross,opaque_before_housing_m2=opaque,housing_projected_m2=housing,assembly={'N':'extwall_S_N','S':'extwall_S_N','E':'extwall_E','W':None}[n])
        if n=='W':
            gn=f['west_north_segment_m']*g['height']['O5_measured_m']; gs=f['west_south_segment_m']*g['height']['O5_measured_m']; op=gross-opaque
            check(close(gn+gs,gross),'west gross split')
            # Bounds on opening placement across the split, not probabilities.
            nlo=max(0,gn-op); nhi=min(gn,opaque)
            record.update(west_gross_N_m2=gn,west_gross_S_m2=gs,west_opaque_N_bounds_m2=[nlo,nhi],west_opaque_S_correlated_bounds_m2=[opaque-nhi,opaque-nlo],west_N_assembly='extwall_Wn',west_S_assembly='extwall_Ws')
        if n=='S' and room=='living':
            record.update(assembly=None,standard_assembly='extwall_S_N',under_type3_area_m2=None,under_type3_assembly='extwall_S_N_under_type3',note='Do not assign entire opaque face to the standard S/N assembly without under-window geometry.')
        check(opaque>0,'nonpositive face')
        faces.append(record)
    partitions=[]
    for p in g['partitions']:
        record=dict(rooms=p['rooms'],assembly=p['candidate_construction'],drawing_gap_m=p['drawing_wall_gap_m'],layer_thickness_m=a[p['candidate_construction']]['thickness_m'],gross_m2=p['gross_shared_area_m2'],net_plan_candidate_m2=p['net_opaque_plan_basis_m2'],opening_kind=p['opening_kind'])
        if p['opening_kind']=='sealed_door':
            leaf=p['measured_sealed_leaf_m2']; ga=.38*.64; wa=leaf-ga
            check(wa>0 and close(leaf,1.98*.935),'sealed leaf geometry')
            record.update(leaf_area_m2=leaf,glass_area_m2=ga,wood_area_m2=wa,net_leaf_candidate_m2=p['net_opaque_leaf_basis_candidate_m2'],diagnostic_leaf_H_W_K=wa*a['internal_door_wood']['diagnostic_U_W_m2K']+ga*a['internal_door_glass']['diagnostic_U_W_m2K'])
        partitions.append(record)
    check(sum(p['opening_kind']=='sealed_door' for p in partitions)==3,'sealed door count')
    check(sum(p['opening_kind']=='open_doorway' for p in partitions)==3,'open doorway count')
    length=g['bridge_length_candidates']; thin=length['internal_wall_clear_overlap_length_by_drawing_gap_m']['0.145']; thick=length['internal_wall_clear_overlap_length_by_drawing_gap_m']['0.27']
    bridge=dict(source='Specification v6 Tables 4a-d and p15; thermal_bridge_drawings.pdf; THERM_PSI_tab.ods',external_cases=[dict(insulation_k=.035,thickness_m=.12,floor_psi=.107,ceiling_psi=.084,corner_psi=.091),dict(insulation_k=.022,thickness_m=.08,floor_psi=.110,ceiling_psi=.089,corner_psi=.093)],internal=dict(thick_length_candidate_m=thick,thin_length_candidate_m=thin,floor_psi_spec=[.378,.243],floor_psi_ODS=[.338,.198],ceiling_psi_spec=[.204,.131],floor_spec_candidate_psiL_W_K=.378*thick+.243*thin,floor_ODS_candidate_psiL_W_K=.338*thick+.198*thin,ceiling_spec_candidate_psiL_W_K=.204*thick+.131*thin),columns=dict(count=4,floor_chi_each_W_K=.583,ceiling_chi_each_W_K=.436,floor_sum_W_K=4*.583,ceiling_sum_W_K=4*.436),window=dict(sill_psi=.14,reveal_psi=.08,lintel_psi=.05,sill_length_candidate_m=length['window_sill_and_lintel_width_sum_each_candidate_m'],lintel_length_candidate_m=length['window_sill_and_lintel_width_sum_each_candidate_m'],reveal_length_candidate_m=length['window_reveal_length_both_sides_without_housing_candidate_m']),reference_note='Internal dimensions; external junction calculations use outdoor 0 C, room 20 C, attic/cellar 10 C. Do not assign psiL to a single boundary indiscriminately: multi-boundary reference gradients differ. West EPS/mineral wool and mixed corners have no matching case in Table 4a. Internal wall floor ODS disagrees with v6; do not resolve silently. All lengths provisional; do not sum into building UA.')
    floor_area=sum(r['floor_area_m2'] for r in g['rooms'].values())
    check(close(floor_area,g['totals']['room_area_m2']),'floor area closure')
    extdoor=g['entrance']; ext_door=dict(gross_area_m2=extdoor['measured_gross_m2'],glass_area_m2=extdoor['glass_m2'],remaining_wood_candidate_m2=extdoor['measured_gross_m2']-extdoor['glass_m2'],glass_U_W_m2K=None,whole_door_U_W_m2K=None,note='Double-glazed door insert specified, but no matching U-value/frame/edge data; do not use facade-window U automatically.')
    check(close(sum(w['area_m2'] for w in windows),17.22),'window total')
    return dict(status=STATUS,source=dict(doi=g['source']['doi'],attribution=g['source']['attribution'],archive_sha256=archive_sha,source_file_sha256=src,geometry_file_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest()),assemblies=a,diagnostic_U_errors=u_error,film_assumptions='Illustrative constant films, outside/inside 0.04/0.13; internal vertical 0.13 each; ceiling 0.10 each and cellar floor 0.17 each. Not prescribed dynamic film coefficients or a claim of EN ISO compliance.',geometry_mapping=dict(external_faces=faces,partitions=partitions,horizontal=[dict(room=n,floor_assembly='Ground',floor_area_m2=r['floor_area_m2'],floor_boundary='measured cellar',ceiling_assembly='ceiling',ceiling_area_m2=r['ceiling_area_m2'],ceiling_boundary='measured attic') for n,r in g['rooms'].items()]),windows=dict(source='Specification v6 Table 2 and section 3.5; Tables 3a/b; Window 6.3 exports',glazing_layers=[dict(name='outer clear float glass',thickness_m=.004,conductivity_W_mK=1,density_kg_m3=2500,specific_heat_J_kgK=750),dict(name='90% argon gas gap per spec',thickness_m=.016,conductivity_W_mK=None),dict(name='inner Iplus E low-e glass',thickness_m=.004,conductivity_W_mK=1,density_kg_m3=2500,specific_heat_J_kgK=750)],glass_U_W_m2K=1.1,frame_U_W_m2K=1,glass_edge_psi_W_mK=.05,whole_window_U_W_m2K=1.2,export_glazing_U_W_m2K=1.13,export_gap_composition_note='Export names the mixture Air (10%) / Ar but prints Ar: 0%; do not infer gas properties from that field.',export_outer_pane_emissivities=[.837,.837],export_inner_pane_emissivities=[.037,.837],optical_angle_axis=[0,10,20,30,40,50,60,70,80,90,'hemispherical'],optics=OPTICAL,optical_directional_front_energy_closure_max=optical_residual,hemispherical_front_energy_signed_residual=hemispherical_residual,hemispherical_note='Source values retained; deficits 0.010 and 0.011 exceed rounding tolerance; not qualified for conservative diffuse radiation.',export_rows_identical=True,export_spectrum_mismatch='Both text exports match NFRC solar arrays; EN410 specification table differs. Supplier normal SHGC 0.62, EN410 table 0.602. Keep variants; no selection yet.',supplier_normal_SHGC=.62,blind_measured_absorptance=.32,assemblies=windows,total_component_H_W_K=sum(w['component_H_W_K'] for w in windows),total_whole_window_H_W_K=sum(w['published_whole_window_H_W_K'] for w in windows),note='Choose whole-window or component method, never both. SHGC is not transmittance; do not add full SHGC to explicit absorbed/transmitted solar gains.'),external_door=ext_door,thermal_bridges=bridge,unresolved=['Under-window area and housing allocation, west opening split, door rough opening vs leaf and frame, wall junction end faces, N2 height and columns unresolved from B1.', 'No complete door insert U-value or dynamic gas-gap model; roof/cellar/soil omitted because measured boundary temperatures are specified.', 'Bridge coefficient alternatives and multi-boundary heat allocation unresolved; no aggregate building UA. Hemispherical optical energy deficits unresolved.', 'Film coefficients illustrative; source properties not fitted. No solver integration, no empirical validation.'],checks=['exact source archive and CRC','B1 source checksums and key totals','positive layer properties','window area closure','optical export equality and NFRC mapping','ODS internal floor bridge values cross-checked','directional front solar energy closure within 0.002 rounding; hemispherical discrepancy flagged','partition opening classifications','west face gross closure','floor area closure'])

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--archive',type=Path,required=True); p.add_argument('--geometry',type=Path,required=True); p.add_argument('--output',type=Path,required=True); args=p.parse_args()
    result=build(args.archive,args.geometry)
    args.output.parent.mkdir(parents=True,exist_ok=True); args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(result['status'])
    for n,v in result['assemblies'].items(): print(f"{n}: R={v['material_R_m2K_W']:.6f} m2K/W C={v['areal_heat_capacity_J_m2K']/1000:.3f} kJ/m2K U_diagnostic={v['diagnostic_U_W_m2K']:.6f} W/m2K")
    print('Window H (component vs whole):',result['windows']['total_component_H_W_K'],result['windows']['total_whole_window_H_W_K'],'W/K')
    print('Internal floor bridge candidates (spec vs ODS):',result['thermal_bridges']['internal']['floor_spec_candidate_psiL_W_K'],result['thermal_bridges']['internal']['floor_ODS_candidate_psiL_W_K'],'W/K')
    print('Saved:',args.output)
if __name__=='__main__': main()
