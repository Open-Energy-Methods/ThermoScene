"""Partial-envelope steady-state civilian building transmission benchmark.
No weather, airflow, solar gains, ground model or temperature prediction.
Uses candidate net areas and BIM-declared assembly U-values, not measured inputs.
Usage: python benchmark_fzk_transmission.py BIM.json NET.json OUTPUT.json
"""
import argparse
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

OUTDOOR = {'outdoor_wall_candidate', 'outdoor_window_candidate',
           'outdoor_door_candidate', 'outdoor_roof_candidate'}
EXCLUDED = {'virtual_unresolved', 'external_slab_unresolved'}

def require(condition, message):
    if not condition:
        raise ValueError(message)

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def positive(x):
    return isinstance(x, (float, int)) and not isinstance(x, bool) and math.isfinite(x) and x > 0

def same(x, y):
    return math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-8)

def unique(rows, key):
    result = {r[key]: r for r in rows}
    require(len(result) == len(rows), f'Duplicate {key}')
    return result

def prepare(bim, net):
    require(bim['sha256'] == net['source_sha256'], 'IFC source hash mismatch')
    zones = unique([e for e in bim['elements'] if e['ifc_class'] == 'IfcSpace'], 'global_id')
    names = {g: e['properties_raw']['ArchiCADProperties']['Raumname'] for g,e in zones.items()}
    rows = unique(net['boundary_records'], 'boundary_step_id')
    source = unique(bim['space_boundaries'], 'step_id')
    require(rows.keys() == source.keys(), 'Boundary IDs do not agree')
    elements = unique(bim['elements'], 'step_id')
    ext, ground, links, excluded = [], [], [], []
    for i, r in rows.items():
        s = source[i]
        z = r['space_global_id']
        require(z in zones and z == s['space']['global_id'], f'Unknown/mismatched space {i}')
        require(r['classification'] == s['physical_or_virtual']+'_'+s['internal_or_external'], f'Classification mismatch {i}')
        c = r['category']
        if c in EXCLUDED:
            excluded.append({'id': i, 'zone': z, 'category': c, 'raw_area_m2': r['raw_area_m2'], 'candidate_net_area_m2': r['candidate_net_area_m2']})
            continue
        require(c in OUTDOOR | {'ground_candidate', 'internal'}, f'Unexpected category {c}')
        a, u = r['candidate_net_area_m2'], r['declared_u_W_m2K']
        require(positive(a) and positive(u), f'Invalid area/U at {i}')
        e = elements[s['element']['step_id']]
        us = [v['ThermalTransmittance'] for v in e['properties_raw'].values() if isinstance(v,dict) and 'ThermalTransmittance' in v]
        require(bool(us) and all(positive(v) and same(v,u) for v in us), f'U mismatch at {i}')
        require(a <= r['raw_area_m2'] + 1e-8, f'Net area greater than raw at {i}')
        if c == 'internal':
            require(r['classification'] == 'PHYSICAL_INTERNAL', f'Internal classification mismatch {i}')
            continue
        require(r['classification'] == 'PHYSICAL_EXTERNAL', f'External classification mismatch {i}')
        entry = {'id': i, 'zone': z, 'category': c, 'area_m2': a, 'U_W_m2K': u, 'H_W_K': a*u}
        (ext if c in OUTDOOR else ground).append(entry)
    used = set()
    for pair in net['physical_internal_pairs']:
        i,j = pair['boundary_step_ids']
        require(i != j and i not in used and j not in used, 'Duplicate internal pair')
        a,b = rows[i], rows[j]
        require(a['category'] == b['category'] == 'internal', 'Non-internal pair')
        require(source[i]['element']['step_id'] == source[j]['element']['step_id'], 'Pair element mismatch')
        require(a['space_global_id'] != b['space_global_id'], 'Pair self-loop')
        area = pair['candidate_one_side_net_area_m2']
        u = a['declared_u_W_m2K']
        require(positive(area) and same(area,a['candidate_net_area_m2']) and same(area,b['candidate_net_area_m2']) and same(u,b['declared_u_W_m2K']), 'Pair property mismatch')
        links.append({'ids':[i,j], 'zone_a':a['space_global_id'], 'zone_b':b['space_global_id'], 'area_m2':area, 'U_W_m2K':u, 'H_W_K':area*u})
        used.update((i,j))
    require(used == {i for i,r in rows.items() if r['category']=='internal'}, 'Unpaired internal boundary')
    require(len(ext)+len(ground)+2*len(links)+len(excluded)==len(rows), 'Accounting failure')
    return names,ext,ground,links,excluded

def evaluate(names, ext, ground, links, temperatures, outdoor, ground_ref):
    require(set(temperatures)==set(names), 'Missing or extra zone temperatures')
    require(all(math.isfinite(v) for v in [*temperatures.values(),outdoor,ground_ref]), 'Nonfinite temperature')
    z = {g:{'name':n,'temperature_C':temperatures[g],'outdoor_W':0.,'ground_proxy_W':0.,'interzone_net_out_W':0.} for g,n in names.items()}
    categories = defaultdict(float)
    for r in ext + ground:
        g=r['zone']; is_ground=r['category']=='ground_candidate'
        q=r['H_W_K']*(temperatures[g]-(ground_ref if is_ground else outdoor))
        z[g]['ground_proxy_W' if is_ground else 'outdoor_W'] += q
        categories[r['category']] += q
    flows=[]
    for r in links:
        a,b=r['zone_a'],r['zone_b']; q=r['H_W_K']*(temperatures[a]-temperatures[b])
        z[a]['interzone_net_out_W']+=q; z[b]['interzone_net_out_W']-=q
        flows.append({'ids':r['ids'],'a_to_b_W':q})
    for r in z.values():
        r['partial_transmission_net_out_W']=r['outdoor_W']+r['ground_proxy_W']+r['interzone_net_out_W']
    outdoor_total=math.fsum(r['outdoor_W'] for r in z.values())
    ground_total=math.fsum(r['ground_proxy_W'] for r in z.values())
    internal_total=math.fsum(r['interzone_net_out_W'] for r in z.values())
    total=math.fsum(r['partial_transmission_net_out_W'] for r in z.values())
    require(same(internal_total,0) and same(total,outdoor_total+ground_total), 'Energy accounting failure')
    return {'outdoor_C':outdoor,'prescribed_ground_reference_C':ground_ref,'zones':z,'category_W':dict(categories),'outdoor_total_W':outdoor_total,'ground_proxy_total_W':ground_total,'interzone_net_sum_W':internal_total,'partial_transmission_total_W':total,'internal_flows':flows}

def self_test():
    names={'a':'A','b':'B'}; ext=[{'zone':'a','category':'outdoor_wall_candidate','H_W_K':2.}]; ground=[{'zone':'b','category':'ground_candidate','H_W_K':3.}]; links=[{'ids':[1,2],'zone_a':'a','zone_b':'b','H_W_K':5.}]
    r=evaluate(names,ext,ground,links,{'a':20.,'b':18.},0.,10.)
    assert same(r['outdoor_total_W'],40.) and same(r['ground_proxy_total_W'],24.) and same(r['partial_transmission_total_W'],64.)
    assert same(r['zones']['a']['interzone_net_out_W'],10.) and same(r['zones']['b']['interzone_net_out_W'],-10.)
    r=evaluate(names,ext,ground,links,{'a':20.,'b':20.},20.,20.)
    assert same(r['partial_transmission_total_W'],0.) and all(same(v['partial_transmission_net_out_W'],0.) for v in r['zones'].values())
    r=evaluate(names,ext,ground,links,{'a':10.,'b':20.},30.,30.)
    assert same(r['partial_transmission_total_W'],-70.) and same(r['internal_flows'][0]['a_to_b_W'],-50.)
    return 3

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('bim'); p.add_argument('net'); p.add_argument('output'); a=p.parse_args()
    tests=self_test(); bim=json.loads(Path(a.bim).read_text(encoding='utf-8-sig')); net=json.loads(Path(a.net).read_text(encoding='utf-8-sig'))
    names,ext,ground,links,excluded=prepare(bim,net)
    H=defaultdict(float)
    for r in ext+ground: H[r['category']]+=r['H_W_K']
    equal={g:20. for g in names}; mixed={g:(18. if n in {'Schlafzimmer','Galerie'} else 22. if n=='Bad' else 20.) for g,n in names.items()}
    cases={'reference_20_0_10':evaluate(names,ext,ground,links,equal,0.,10.),'colder_20_minus10_5':evaluate(names,ext,ground,links,equal,-10.,5.),'mixed_zone_setpoints':evaluate(names,ext,ground,links,mixed,0.,10.)}
    result={'status':'provisional_partial_envelope_not_building_heat_load','source_sha256':bim['sha256'],'input_sha256':{'bim':digest(a.bim),'net':digest(a.net)},'synthetic_tests':tests,'zone_names':names,'category_H_W_K':dict(H),'outdoor_H_W_K':math.fsum(H[c] for c in OUTDOOR),'ground_proxy_H_W_K':H['ground_candidate'],'internal_H_W_K_once':math.fsum(r['H_W_K'] for r in links),'boundary_counts':{'outdoor':len(ext),'ground':len(ground),'internal_pairs':len(links),'excluded':len(excluded)},'outdoor_records':ext,'ground_records':ground,'internal_links':links,'excluded_records':excluded,'cases':cases,'limitations':['Prescribed temperatures only, no solved thermal state.','Ground reference is a prescribed proxy, not a validated ground heat transfer model.','No ventilation, infiltration, solar gains, internal gains, thermal bridges, HVAC or storage.','Virtual boundaries, external unresolved slab and uncovered solid-face area are not assigned heat flow.','Candidate areas and BIM-declared assembly U-values are not experimentally validated. Positive flux denotes net heat leaving the zone.']}
    Path(a.output).parent.mkdir(parents=True,exist_ok=True); Path(a.output).write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print('Synthetic tests:',tests); print('Boundary counts:',result['boundary_counts']); print(f"Outdoor H: {result['outdoor_H_W_K']:.6f} W/K | Ground proxy H: {result['ground_proxy_H_W_K']:.6f} W/K")
    for k,r in cases.items(): print(f"{k}: outdoor={r['outdoor_total_W']:.3f} W | ground_proxy={r['ground_proxy_total_W']:.3f} W | partial={r['partial_transmission_total_W']:.3f} W | interzone_sum={r['interzone_net_sum_W']:.3e} W")
    print('Saved:',a.output)
if __name__=='__main__': main()
