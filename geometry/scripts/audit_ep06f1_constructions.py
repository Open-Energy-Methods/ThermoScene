"""EP06-F1: read-only audit of civilian residential thermal constructions.
No material identification, parameter fitting or solver modifications.
"""
import argparse
import collections
import hashlib
import json
import math
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    raw = Path(path).read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def unique_index(rows, key):
    out = {r[key]: r for r in rows}
    require(len(out) == len(rows), f'Duplicate {key}')
    return out


def positive(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) and x > 0


def family(p):
    if p['kind'] == 'internal':
        return {'IfcWallStandardCase': 'internal_wall', 'IfcSlab': 'intermediate_slab', 'IfcDoor': 'internal_door'}[p['ifc_class']]
    return {'outdoor_wall_candidate': 'external_wall', 'outdoor_roof_candidate': 'roof',
            'outdoor_window_candidate': 'external_window', 'outdoor_door_candidate': 'external_door',
            'ground_candidate': 'ground_slab'}[p['category']]


def audit(bim, contract, candidates, bim_sha):
    require(contract['input_sha256']['bim'] == bim_sha == candidates['input_export_sha256'], 'BIM hash mismatch')
    require(contract['source_ifc_sha256'] == bim['sha256'] == candidates['source_ifc_sha256'], 'Source IFC hash mismatch')
    elements = unique_index(bim['elements'], 'global_id')
    materials = unique_index(bim['materials'], 'step_id')
    layer_sets = unique_index(bim['material_layer_sets'], 'step_id')
    mapping = unique_index(candidates['ifc_material_mapping'], 'step_id')
    boundary = unique_index(bim['space_boundaries'], 'step_id')
    unique_index(contract['paths'], 'id')
    groups = collections.defaultdict(list)
    rows = []
    used_boundaries = set()
    for p in contract['paths']:
        e = elements[p['element_id']]
        require(e['ifc_class'] == p['ifc_class'], 'IFC class mismatch: ' + p['id'])
        u_values = [v['ThermalTransmittance'] for v in e['properties_raw'].values() if isinstance(v, dict) and 'ThermalTransmittance' in v]
        require(len(u_values) == 1 and positive(u_values[0]) and math.isclose(u_values[0], p['U_W_m2K'], rel_tol=1e-12), 'U mismatch: ' + p['id'])
        require(positive(p['area_m2']) and math.isclose(p['H_W_K'], p['area_m2'] * p['U_W_m2K'], rel_tol=1e-12), 'H mismatch: ' + p['id'])
        for bid in p['boundary_ids']:
            require(bid not in used_boundaries, f'Reused boundary {bid}')
            used_boundaries.add(bid)
            b = boundary[bid]
            require(b['element']['global_id'] == e['global_id'], f'Boundary element mismatch {bid}')
        definition = e.get('material_definition') or {}
        layer_set = layer_sets.get(definition.get('step_id'))
        layers = []
        if layer_set:
            for layer in layer_set['layers']:
                mid = layer['material']['step_id']
                material = materials[mid]
                require(positive(layer['thickness_m']), 'Nonpositive thickness')
                layers.append({'material_step_id': mid, 'material_name': material['name'],
                               'thickness_m': layer['thickness_m'],
                               'missing_or_nonpositive_properties': material['missing_or_nonpositive'],
                               'scenario_candidate_ids': mapping[mid]['candidate_ids']})
            require(math.isclose(sum(l['thickness_m'] for l in layers), layer_set['total_thickness_m'], rel_tol=1e-12), 'Layer thickness mismatch')
        r = {'path_id': p['id'], 'family': family(p), 'element_id': e['global_id'], 'element_name': e['name'],
             'boundary_ids': p['boundary_ids'], 'area_m2': p['area_m2'], 'declared_U_W_m2K': u_values[0],
             'H_W_K': p['H_W_K'], 'baseline_storage_mode': p['storage_mode'],
             'baseline_storage_J_K': p['storage_capacity_J_K'], 'layer_definition_class': definition.get('ifc_class'),
             'layers': layers, 'physical_construction_qualified': False}
        rows.append(r); groups[r['family']].append(r)
    excluded = {e['id'] for e in contract['excluded_records']}
    require(not used_boundaries & excluded, 'Excluded boundary also active')
    require(used_boundaries | excluded == set(boundary), 'Boundary accounting incomplete')
    summary = {}
    for name, g in sorted(groups.items()):
        summary[name] = {'paths': len(g), 'unique_elements': len({r['element_id'] for r in g}),
                         'area_m2': math.fsum(r['area_m2'] for r in g), 'H_W_K': math.fsum(r['H_W_K'] for r in g),
                         'declared_U_W_m2K': sorted({r['declared_U_W_m2K'] for r in g}),
                         'paths_with_explicit_layers': sum(bool(r['layers']) for r in g),
                         'baseline_storage_J_K': math.fsum(r['baseline_storage_J_K'] for r in g)}
    # The previously adopted film resistances are illustrative, not normative design values.
    walls = {}
    for name, film in [('external_wall', 0.17), ('internal_wall', 0.26)]:
        g = groups[name]
        require(all(len(r['layers']) == 1 for r in g), 'Unexpected wall layering')
        thicknesses = {r['layers'][0]['thickness_m'] for r in g}
        ids = {r['layers'][0]['material_step_id'] for r in g}
        us = {r['declared_U_W_m2K'] for r in g}
        require(len(thicknesses) == len(ids) == len(us) == 1, 'Nonuniform wall family')
        d, mid, u = next(iter(thicknesses)), next(iter(ids)), next(iter(us))
        require(1/u > film, 'Nonpositive construction resistance')
        comparison = []
        for cid in mapping[mid]['candidate_ids']:
            mat = candidates['reference_candidates'][cid]
            k, rho, cp = (mat[key] for key in ('k_W_mK', 'rho_kg_m3', 'cp_J_kgK'))
            require(all(positive(x) for x in (k, rho, cp)), 'Invalid scenario material')
            predicted_u = 1/(film + d/k)
            comparison.append({'candidate_id': cid, 'U_W_m2K': predicted_u, 'relative_U_error': predicted_u/u-1,
                               'areal_capacity_J_m2K': d*rho*cp, 'status': 'scenario_only'})
        walls[name] = {'material_step_id': mid, 'thickness_m': d, 'declared_U_W_m2K': u,
                       'assumed_film_R_m2K_W': film, 'implied_homogeneous_k_W_mK': d/(1/u-film), 'candidates': comparison}
    return {'status': 'PASS_inventory_not_physical_validation', 'active_paths': len(rows),
            'unique_active_elements': len({r['element_id'] for r in rows}), 'covered_boundary_records': len(used_boundaries),
            'excluded_boundary_records': len(excluded), 'material_records': len(materials),
            'material_records_missing_properties': sum(bool(m['missing_or_nonpositive']) for m in materials.values()),
            'families': summary, 'wall_consistency': walls, 'paths': rows,
            'limitations': ['IFC U values are declarations, not measurements.', 'Film resistances are illustrative assumptions from the existing candidate register.',
                            'Material candidates are unconfirmed and do not establish actual construction layers.',
                            'Ground U is an equivalent baseline parameter, not a soil or slab model.', 'No solar, moisture, surface temperature or transient validation is performed.']}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bim', default='geometry/processed/FZK_BIM.json')
    p.add_argument('--contract', default='validation/energyplus/EP06_network_contract.json')
    p.add_argument('--materials', default='geometry/processed/FZK_material_candidates_v0_1.json')
    p.add_argument('--output', required=True)
    a = p.parse_args()
    out = Path(a.output)
    b, bh = load(a.bim); c, ch = load(a.contract); m, mh = load(a.materials)
    require(c['input_sha256']['materials'] == mh, 'Material register hash mismatch')
    result = audit(b, c, m, bh)
    result['input_sha256'] = {'bim': bh, 'contract': ch, 'materials': mh}
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open('x', encoding='utf-8', newline='\n') as f:
        json.dump(result, f, indent=2, allow_nan=False); f.write('\n')
    print(result['status'])
    print('Paths:', result['active_paths'], 'Elements:', result['unique_active_elements'], 'Excluded boundaries:', result['excluded_boundary_records'])
    for name, row in result['families'].items():
        print(name, row['paths'], f"area={row['area_m2']:.6f} m2", f"H={row['H_W_K']:.6f} W/K")
    for name, row in result['wall_consistency'].items():
        print(name, 'implied k:', row['implied_homogeneous_k_W_mK'])
    print('Saved:', out)


if __name__ == '__main__':
    main()
