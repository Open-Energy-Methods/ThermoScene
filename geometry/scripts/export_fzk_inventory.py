"""Read-only architectural asset inventory for the FZK-Haus Unreal editor level."""
import csv
import json
from pathlib import Path
from collections import Counter
import unreal

ROOT_LABEL = 'AC20-FZK-Haus'


def hierarchy(actor):
    labels = []
    seen = set()
    while actor:
        key = actor.get_path_name()
        if key in seen:
            raise RuntimeError('Unexpected cycle in actor attachment hierarchy')
        seen.add(key)
        labels.append(actor.get_actor_label())
        actor = actor.get_attach_parent_actor()
    return list(reversed(labels))


def metadata(obj, warnings):
    if obj is None:
        return {}
    try:
        data = unreal.DatasmithContentLibrary.get_datasmith_user_data(obj)
        if data is None:
            return {}
        return {str(k): str(v) for k, v in data.get_editor_property('metadata').items()}
    except Exception as exc:
        warnings.append(f'{obj.get_path_name()}: metadata read failed: {exc}')
        return {}


def asset_path(obj):
    return obj.get_path_name() if obj else None


def main():
    subsystem = unreal.get_editor_subsystem(unreal.EditorActorSubsystem)
    actors = subsystem.get_all_level_actors()
    roots = [a for a in actors if a.get_actor_label() == ROOT_LABEL]
    if len(roots) != 1:
        raise RuntimeError(f'Expected one {ROOT_LABEL} actor, found {len(roots)}. Open L_ResidentialThermalLab first.')
    inventory = []
    warnings = []
    for actor in actors:
        chain = hierarchy(actor)
        if ROOT_LABEL not in chain:
            continue
        record = {
            'label': actor.get_actor_label(),
            'actor_path': actor.get_path_name(),
            'class': actor.get_class().get_name(),
            'hierarchy': chain,
            'actor_metadata': metadata(actor, warnings),
            'meshes': [],
        }
        for component in actor.get_components_by_class(unreal.StaticMeshComponent):
            mesh = component.get_editor_property('static_mesh')
            if mesh is None:
                continue
            record['meshes'].append({
                'component_name': component.get_name(),
                'mesh_asset': asset_path(mesh),
                'materials': [asset_path(component.get_material(i)) for i in range(component.get_num_materials())],
                'component_metadata': metadata(component, warnings),
                'asset_metadata': metadata(mesh, warnings),
            })
        inventory.append(record)
    inventory.sort(key=lambda r: r['actor_path'])
    counts = dict(sorted(Counter(r['class'] for r in inventory).items()))
    mesh_count = sum(len(r['meshes']) for r in inventory)
    out = Path(unreal.Paths.convert_relative_path_to_full(unreal.Paths.project_saved_dir())) / 'ThermoSceneAudit'
    out.mkdir(parents=True, exist_ok=True)
    payload = {'schema_version': 1, 'root_label': ROOT_LABEL, 'level_actor_count': len(actors),
               'building_actor_count': len(inventory), 'mesh_component_count': mesh_count,
               'actor_class_counts': counts, 'warnings': warnings, 'actors': inventory}
    json_path = out / 'FZK_Inventory.json'
    json_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding='utf-8')
    csv_path = out / 'FZK_Inventory.csv'
    with csv_path.open('w', newline='', encoding='utf-8-sig') as file:
        writer = csv.writer(file)
        writer.writerow(['actor_label', 'hierarchy', 'component', 'mesh_asset', 'materials'])
        for row in inventory:
            for mesh in row['meshes']:
                writer.writerow([row['label'], ' / '.join(row['hierarchy']), mesh['component_name'], mesh['mesh_asset'], ' | '.join(p or '' for p in mesh['materials'])])
    unreal.log(f'ThermoScene inventory: {len(inventory)} imported actors, {mesh_count} mesh components, {len(warnings)} metadata warnings')
    unreal.log(f'ThermoScene inventory saved: {json_path}')
    unreal.log(f'ThermoScene CSV saved: {csv_path}')


if __name__ == '__main__':
    main()
