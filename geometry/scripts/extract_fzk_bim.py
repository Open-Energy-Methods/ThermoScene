"""Read-only IFC inventory for civilian building-energy research."""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import ifcopenshell
from ifcopenshell.util.element import get_material, get_psets
from ifcopenshell.util.unit import calculate_unit_scale


def identity(e):
    if e is None:
        return None
    return {"step_id": e.id(), "ifc_class": e.is_a(),
            "global_id": getattr(e, "GlobalId", None),
            "name": getattr(e, "Name", None)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ifc", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    model = ifcopenshell.open(str(args.ifc))
    scale = calculate_unit_scale(model)
    sets = []
    for s in model.by_type("IfcMaterialLayerSet"):
        layers = [{"material": identity(l.Material), "thickness_m": l.LayerThickness * scale}
                  for l in s.MaterialLayers]
        sets.append({"step_id": s.id(), "name": s.LayerSetName,
                     "layers": layers, "total_thickness_m": sum(l["thickness_m"] for l in layers)})
    materials = []
    for m in model.by_type("IfcMaterial"):
        props = get_psets(m)
        issues = []
        for group, key in [("Pset_MaterialThermal", "ThermalConductivity"),
                           ("Pset_MaterialThermal", "SpecificHeatCapacity"),
                           ("Pset_MaterialCommon", "MassDensity")]:
            v = props.get(group, {}).get(key)
            if not isinstance(v, (int, float)) or isinstance(v, bool) or v <= 0:
                issues.append(key)
        materials.append({**identity(m), "properties_raw": props, "missing_or_nonpositive": issues})
    elements = []
    for cls in ("IfcWall", "IfcWindow", "IfcDoor", "IfcSlab", "IfcRoof", "IfcSpace"):
        for e in model.by_type(cls):
            mat = get_material(e, should_skip_usage=False)
            assembly = get_material(e, should_skip_usage=True)
            elements.append({**identity(e), "properties_raw": get_psets(e),
                             "material_association": identity(mat),
                             "material_definition": identity(assembly),
                             "layer_direction": getattr(mat, "LayerSetDirection", None),
                             "direction_sense": getattr(mat, "DirectionSense", None),
                             "offset_m": (mat.OffsetFromReferenceLine * scale
                                          if mat and mat.is_a("IfcMaterialLayerSetUsage") else None)})
    boundaries = []
    for b in model.by_type("IfcRelSpaceBoundary"):
        boundaries.append({**identity(b), "space": identity(b.RelatingSpace),
                           "element": identity(b.RelatedBuildingElement),
                           "physical_or_virtual": b.PhysicalOrVirtualBoundary,
                           "internal_or_external": b.InternalOrExternalBoundary,
                           "connection_geometry": identity(b.ConnectionGeometry)})
    data = {"source": args.ifc.name, "sha256": hashlib.sha256(args.ifc.read_bytes()).hexdigest(),
            "schema": model.schema, "ifcopenshell_version": ifcopenshell.version,
            "length_scale_to_m": scale, "material_layer_sets": sets,
            "materials": materials, "elements": elements, "space_boundaries": boundaries,
            "notes": ["Property and quantity values are raw IFC values; units are not normalized here.",
                      "Zero or missing thermophysical properties are not usable model inputs.",
                      "Layer order is IFC order, not an asserted indoor-to-outdoor orientation.",
                      "Space boundary records are not a validated thermal-zone network."]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(data, indent=2, ensure_ascii=True, default=str) + "\n", encoding="utf-8")
    print("Schema:", model.schema, "| length scale to m:", scale)
    print("Elements:", len(elements), "| Materials:", len(materials), "| Layer sets:", len(sets))
    for s in sets:
        print(ascii(s["name"]), "| layers:", len(s["layers"]), "| thickness m:", s["total_thickness_m"])
    print("Space boundaries:", len(boundaries))
    for k, v in sorted(Counter((b["physical_or_virtual"], b["internal_or_external"]) for b in boundaries).items()):
        print(k, v)
    print("Materials with missing/nonpositive thermal inputs:", sum(bool(m["missing_or_nonpositive"]) for m in materials))
    print("Saved:", args.output.resolve())


if __name__ == "__main__":
    main()
