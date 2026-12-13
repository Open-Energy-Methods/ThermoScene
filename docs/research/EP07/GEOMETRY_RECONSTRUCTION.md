# EP07-B1 — Twin Houses dimensioned geometry audit

Status: `PASS_drawing_geometry_consistency_not_solver_ready` (numerical consistency of manual transcription; not empirical validation or as-built certification).

Source: Paul Strachan and Ingo Heusler, *Empirical Whole Model Validation: Modelling Specification, Test Case Twin_House_1*, v6, 20 May 2014; Fraunhofer IBP `Zwillingshäuser_Plansatz.pdf`, sheet 3; `door_dimensions.jpg` and `Internal and external door.jpg`. Dataset: University of Strathclyde, 2015, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0 as declared by publisher; third-party items may have separate terms. The source archive is not redistributed.

## Method

The dimension labels and room area labels on sheet 3 were visually transcribed. Coordinates in metres relative to the NW inside corner of the original structural envelope (east-positive x, south-positive y). The structural width is 10.05 m, less 0.345 m at each side, giving a 9.36 m clear bounding square. North row widths 2.835 + 0.145 + 2.225 + 0.27 + 3.885 = 9.36 m. West chain 2.625 + 0.27 + 6.465 = 9.36 m; east chain 2.88 + 0.145 + 3.31 + 0.145 + 2.88 = 9.36 m. The 2.495 m O5 measured clear height is adopted provisionally for N2. Finished exterior dimensions, column displacement, and N2 measured height are not established. The drawing thickness is not silently substituted for the material layer sum in specification Table 2.

The script derives each room area and volume, facade exposure by boundary contact, internal partition length by projected overlap of clear rectangular faces separated by nominal wall gaps, and plan-based opening deductions. The resulting 11 connections match the drawing. Six openings are classified by the experimental specification, not by the original door symbols. The open doorway dimensions are nominal drawing dimensions; sealed leaf dimensions are separately recorded. Partition area is counted once per shared pair, not twice. Short wall-junction end faces are explicitly retained as residuals, not assigned to a neighbor or discarded. Floor and ceiling clear areas equal room floor areas; the partition footprint is separate.

The original drawing's living-room south glazing is superseded by specification Figure 4 and Table 1. Seven facade windows, excluding attic and entrance glazing, total 17.22 m² without housing, 19.36 m² with housing (rounded source values). Type 2 housing-inclusive height 2.57 m exceeds room clear height; full housing deductions are sensitivity candidates, not final net wall areas. The measured entrance assembly is 0.985 × 2.025 m and its glazed portion 0.585 × 0.535 m. This differs from nominal 1 × 2 m plan dimensions. Wall below type 3 has distinct construction; its as-built extent, sill heights, reveal geometry and housing placement require further inspection. Thermal-bridge candidate lengths are recorded, not multiplied by psi values yet. The four support columns are retained as a count only.

## Reproduction

Run in repository root (Python standard library only):

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/audit_ep07b1_geometry.py --archive validation/annex58/experiment1/source/Supplementary_files.zip --output validation/annex58/experiment1/audit/Annex58_EP07B1_geometry.json
```

Expected status: `PASS_drawing_geometry_consistency_not_solver_ready`.

Checks cover archive checksum, CRC, file count, source hashes, footprint chain, printed room areas to ±0.005 m² rounding, nonoverlap, adjacency, door count, positive area deductions, facade-length closure and glazing area closure. Total clear area 81.689825 m²; volume candidate 203.816113375 m³; shared gross partition area (one side) 68.08855 m²; nominal-plan net partition area (one side) 57.14905 m²; external clear room-face gross area 90.306525 m²; room-side wall junction residual 2.407675 m². No existing solver or test baseline changed. DWG was not parsed; PDF dimensions are the basis. No actual thermal simulation, calibration, or empirical validation is performed. This register supersedes the preliminary geometry register, but it does not authorize solver integration until construction and boundary treatment are reviewed.
