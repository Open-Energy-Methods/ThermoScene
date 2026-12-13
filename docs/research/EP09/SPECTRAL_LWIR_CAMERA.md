# EP09B — idealized exterior LWIR virtual camera

## Scope and reproducibility

This standalone postprocessor reads the completed EP09A source-solid mapping and the EP08C graded N32 synthetic-day results. It independently calls the upstream provenance and numerical refinement checks, verifies the mapping manifest and temperature field against the original N32 predictions, and requires all 29 exterior candidates and six explicitly excluded ground proxies. No thermal solver, IFC source, mapping script or cache is modified. Python 3.10, existing NumPy, SciPy, Shapely 2.1.2 and earlier EP08/09 scripts suffice; PNG output uses the standard library.

From the repository root:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe geometry/scripts/render_ep09b_lwir.py
```

Optional numerical smoke test: append `--self-test-only`. Optional example atmosphere sensitivity: append `--width 160 --height 120 --times 43200 --attenuation-m-inverse 0.01`. The attenuation coefficient is an illustrative gray value, NOT a measured weather property. Only exact recorded endpoint times are allowed. Default atmospheric attenuation is zero (transparent path), horizontal FOV is 55 degrees, resolution 320×240, views are four elevated and four low IFC-axis corner views; low height is 1.6 m above the minimum exported exterior geometry Z, not a surveyed terrain elevation. Times are 600, 43200 and 86400 seconds. These are synthetic day times, not an actual observation date. No t=0 field or periodic wrapping is invented.

## Radiometric convention

Planck spectral radiance: Bλ(T) = 2 h c² / [λ⁵ expm1(h c/(λ k T))], W m⁻² sr⁻¹ m⁻¹. Use 64-point Gauss–Legendre quadrature to integrate between 8 and 14 micrometres, with unity energy response inside the band, zero outside. No extra factor of π: this is radiance, not hemispheric exitance.

The gray, opaque, diffuse surface model uses ε=0.84 for effective windows and ε=0.90 for other exterior paths, the same illustrative values as EP08C. Window and frame are not distinguished. Thermal-band transmissivity of every surface is assumed zero; EP08C shortwave transmission is separate. The sky view proxy is F=(1+cos(tilt))/2, exactly the convention of EP08C. For each endpoint, use the sky and outdoor temperatures held during the ending interval (sampled at the interval midpoint by EP08C). These represent synthetic blackbody environments, not measured spectral radiance. Leaving radiance is

`L = ε Bband(T_surface) + (1−ε)[F Bband(T_sky) + (1−F) Bband(T_outdoor)]`.

Optional homogeneous nonscattering gray path: τ=exp(−κd); `Lcamera=τ L+(1−τ)Bband(T_outdoor)`. Default κ=0. No inverse-square correction is applied to radiance. Apparent blackbody temperature solves `Bband(Tapp)=Lcamera` using monotone bisection; this is NOT emissivity-corrected thermometry. Model lacks directional/specular environment reflection, measured spectral emissivity, sensor spectral calibration, optical PSF, detector noise, saturation, exposure and atmosphere spectroscopy. No claim of actual camera performance.

## Visibility and masking

The renderable geometry comprises 2,408 clipped source-solid thermal triangles with 29 stable thermal patch IDs. All 10,392 triangles from 23 exported IFC exterior construction elements are separately traced as opaque occluders. Pixel-centre double-sided ray/triangle intersections are accelerated via conservative projected triangle bounding boxes. Use the nearest intersection in each set. A mapped temperature is assigned only if nearest original element identity matches and nearest distances agree within 1 µm. This is a conservative geometric consistency criterion, not the EP09A projected-area tolerance. Camera masks: 0 = background (no source or mapped hit); 1 = mapped visible surface; 2 = unmodelled geometry or source correspondence mismatch. Unknown physical/radiometric values remain NaN. Original source depth is retained where available. Overhangs, reveals, exposed slab edges and other unmapped details must not receive invented temperatures. The complete building/terrain/furniture scene is NOT supplied to this ray tracer. A source hit outside mapped patches does not mean EP09A's projected reference coverage failed. Exterior-only stage; room boundary maps are not original interior solid geometry. Camera coordinates are IFC world metres, not Unreal centimetres.

## Output contract

`geometry/processed/ep09b/<identity>/report.json` lists all hashes, ray checks, masks, thermal/radiometric ranges, limitations and the actual union of visible patches. Identity binds upstream provenance, renderer hash, image dimensions, attenuation and times. Temporary directory is published atomically; an identical complete run is reused after checksum validation. Existing results are never overwritten. `surface_radiance.json` stores 144×29 endpoint tables of physical temperature, emitted, reflected and leaving band radiance, and apparent blackbody temperature before atmosphere, along with stable patch indices and original element GUID registry. Per-view camera JSON records basis, projection and pixel convention. Every frame has a compressed NumPy `.npz` containing mask, patch index, source element index, source distance, physical temperature, emitted and reflected band radiance, camera band radiance, apparent temperature and atmospheric transmittance. For lookup use the zero-based patch_index in surface_registry; -1 is invalid. All radiance values in W m⁻² sr⁻¹, temperature in °C, distance in metres. PNG previews have fixed −10 to 40 °C range for both physical and apparent fields, clipping outside range only in display; gray = unknown geometry, dark = background. Preview is a visualization, not an actual sensor frame.

## Verification

Self-tests: independent adaptive quadrature, blackbody inversion/monotonicity, ε=0 and ε=1 limits, isothermal reflection, atmosphere equilibrium/attenuation and analytic foreground occlusion. For each camera, compare 144 sampled rays (96 seeded random and up to 48 hit rays) per geometry set against an independently implemented plane and half-space intersection. Recompute pixel band radiance from inferred temperature. The reference report is a development result based on supplied Windows IFC triangles and locally reproduced EP08B/C predictions (previously rebound local network provenance, documented in EP09A). Windows output hashes can legitimately differ from the development reference; do not copy the development provenance into Windows. Runtime tests and reported metrics, not identity hash equality with reference, establish local reproducibility. No radiometric measurements or Unreal correspondence have been verified.
