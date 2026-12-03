# Thermal Master P1 — civilian building and laboratory observations

Status: planned. No real measurements have been collected in this repository.

## Instrument and data provenance

Manufacturer product page: https://thermalmaster.com/products/thermal-master-p1
lists native 160×120 detector, enhanced 320×240, 25 Hz, accuracy ±2 °C or ±2%,
and field of view 40° × 30.2°. Enhanced images are not native sensor samples.
The legacy synthetic camera assumed 52° × 39° and an 8–14 µm flat response;
these are not verified instrument parameters. Existing simulations are retained
unchanged. Confirm the exact model and application settings before measurements.
Manufacturer FAQ: https://thermalmaster.com/pages/faqs describes Temp Master
for P-series PC analysis, but does not establish raw per-pixel export for this unit.

## Initial measurement session

1. Record camera model, application version and settings; connect to Windows using
   the vendor software (https://thermalmaster.com/pages/download-center).
2. Inventory available outputs: numeric point/area readings, original thermal files,
   screenshots, video, and reports. Save one example of each supported type. Do
   not convert false-colour pixels into temperatures; retain original files locally.
3. For a benign room heat-transfer study, record a room-temperature matte surface
   and a second mildly warm matte surface alongside independent contact-thermometer
   readings. Avoid hot appliances, electrical panels and private identifying details.
4. Log repeated measurements, settings, timestamps, and source filenames using
   `data/templates/p1_building_observations.csv`. Mark unavailable references blank.
5. For a building-envelope observation, record a wall and window-surround surface
   in a room you have permission to inspect. Note that surface temperatures are
   not air temperatures and do not by themselves establish U-value or heat flux.

## Acceptance and reporting

- Retain vendor files and unedited readings. Record instrument uncertainty separately
  from the spread of repeated readings; sensitivity is not absolute accuracy.
- Label observations with no independent reference as observations, not validation.
- For a quantitative comparison, record the independent reference device and its
  uncertainty. A numerical discrepancy is not automatically a model error.
- Do not use the outdoor synthetic building run as a matched experimental case:
  the geometry, material properties and boundary conditions differ.
- Share only anonymized measurement data and permitted images. Do not commit raw
  images of identifiable people, addresses, or private interiors.

## Record-quality gate (v0.1.3-rc1)

Make a local copy of the template and enter actual observations. Run:

```sh
python scripts/check_p1_observations.py data/local/observations.csv --output data/local/observation_audit.json
```

The checker rejects malformed records, absent required metadata, timestamps
without timezone, invalid numerical fields and duplicate observation keys. An
empty template exits nonzero; rows with and without contact references are counted
separately. A successful record-quality gate does not validate instrument accuracy,
verify file contents or establish agreement with a physical model. Raw data and
identifiable imagery belong in a private local folder, not in Git. Synthetic test
fixtures are used only for automated checker tests.
