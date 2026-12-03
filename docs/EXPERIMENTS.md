# Reference recordings with a handheld LWIR camera

These experiments produce real camera data to tune and check the model's surface properties. They are
written for the Thermal Master P1 (160 x 120 VOx microbolometer, 25 Hz, NETD 0.04 C, accuracy about
+/-2 C or 2 %, adjustable emissivity, Temp Master app on phone or Windows). Any radiometric LWIR camera
with an emissivity setting works the same way.

The synthetic versions of E1 and E2 are in `scripts/demo_can_calibration.py`; real recordings go
through `scripts/fit_recording.py` using the CSV template in `data/templates/`.

## Equipment

- The camera, on a phone stand or tripod, 0.30 m from the object, looking slightly down.
- A straight-sided cylindrical container about 6-8 cm across. Wrap it smoothly in kitchen aluminium
  foil, shiny side out. A printed drinks can is **not** bare metal: its lacquered print has a high
  emissivity, so it would not test the low-emissivity case.
- Black PVC electrical tape: one band about 4 cm wide around the middle. Electrical tape is a common
  thermography reference at about 0.95; the analysis carries it as 0.95 +/- 0.02.
- A digital kitchen probe thermometer for the water.
- A sheet of aluminium foil, crumpled and flattened again, for the reflected temperature.
- Kitchen scale and ruler: water mass, container radius and height, tape-band height.

## Before every session

1. Switch the camera on 10 minutes before recording. Microbolometers drift while they warm up, and
   the shutter clicks (non-uniformity correction) more often at first.
2. Use a closed room with no draughts, no direct sun, nothing hot within 1 m (radiators, laptops), and
   step back from the field of view while recording: a person is a large warm reflector.
3. Note the room air temperature (any thermometer away from the object).
4. In the app, set emissivity 0.95. Note every setting the app exposes (ambient temperature, distance).
5. Check what the Windows app can export (per-pixel CSV, radiometric image, video). If it exports raw
   temperature data, keep the raw files; the CSV below only needs area averages.

## Reflected temperature (needed for E1)

Hold the crumpled foil sheet where the container will stand, facing the camera. Set the camera
emissivity to 1.0 and read the average over the foil: that is the reflected apparent temperature
(`refl_C`). Set the emissivity back to 0.95.

## E1: emissivity of bare foil from a tape reference

1. Fill the container with water at about 60 C (record the mass) and stand it on a wooden surface.
2. Wait 2 minutes for the wall to settle, then read two rectangle averages: one inside the tape band
   (keep away from its edges) and one on bare foil above it.
3. Repeat at two later times.

The tape reading gives the surface temperature; the foil reading, with the reflected temperature,
gives the foil's band emissivity. With a +/-2 C camera, a low emissivity comes out with a wide interval.
In the synthetic run, a true 0.05 gave a median of 0.081 with a 95 % interval of 0.031-0.125. That
is the honest precision of the method, and the reason the interval is reported.

## E2: cooling curve

Same set-up, run for 40 minutes:
- camera: tape-band and bare-foil averages every 30 s (screenshots or a video read afterwards);
- thermometer: stir and read the water at 0, 10, 20, 30 and 40 minutes.

Fit with emissivity fixed from E1. From one cooling curve alone, convection and emissivity trade off
almost perfectly (posterior correlation -0.9998 in the synthetic run), so E1 has to come first.

## E3 (optional): model-house analogue

Two cardboard boxes of the same size under a desk lamp, one with a 0.5 l bottle of water inside for
thermal mass, the lamp on for 60 minutes and off for 30. Record the lit face of each box every
minute. This repeats a KTH laboratory exercise (thermal mass and time constants), now with a camera,
and tests the lumped transient model directly.

## CSV format

```
# camera_eps_setting = 0.95
# refl_C = 21.8
# room_C = 22.1
# water_kg = 0.330
# can_radius_m = 0.034
# can_height_m = 0.120
# tape_fraction = 0.33
t_s,tape_C,metal_C,thermometer_C
0,58.1,24.0,60.2
30,57.9,24.0,
...
```

Then `python scripts/fit_recording.py data/my_recording.csv --out results/my_recording`.

## What the results can and cannot show

- They can show whether the model's band emissivity and convection agree with a real camera within
  the stated uncertainty, and how large the reduced-model bias is on real data.
- They cannot validate the outdoor scenes (sun, sky, wind) or the camera's spectral response; the
  band is assumed to be 8-14 um because the P1 documentation found so far does not state it.
