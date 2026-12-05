# ThermoScene

**A real-time-capable facet thermal model, ray-traced 8-14 um rendering, and calibration tools for
fitting surface properties to LWIR camera recordings.**

Thermal-camera simulation needs more than plausible colours. A surface's temperature comes from
sunlight, sky and ground radiation, convection and the heat stored in its walls. What a camera
reports then also depends on the surface's emissivity, what it reflects and the camera's own
settings. This repository builds that chain end to end and checks each link:

1. **Physics:** every triangle of a scene is a facet with a layered wall. The model solves conduction
   through the wall, absorbed sun, longwave exchange with sky, ground and neighbouring facets, and
   convection that depends on wind or vehicle speed. Interior zones such as a car cabin, a room or a
   can of water are coupled implicitly.
2. **Rendering:** a ray tracer converts surface temperatures into band radiance, including emissivity,
   diffuse and mirror reflections of the environment, a cold LWIR sky and optional path attenuation.
3. **Camera:** a sensor model turns radiance into the apparent temperature an uncooled camera would
   display for its emissivity and reflected-temperature settings, with NETD noise.
4. **Calibration:** tools fit band emissivity and convection to camera readings, with uncertainty and
   identifiability made explicit.
5. **Engine path:** a header-only C++ port of the thermal step for game engines, and a playable
   Unreal building-envelope demonstrator.

It is a research prototype. **All results below are from synthetic scenes;** experimental validation with a
Thermal Master P1 is outstanding. Geometry is deliberately
generic. Not affiliated with any company.

> I specified the physics scope, the verification gates and the experiment design, and checked the
> results; implementation was AI-assisted.

## Run the building demonstrator

The Unreal project plays three precomputed, synthetic building-envelope samples. Its Level Blueprint drives the four walls and roof. Press **1** for 09:00, **2** for 13:00 and **3** for 18:00. The dashboard widget and its `UpdateDashboard` function are still under development.

1. Install Git LFS, Unreal Engine 5.8.4 and Visual Studio with Game development with C++ and a Windows SDK.
2. Run `git lfs install`, clone this repository, then run `git lfs pull` in the clone.
3. Build `MyProjectEditor` for Win64 Development and open `unreal/MyProject.uproject`. The startup level is `L_BuildingThermalLab`. Select **Play** and focus the viewport.

The playback guide includes the PowerShell build and launch commands, expected temperature readings and outstanding checks. The P1 protocol describes the measurements still needed for experimental validation. [Playback guide](docs/BUILDING_UNREAL_PLAYBACK.md) · [P1 study](docs/P1_BUILDING_STUDY.md) · [Project scope](docs/PROJECT_SCOPE.md)

The 5 December 2026 Windows verification run passed all 50 Python tests (Python 3.11.9), the standalone C++ test (GCC 13.2), and the Unreal playback automation test. The consolidated Win64 editor target built with Unreal Engine 5.8.4. The saved level opened, the DataTable matched all three CSV rows, and headless key input produced the expected roof temperature at each hour. Dashboard updates, rendered colours and physical P1 measurements remain outstanding.

## Prior status (v0.1.1-rc1)

The verification maintenance release candidate adds five building-envelope regression cases without changing
the physical models or existing simulation results. See [verification evidence and limitations](docs/VERIFICATION_EVIDENCE.md) and [changelog](CHANGELOG.md).

| Gate | Requirement | Status |
|---|---|---|
| G1 | Radiometry and camera equation | **Passed** |
| G2 | Sun position and clear-sky inputs | **Passed** for sun position; the LWIR sky model is a stated assumption |
| G3 | Conduction, surface balance, energy conservation | **Passed** |
| G4 | Ray tracing: view factors and multi-bounce transport | **Passed** |
| G5 | Calibration procedure on synthetic recordings | **Done, two findings** (below) |
| G6 | C++ core reproduces the Python model | **Passed** |
| G7 | Real recordings with a handheld LWIR camera | **Next:** protocol and fitting script ready ([`docs/EXPERIMENTS.md`](docs/EXPERIMENTS.md)) |
| G8 | Unreal Engine 5 playback | Building project integrated. See [playback checks](docs/BUILDING_UNREAL_PLAYBACK.md). |
| G9 | Live C++ coupling inside the engine | Planned |

## Results (synthetic)

### A parked car through a summer day

Helsinki, 21 June, clear sky, air 15-23 °C, wind 2 m/s ([`scripts/demo_car_day.py`](scripts/demo_car_day.py)).
The car is a dark painted box body with a glazed cabin on an asphalt pad. From 15:00 it drives at
25 m/s for 20 minutes, with an assumed 400 W/m² of engine-bay heat reaching the bonnet.

![car frames](results/figures/car_frames.png)

| Surface, °C | 15:00 parked | 15:20 after driving |
|---|---|---|
| Roof | 65.7 | 32.8 |
| Bonnet | 66.4 | 39.2 |
| Side glass | 38.7 | 24.9 |
| Cabin air | 50.6 | 30.1 |
| Asphalt in the open | 51.8 | 51.7 |
| Asphalt under the car | 34.0 | 31.5 |

* The glazing shows up cooler than the roof, partly because it reflects the cold LWIR sky.
* The car's shadow is clearly visible on the asphalt.
* Driving strips the roof's solar heat within minutes, while the bonnet stays warmer from the engine
  heat.

![car time series](results/figures/car_timeseries.png)

### A building through a day

Same site and day, wind 3 m/s, interior held at 21 °C, third of three simulated days
([`scripts/demo_building_day.py`](scripts/demo_building_day.py)).

![building frames](results/figures/building_frames.png)

| Surface, °C | 09:00 | 13:00 | 18:00 | daily peak (time) |
|---|---|---|---|---|
| east wall | 35.4 | 36.0 | 30.7 | 38.7 (11:00) |
| south wall | 20.0 | 38.1 | 36.6 | 42.2 (15:20) |
| west wall | 19.6 | 24.7 | 43.3 | 43.9 (19:00) |
| north wall | 19.6 | 24.1 | 25.8 | 27.3 (20:40) |
| roof | 41.6 | 64.9 | 47.6 | 65.6 (14:00) |
| open ground | 29.7 | 49.6 | 45.3 | 52.4 (15:00) |

The east wall peaks in the morning and the west wall in the evening. At midsummer the evening sun is
in the north-west, so even the north wall warms after 18:00. The dark, lightweight roof runs
hottest. The concrete walls lag the sun: the south wall peaks at 15:20, about two hours after the sun
is due south (13:22 local).

![building time series](results/figures/building_timeseries.png)

### Calibration on a synthetic recording (G5)

A can of 60 °C water with a black tape band stands in a 22 °C room. It is "filmed" by the modelled
160 × 120 camera with emissivity setting 0.95, NETD 0.04 K and a hidden +1.0 K offset
([`scripts/demo_can_calibration.py`](scripts/demo_can_calibration.py)). The calibration only uses
what a real experiment has: region-mean camera readings, a reflected-temperature reading, and five
thermometer readings of the water.

![can frame](results/figures/can_frame_5min.png)

* **E1, emissivity of bare aluminium from the tape reference:** median 0.081, 95 %
  interval 0.031-0.126. The true value is 0.05.
  A camera with ±2 °C accuracy measures a low emissivity only coarsely, so the interval is part of
  the result.
* **Finding 1, convection and emissivity are not separable from one cooling curve.** Fitting both
  from the camera series gives a posterior correlation of -0.9999; adding
  the thermometer leaves -0.9998. The data fix the total heat loss,
  not how it splits. So emissivity has to come from E1 first (`docs/EXPERIMENTS.md` orders the
  experiments this way).
* **Finding 2, a reduced model gives precise but biased parameters.** With the emissivity fixed from
  E1, the lumped can model gives a convection multiplier of 0.91 (95 % interval
  0.86-0.95), against 1.0 in the full facet model that made
  the data. The lumped model is a simplification of the full one, and that simplification bias, not
  noise, sets the error. Real recordings will need either the full model in the fitting loop or an
  explicit allowance for model error.

![can posteriors](results/figures/can_posteriors.png)

## Model

* **Facets and walls.** Each triangle carries a 1-D layered wall (finite volumes, node 0 on the
  surface). Steps are backward Euler; the surface T⁴ term is linearised and iterated (Newton). Zones
  are solved implicitly through a two-right-hand-side trick, so the step is unconditionally stable
  and conserves energy to the Newton tolerance.
* **Surface balance** (W/m², into the wall):
  α_s [DNI cos θ f_lit + DHI F_sky + ρ_env GHI (1 − F_sky)] + ε (G_lw − σT₀⁴) + h (T_air − T₀) + q.
  G_lw is the mean of σT⁴ over each facet's cosine-weighted hemisphere rays (sky, far ground or the
  facet hit). f_lit comes from shadow rays at four points per facet.
* **Sun and sky.** Sun position uses the NOAA solar-calculator equations. Clear-sky irradiance uses
  the Meinel air-mass model (diffuse = 10 % of direct), with Kasten-Young air mass. The broadband sky
  temperature follows Swinbank (1963).
* **Convection.** Forced flow uses a flat-plate correlation with a laminar leading section. Natural
  convection uses Churchill-Chu (vertical) and the horizontal-plate correlations. The two are
  combined as (h_F³ + h_N³)^(1/3). Air properties are taken at 300 K.
* **Rendering.** Ray casting uses numba-compiled Möller-Trumbore. Band radiance is
  ε_b L(T) + (1 − ε_b)[s L_mirror + (1 − s) L_env], with mirror recursion. The 8-14 µm sky radiance is
  ε_sky(θ) L(T_air), with ε_sky(θ) = 1 − (1 − ε_z)^(1/cos θ). This is an assumption; ε_z sets how cold
  a clear sky looks.
* **Camera.** The standard thermography equation
  W = ε τ W_obj + (1 − ε) τ W_refl + (1 − τ) W_atm, inverted for the camera's settings, with NETD
  noise. The legacy synthetic defaults use 160 × 120, 52° × 39° field of view and NETD 0.04 K; they are not a verified Thermal Master P1 model.

## Verification (G1-G4, G6)

From `scripts/run_verification.py` → [`results/verification.json`](results/verification.json), `pytest`
and the C++ tests:

| Check | Result |
|---|---|
| 8-14 µm band radiance (Gauss-Legendre) vs exact blackbody-fraction series, 200-1000 K | max relative difference 4.6 × 10⁻¹⁵ |
| Whole-spectrum integral vs Stefan-Boltzmann | 2.1 × 10⁻¹³ relative |
| Band-radiance lookup table (real-time path) | max relative error 3.8 × 10⁻⁶ |
| Sun position vs NREL SPA (pvlib), 5 sites, 3,149 daylight samples | max angular difference 0.015° |
| Transient wall vs exact series solution (Bi = 0.89) | 0.11 K at 10 segments / 60 s; observed order 1.03, 1.01, 1.01 (backward Euler) |
| Steady multilayer wall vs resistance network; radiative-equilibrium plate | agree to < 10⁻⁸ K |
| Energy conservation, full car scene with cabin zone | relative residual ≤ 1.3 × 10⁻¹¹ per step |
| Ray-traced view factors vs analytic, aligned parallel rectangles | ray-traced minus analytic: -0.18 %, -0.08 %, -0.18 % (three geometries) |
| Isothermal mirror cavity (ε = 0.3): deficit falls by (1 − ε) per bounce | matches the prediction to 2.2 × 10⁻⁷ (relative, including the lookup table) at every depth 0-8 |
| C++ core vs Python, 24 facets, 4 materials, 2 zones, 60 steps | max difference 1.6 × 10⁻¹⁰ K; band radiance 1.3 × 10⁻¹⁵ |

## Real-time budget

| Part | Cost |
|---|---|
| C++ thermal step, one core of the build container | about 0.4 µs per facet: 1,000 facets 0.35 ms, 10,000 facets 3.2 ms, 100,000 facets 41 ms |
| Python thermal solve, car scene (1,946 facets) | 2.0 ms per step |
| Python shadow rays, same scene (brute force, no BVH) | 214 ms per step |
| Python reference render, 160 × 120 / 320 × 240 | 0.7 s / 3.1 s |

The component timings depend on workload and hardware; 41 ms alone exceeds a 60 Hz frame budget (16.7 ms). Shadow rays and image formation are what
a game engine does on the GPU. The Python renderer is the reference that an engine rendering should
match, not the real-time path.

## Limitations

* Synthetic results only: no camera recording has been fitted yet (G7).
* The LWIR sky model and its zenith emissivity are assumptions; band emissivities are representative
  values, not measurements.
* In the thermal model, neighbouring surfaces exchange longwave radiation as black bodies at their
  previous-step temperature.
* Glass is opaque to sunlight: there is no solar transmission into the cabin. There is no wind
  direction, rain, dew, or directional and spectral emissivity.
* Convection uses air properties at 300 K. The clear-sky irradiance is a screening model, not
  measured weather.
* Geometry is coarse boxes and cylinders. The brute-force ray caster (no BVH) suits scenes of a few
  thousand triangles.
* The camera spectral response is assumed flat over 8-14 µm.

## Reproduce

Python 3.11+.

```sh
python -m pip install -r requirements.txt
python -m pytest -q                          # Python tests
cmake -S cpp -B cpp/build && cmake --build cpp/build && ctest --test-dir cpp/build   # C++ tests
python scripts/run_verification.py           # results/verification.json
python scripts/demo_car_day.py               # results/car_day.json, figures
python scripts/demo_building_day.py          # results/building_day.json, figures
python scripts/demo_can_calibration.py       # results/can_calibration.json, figures
python scripts/export_car_for_unreal.py      # exports/car/ for docs/UNREAL.md
python scripts/fit_recording.py data/your_recording.csv   # real camera data, docs/EXPERIMENTS.md
```

## Layout

```
thermoscene/
  radiometry.py   Planck band radiance, lookup table, camera measurement equation
  sun.py          sun position, clear-sky irradiance, sky temperature
  materials.py    layered walls, surface properties, lumped zones
  convection.py   forced and natural convection
  geometry.py     triangle meshes from primitives
  raycast.py      numba ray casting, hemisphere sampling
  thermal.py      facet thermal model (batch tridiagonal, Newton, implicit zones)
  scene.py        view rays, shadows, inputs, time stepping
  render.py       LWIR ray tracing and camera model
  scenes.py       demonstration scenes
  calibration.py  tape-reference emissivity, cooling-curve posterior
  export.py       game-engine export (OBJ, 16-bit atlas, palette)
unreal/           MyProject.uproject, Config/, Source/, Content/ThermoScene/, Plugins/, Data/
cpp/              header-only C++17 core, tests, benchmark
tests/            scientific model, building export and observation-audit regressions
scripts/          verification, demos, export, fitting real recordings
docs/             EXPERIMENTS.md, UNREAL.md, VERIFICATION_EVIDENCE.md
data/templates/   CSV template for recordings
results/          JSON records and figures from the scripts
exports/car/      ready-made Unreal playback assets (OBJ, atlas, palette, reference renders)
```

## References

* Incropera, DeWitt, Bergman, Lavine. *Fundamentals of Heat and Mass Transfer*: flat-plate,
  Churchill-Chu and horizontal-plate correlations, mixed-convection combination, air properties
  (Table A.4), view factor of aligned parallel rectangles, plane-wall series solution.
* Siegel and Howell. *Thermal Radiation Heat Transfer*: series for the blackbody fraction.
* NOAA Global Monitoring Laboratory, solar-calculator equations (after Meeus, *Astronomical
  Algorithms*). Reda and Andreas (2004), NREL Solar Position Algorithm, via pvlib (test reference).
* Kasten and Young (1989), air mass. PVEducation, Meinel clear-sky model. Swinbank (1963), sky
  temperature.
* Möller and Trumbore (1997), ray-triangle intersection.
* The thermography measurement equation as stated in FLIR camera documentation. ASTM E1862 for the
  reflected-temperature (foil) method.

