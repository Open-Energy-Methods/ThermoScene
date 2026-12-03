# Unreal Engine building temperature demonstrator

Status: source and CSV ready; Unreal Editor compilation and execution pending.
This is a scientific visualization of physical mean surface temperatures, not a
thermal-camera renderer or a live solver. Data are three archived synthetic
samples (09:00, 13:00, 18:00), not a 24-hour record. Linear interpolation is a
display convenience, not new physical results.

## Local setup

1. Confirm UE 5 version. Install its supported Visual Studio C++ toolchain if not
   already available. Create a blank C++ project named `ThermoSceneBuilding`.
   See https://dev.epicgames.com/documentation/en-us/unreal-engine/unreal-engine-cpp-quick-start .
2. Close the editor. Copy `unreal/Plugins/ThermoScenePlayback/` into the project's
   `Plugins/` folder. Reopen/build the project, enable the plugin if necessary,
   and restart. Save the build log and engine version.
3. Import `unreal/Data/BuildingSamples.csv` as a DataTable, selecting
   `BuildingTemperatureRow` as the row structure. See Epic's documentation:
   https://dev.epicgames.com/documentation/unreal-engine/data-driven-gameplay-elements?lang=en-US .
4. Place five separate cube meshes as four walls and a roof, and a ground plane.
   Label each by its orientation; this is schematic geometry, not a replica.
5. Create a simple Unlit material with scalar `TemperatureC` and a fixed,
   documented colour ramp (e.g. 0–70 °C). Create a dynamic material instance
   for each surface. In a Blueprint, call `Sample Building Temperature` with
   the imported DataTable and a selectable hour. On success, use the matching
   output for each surface's material parameter. On failure, show an unavailable
   message rather than inventing values. Display numeric values and units alongside
   the colours. Keep display range fixed across the sequence.
6. Record 09:00, 13:00 and 18:00 screenshots, plus a short animation if desired.
   Explicitly label the source as synthetic and interpolated frames as such.

## Acceptance checks (to perform in UE)

| Check | Expected |
|---|---|
| 09:00 east wall | 35.40 °C |
| 13:00 roof | 64.86 °C |
| 18:00 west wall | 43.26 °C |
| 11:00 east wall | 35.685 °C (linear interpolation only) |
| 08:00 and 19:00 | Function returns false |
| Missing/wrong DataTable | Function returns false |
| Editor build | No errors; record warnings and UE version |

## Remaining work

Native UE build, Blueprint level, materials, legends, and recordings are local
acceptance tasks, not supplied assets. No `.uasset` or `.umap` files are shipped.
For a later full-day building display, save the original simulation time series
from the Python model, including its timestamps; do not synthesize missing hours.

## Native automation acceptance (v0.1.3-rc1)

The plugin now contains an editor automation test named
`ThermoScene.Building.PlaybackValues`. After a successful local development-editor
build, open Tools > Test Automation (menu location varies by UE version), select
that test, run it, and save the result and engine version. It constructs a
transient DataTable from the archived values, tests out-of-order insertion,
endpoints, interpolation and invalid inputs. It does not import the CSV asset or
verify the level/material setup; perform those checks separately. Source has not
been compiled against Unreal here. References: Epic's [C++ automation tests](https://dev.epicgames.com/documentation/unreal-engine/write-cplusplus-tests-in-unreal-engine)
and [UDataTable::AddRow](https://dev.epicgames.com/documentation/unreal-engine/API/Runtime/Engine/UDataTable/AddRow).

Record the following in a local acceptance log: engine version, OS, compiler,
Git commit, build success/warnings, automation test result, DataTable import
result, three numerical spot checks and fixed legend range. Keep the gate open
until editor evidence exists. No thermal sensor rendering is tested here.
