# ThermoScene building demonstrator

Open the saved building level to explore three precomputed, synthetic samples of building-envelope temperatures. Each wall and the roof has a separate material instance. The Level Blueprint samples the imported DataTable and sets material parameters during playback.

| Key | Sample hour | Reference value from the CSV |
| --- | --- | --- |
| 1 | 09:00 | East wall 35.40 °C |
| 2 | 13:00 | Roof 64.86 °C |
| 3 | 18:00 | West wall 43.26 °C |

Values between archived hours are linearly interpolated for display. The project plays archived output from the building simulation. The dashboard widget and its `UpdateDashboard` function are under development. Thermal Master P1 experimental validation is outstanding.

## Build and launch on Windows

1. Install Unreal Engine 5.8.4 and Visual Studio with Game development with C++, MSVC and the Windows SDK.
2. From the repository root, run `git lfs pull` before opening the project. Unreal requires the full binary packages.
3. Build the `MyProjectEditor` target for Win64 Development. Set `$engine` to the installation directory containing the engine’s `Engine` subdirectory. Run the following PowerShell commands from the repository’s `unreal/` directory.

```powershell
$project = (Resolve-Path .\MyProject.uproject).Path
& "$engine\Engine\Build\BatchFiles\Build.bat" MyProjectEditor Win64 Development "-Project=$project" -WaitMutex
& "$engine\Engine\Binaries\Win64\UnrealEditor.exe" $project /Game/ThermoScene/Maps/L_BuildingThermalLab
```

Launching the editor executable directly also works on machines where the project’s engine association is unregistered. In the editor, click Play, focus the game viewport and press 1, 2 or 3. The in-editor automation test is named `ThermoScene.Building.PlaybackValues`.

## Project files

| Path | Contents |
| --- | --- |
| `MyProject.uproject`, `Source/` | Project descriptor, build targets and the MyProject C++ module |
| `Config/` | Engine, editor, game and input defaults |
| `Content/ThermoScene/Maps/` | Saved building level and Level Blueprint |
| `Content/ThermoScene/Data/`, `Data/` | Imported DataTable and source CSV |
| `Content/ThermoScene/Materials/` | Temperature material and five surface instances |
| `Content/ThermoScene/UI/` | Dashboard widget |
| `Plugins/ThermoScenePlayback/` | Sampling library and its Unreal automation test |

## Verification coverage

On 5 December 2026 the consolidated editor target built on Windows 11 with Unreal Engine 5.8.4, Visual Studio 2026, MSVC 14.44 and SDK 10.0.22621. The engine loaded all nine project packages and their direct project and engine asset references. The level contained the north, south, east and west walls and roof. The three saved DataTable rows matched the CSV across every numeric field.

| Headless game input | Roof temperature reported by the Level Blueprint |
| --- | ---: |
| 1 (09:00) | 41.63 °C |
| 2 (13:00) | 64.86 °C |
| 3 (18:00) | 47.64 °C |

The check injected the named keys through Unreal’s input system in separate game sessions and read the Blueprint output after startup. The existing editor automation test, `ThermoScene.Building.PlaybackValues`, passed.

The numerical automation test builds an in-memory table and exercises the three archived hours, 11:00 interpolation, duplicate times, a missing table and out-of-range hours. The level uses the saved DataTable. Check its rows against the CSV and exercise the level’s key bindings independently of the plugin test.

Visual acceptance remains open for viewport colours, dashboard text and units, the fixed display range and the three reference screenshots. The dashboard needs an automated widget-update test. Experimental acceptance requires timestamped Thermal Master P1 observations and an independent temperature reference.

## Asset provenance

The level uses built-in Unreal assets from the locally installed engine. Keep Epic’s notices in the generated project module and targets. Epic’s terms govern its template material. [Unreal Engine EULA, sections 1 and 5(b)](https://www.unrealengine.com/eula/unreal)
