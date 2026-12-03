# Unreal Engine integration

Two stages. Stage A needs no C++ and can be done in an afternoon once Unreal Engine 5 is installed.
Stage B couples the C++ core to the engine in real time.

**Status: neither stage has been run in Unreal yet.** The exported assets and the C++ core are
tested in this repository (atlas round trip, C++ against Python); everything that happens inside the
editor below is a plan until it has been done and screenshotted.

## Stage A: playback of a simulated day

`python scripts/export_car_for_unreal.py` writes `exports/car/`:

| File | What it is |
|---|---|
| `scene.obj` | One triangle per facet, scene frame x = east, y = north, z = up, metres. Texture coordinate u identifies the facet. |
| `brightness.png` | 16-bit greyscale atlas, width = facets, height = frames (one per hour). Value = LWIR brightness temperature, linear from -40 C (0) to 100 C (65535). |
| `colormap.png` | 256 x 1 display palette (inferno). |
| `export.json` | Decoding rule, frame times, axis convention, the reference camera pose. |
| `reference_HHMM.png` | Python renders from the same camera pose with camera emissivity 1 and no mirror bounces, which is what the atlas encodes. Use them to check the Unreal result. |

Steps (UE 5.4 or later):

1. **Mesh.** Import `scene.obj` into the Content Browser. Use a uniform scale of 100 (metres to cm).
   OBJ is usually treated as Y-up; if the car lies on its side, re-import with a +90 deg rotation about
   X. Check against `reference_1500.png`: the bonnet points east (scene +x).
2. **Atlas.** Import `brightness.png`. In the texture editor: Compression = Grayscale, sRGB off,
   Filter = Nearest, Mip Gen = NoMipmaps, X/Y tiling = Clamp, Never Stream on. A filtered or sRGB
   atlas would blend neighbouring facets or bend the temperature scale.
3. **Palette.** Import `colormap.png`: sRGB on, Filter = Bilinear, NoMipmaps, Clamp.
4. **Parameters.** Create a Material Parameter Collection `MPC_Thermal` with scalars `Frame` (0) and
   `Frames` (number of frames from `export.json`), `Tmin_C` (0) and `Tmax_C` (70).
5. **Material `M_LWIR`** (Surface, Unlit):
   - `u` = TexCoord[0].R
   - `v` = (Frame + 0.5) / Frames
   - `value` = TextureSample(brightness, UV = (u, v)), sampler type Linear Grayscale
   - `T_C` = -40 + 140 * value
   - `x` = saturate((T_C - Tmin_C) / (Tmax_C - Tmin_C))
   - Emissive Color = TextureSample(colormap, UV = (x, 0.5))
6. **Camera.** Place a CineCamera at the reference pose: Unreal X = 100 x, Y = -100 y, Z = 100 z
   (the Y flip converts the right-handed scene frame to Unreal's left-handed one), aimed at the
   target, horizontal field of view 52 deg.
7. **Animation.** In a Level Sequence, add a Material Parameter Collection track for `MPC_Thermal`
   and key `Frame` from 0 to Frames - 1.
8. **Evidence.** Screenshot each hour next to the matching `reference_HHMM.png`, and keep a short
   screen recording of the sequence. Small differences are expected from rasterisation versus ray
   casting at silhouettes; a systematic difference means a decoding or orientation error.

What Stage A demonstrates: game-engine import, a custom data-driven LWIR material and sequencing,
with a physics model upstream. What it does not: real-time physics inside the engine, mirror
reflections (the atlas is view-independent), sensor effects.

## Stage B: live coupling with the C++ core

`cpp/include/thermoscene/core.hpp` runs the facet thermal step at about 0.4 us per facet per step on
one core (100,000 facets in 41 ms). Plan for an Unreal plugin:

- `UThermalSceneComponent` (C++, ActorComponent) owns a `thermoscene::FacetModel`.
- Static per-facet data are exported from Python: material index, area, absorptivity, zone index,
  and the hemisphere view-ray hit lists (sky view and neighbour facets).
- Each thermal tick (for example once per simulated minute): the sun direction comes from the level's
  DirectionalLight; shadows from one `LineTraceSingleByChannel` per facet centroid towards the sun;
  absorbed solar and longwave irradiation are assembled in C++ exactly as `scene.py` does.
- The surface brightness temperatures are written into a `UTexture2D` with `UpdateTextureRegions`,
  and the same `M_LWIR` material reads it with v fixed.
- A test level compares the plugin's temperatures with the Python model for the same inputs (the
  golden-case idea from `cpp/tests`).

Stage B starts when Stage A works and Visual Studio with the Unreal C++ toolchain is installed, so
compiler errors can be fixed against a real build.

## What to claim after each stage

- After Stage A: "Built an Unreal Engine 5 playback of a simulated LWIR scene from exported per-facet
  temperature atlases, using a custom data-driven material and Sequencer."
- After Stage B: "Coupled a C++ real-time facet thermal model to Unreal Engine 5 as an actor
  component, with sun position and shadows taken from the engine."
