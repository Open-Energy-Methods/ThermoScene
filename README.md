# ThermoScene

**Building thermodynamics · spectral infrared simulation · experimental thermography**

ThermoScene is an independent, AI-assisted engineering research project investigating the relationship between transient heat transfer, surface temperature and long-wave infrared (LWIR) observations. Its civilian applications are building-envelope analysis, energy modelling and controlled heat-transfer experiments.

> **v0.2.0-rc1 research candidate — 12 December 2026:** selected building and thermography source, frozen reference inputs and compact audit evidence are consolidated. The independent Windows checkout of `a748e61` passed 271 Python tests (one optional evidence test skipped), and all 210 selected source/reference byte hashes matched. Full empirical replay, fresh-checkout native Unreal builds and radiometric calibration remain outstanding. This is a source-only research candidate, not a production digital twin. See [qualification record](docs/research/WINDOWS_REGRESSION_2026-12-12.md).

![Synthetic building-envelope thermal simulation](results/figures/building_frames.png)

*Original released synthetic building example; not a measured thermogram or the later IFC model.*

## Research approach

```mermaid
flowchart LR
    A[Building geometry and boundary conditions] --> B[Transient thermal network]
    B --> C[Physical surface temperatures]
    C --> D[8–14 µm radiance and apparent temperature]
    D --> E[Unreal surface playback]
    F[Controlled physical measurements] --> G[Experimental thermography]
    G --> H[Future measured-versus-model comparison]
    D --> H
```

The simulated and experimental paths remain separate. The planned comparison does not imply a calibrated digital twin or a completed experimental validation.

## Selected development results

| Investigation | Observed result | Evidence boundary |
|---|---|---|
| Annex 58 Twin Houses | 888 h per house, two houses; hourly and native 10-minute replay | Empirical comparison; both houses inspected |
| Native 10-minute ROLBS room-air RMSE | 0.376 K (N2), 1.083 K (O5) | Model discrepancy remains |
| Constant-30°C heating prediction | −14.78% (N2), −18.96% (O5) | Underprediction retained |
| IFC-derived FZK-Haus model | 7 zones; 52 thermal paths; 893 physical states in graded N32 model | Synthetic forcing; not measured FZK weather |
| Unreal surface playback | 12,528 numerical reference values compared; maximum absolute discrepancy below 2 × 10⁻⁶ in respective units | Numerical playback verification, not GPU radiometric validation |
| Independent live IR laboratory | Native 160 × 120 temperature-code display; 24.9 texture updates/s observed | Single focused-session observation, uncalibrated |
| Shared-memory read | 748 frames / 30 s; zero skips and rejected attempts; mean host-frame age 8.35 ms | Independent reader; not optical latency |

Detailed interpretation, provenance and outstanding checks: [Research evidence](docs/research/RESEARCH_EVIDENCE.md) · [Release qualification](docs/research/RELEASE_QUALIFICATION.md).

## Run the software

Python 3.10 (tested on Windows) or a compatible newer environment, and a C++17 compiler for the separate C++ baseline:

```sh
python -m pip install -r requirements.txt
python -m pytest -q
cmake -S cpp -B cpp/build
cmake --build cpp/build
ctest --test-dir cpp/build --output-on-failure
python scripts/run_verification.py
python scripts/demo_building_day.py
```

The public baseline includes a layered facet thermal solver, convection and radiative exchange, an idealized band-integrated camera, calibration studies on synthetic data, and a C++ thermal core.

The legacy Unreal demonstrator uses precomputed temperatures. Install Git LFS, Unreal Engine 5.8.4 and Visual Studio with Game development with C++ and Windows SDK; follow the [building playback guide](docs/BUILDING_UNREAL_PLAYBACK.md). Do not confuse playback with a coupled runtime solver.

## Empirical benchmark results

![Annex 58 benchmark comparison](docs/research/figures/annex58_comparison.png)

Both houses were inspected during development. Remaining heating-energy bias is deliberately shown; this is not blind validation.

## Documentation

[Research reproduction guide](docs/research/REPRODUCTION.md) | [Local thermography laboratory](P1Lab/README.md)


| Document | Purpose |
|---|---|
| [Research evidence](docs/research/RESEARCH_EVIDENCE.md) | Later development results and limitations |
| [Release qualification](docs/research/RELEASE_QUALIFICATION.md) | Source import, data provenance and acceptance gates |
| [Baseline verification](docs/VERIFICATION_EVIDENCE.md) | Analytical and numerical reference checks |
| [Experiment protocol](docs/EXPERIMENTS.md) | Synthetic calibration and planned experiments |
| [Building playback](docs/BUILDING_UNREAL_PLAYBACK.md) | Existing Unreal demonstrator |
| [Project scope](docs/PROJECT_SCOPE.md) | Intended civilian research scope |
| [Changelog](CHANGELOG.md) | Release history |

The [original README at the baseline commit](https://github.com/Open-Energy-Methods/ThermoScene/blob/adb447170e868d8567819840324939bdfb214421/README.md) preserves the full legacy model equations, reference tests, figures and performance tables.

## Scientific boundaries

- Numerical convergence is not empirical accuracy; benchmark heating-energy bias remains substantial.
- FZK-Haus constructions, optics and forcing include explicitly assumed parameters. The idealized LWIR response is not a calibrated model of a commercial camera.
- Live temperature codes use a provisional conversion; absolute calibration, repeatability, emissivity correction, uncertainty and optical latency remain outstanding.
- Unreal numerical playback and observed texture uploads do not establish GPU radiance fidelity, packaged execution or sustained performance under a complex scene.
- Development was AI-assisted; engineering scope, test gates and interpretation were directed and reviewed by the project author. Not affiliated with a manufacturer or prospective employer.

## License and citation

Project-owned code is licensed under [MIT](LICENSE). Third-party geometry, benchmark observations, tools and Unreal assets retain their own terms. Cite the software using [CITATION.cff](CITATION.cff); cite the underlying benchmark and geometry separately (see [third-party notices](docs/research/THIRD_PARTY_NOTICES.md)).
