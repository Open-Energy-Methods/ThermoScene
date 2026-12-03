# ThermoScene project scope

General-purpose civilian thermal engineering research prototype, focused on
building envelopes, experimental heat transfer and scientific visualization.
The current milestone is reproducibility and a demonstrable building-temperature
workflow. Existing legacy demos are preserved; no new performance claims about
sensor simulation or autonomous systems are made.

| Workstream | Deliverable | Acceptance gate |
|---|---|---|
| Numerical baseline | Python and C++ solver verification | Full clean test suite and archived logs |
| Building data | Reproducible CSV from existing results | Exact source values and timestamps |
| Unreal Engine | Building playback source and local level | Native compile, numerical spot checks, documented visual evidence |
| P1 instrument | Recorded vendor export capabilities and settings | Original sample files plus data provenance |
| Laboratory | Benign contact-reference and room heat-transfer observations | Independent reference and uncertainty; matched conditions before validation claims |
| Scientific report | Methods, evidence, uncertainty, limitations | Clearly separated measured, synthetic and interpolated data |
| Release | Tagged repository with reproducible commands | All claimed checks actually executed |

Out of scope for this milestone: pretending synthetic data are measurements,
claiming engine execution before local testing, and extrapolating from three
archived building samples to an entire day. End-to-end real-time performance
is unverified. No work on military-specific operational scenarios is planned.
