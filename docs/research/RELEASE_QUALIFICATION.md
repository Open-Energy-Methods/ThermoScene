# v0.2.0 research release candidate — qualification

This document is a release gate, not a certificate. The review branch starts from public baseline `adb447170e868d8567819840324939bdfb214421`. The current development workspace is not available through GitHub and contains additional tracked and untracked files.

## Import and provenance

1. Preserve the existing development workspace and its history. Use a separate clean checkout of this review branch for publication.
2. Select project-owned source, test fixtures, compact audit results and documentation. Confirm dependencies and inspect every changed file. Do not copy entire working directories or stage indiscriminately.
3. Keep the original public baseline tests and older demonstrations reproducible. Add later tests under separate, documented test targets; do not overwrite existing test modules.
4. Retain all original benchmark citations, licence notices and relevant environment/version pins. Distinguish development-reference JSONs from actual Windows results; never promote an illustrative fixture to measured evidence.
5. Review the rights for the IFC, derived Unreal assets, weather inputs, benchmark specifications, external Python drivers and SDK components. Link original downloads where rights are uncertain. Do not include restricted standards, personal logs, device identifiers, absolute user paths, raw personal imagery, USB driver binaries, Unreal build products or large experimental caches.
6. Verify Git LFS rules before including any reviewed Unreal binary assets. A clean clone must obtain any required LFS objects. Re-create the native laboratory map from documented steps if distribution of maps is undesirable.

## Acceptance gates

| Gate | State at review-branch creation |
|---|---|
| Public baseline preserved | Yes |
| Later development source and audit artifacts imported | Pending |
| License and private-data audit | Pending |
| Fresh-clone Python and C++ tests | Pending |
| Fresh-clone later building replay with source inputs | Pending |
| Fresh-clone Unreal build and playback | Pending |
| Sustained live-IR test and disconnect/reconnect | Pending |
| Experimental calibration | Not part of initial software release |
| Release tag and version metadata | Pending |

Record commands, dependency versions, output and commit SHA for each executed gate. A pass in the development checkout does not establish a fresh-clone pass. A failure remains visible with its scope and proposed remedy.

## Release policy

Publish a candidate only after source, evidence, reproducibility and licence review. Use a new version/tag rather than moving any existing tag. Do not describe the empirical model as validated to a standard, the camera as calibrated, or the prototype as a production-ready real-time digital twin. Keep any application portfolio description consistent with the exact branch reviewed.
