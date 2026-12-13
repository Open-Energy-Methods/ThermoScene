# v0.2.0-rc1 — qualification and release boundaries

Status: 12 December 2026. Research candidate, not a certificate. Computational source checkpoint: `a748e6113da42bd64b07bfd1be2613a0990b7544`. Original public baseline: `adb447170e868d8567819840324939bdfb214421`.

| Gate | State |
|---|---|
| Original baseline preserved | Included in candidate |
| Selected development source and audit artifacts | Imported (219 changed paths in consolidation commit) |
| Frozen selected source/reference bytes | 210/210 verified across independent local checkout |
| Full Python regression, Windows, existing Python 3.10 environment | 271 passed, 1 optional skip; 709.82 s |
| Portable P1 Python/C++ protocol and characterization checks | Development checks passed; not a new clean-checkout C++ build |
| Annex 58 and KIT source reuse terms | Confirmed; attribution recorded; original archives excluded |
| Fresh dependency installation and hosted CI | Not established by local run |
| Baseline C++ clean-checkout build | Not rerun in this campaign |
| Complete EP07–EP10 replay from external source inputs | Not rerun in independent checkout |
| New Unreal plugin clean-checkout build and packaged runtime | Pending; development-workspace demonstrations only |
| Sustained live IR and lifecycle acceptance | Pending |
| Traceable radiometric calibration | Pending; outside software candidate scope |

See [Windows regression](WINDOWS_REGRESSION_2026-12-12.md), [byte manifest](QUALIFIED_SOURCE_SHA256.json), [source notices](THIRD_PARTY_NOTICES.md) and [research evidence](RESEARCH_EVIDENCE.md). No new Unreal maps, raw personal imagery, driver binaries, restricted standards or original benchmark archives are included by the consolidation. Additional assets and generated inputs require separate review. Preserve failed historical experiments and distinguish synthetic inputs from measurements. Do not equate numerical convergence with empirical accuracy, or claim production readiness, calibrated temperature, standard compliance or optical latency from this candidate.

Publication should use a new candidate tag only after review and hosted checks; never overwrite existing tags. The documentation-only follow-up records the prior computational checkpoint without asserting that the follow-up itself was subjected to another full scientific regression.
