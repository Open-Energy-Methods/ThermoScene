# EP06-E1 — Psychrometric warning closeout

**Date:** 2026-12-08. **Engine:** EnergyPlus 26.2.0-4bd7a1f26f.

This addendum supplements the original EP06 technical report; it does not change benchmark acceptance flags or the original weather data.

## Evidence and reproduction

The five annual equivalent-building simulations emitted the same psychrometric warning once, near January 12 16:39–16:40: `PsyPsatFnTemp`, called by `PsyTwbFnTdbWPb`, with intermediate input −524.95 °C. All completed without severe errors. The local read-only weather audit matched original input and EPW checksums and reported no screening issues. Shortened January 1–13 simulations reproduced the warning with both enabled and disabled ideal HVAC. The 240-minute outdoor traces were identical between those two configurations.

The independently bracketed phase-specific wet-bulb calculations agreed with the nearest admissible solution to a maximum of 0.000321751 K and RMSE of 0.000312496 K. Fifty-five recorded minutes had two admissible phase-specific roots. At 16:38 the recorded temperature was +0.000290 °C, with independent liquid and ice roots of +0.000589 and −0.153063 °C respectively. At 16:39 the reported wet bulb was −0.156005 °C, compared with an admissible ice root of −0.155688 °C; the liquid root was no longer admissible.

The user's subsequent local standalone functional API run reported a maximum difference of 0 K against all recorded wet-bulb outputs and emitted the same warning and intermediate argument at the trace record labelled 16:40. Its standalone warning metadata had an empty environment and a synthetic simulation-time string, so the trace record label and building simulation timestamps must not be conflated.

## Classification and limits

The standalone reproduction establishes that the psychrometric calculation can generate the warning without any building model or HVAC equipment. The phase-branch transition provides a plausible numerical explanation; the exact internal iteration trajectory was not instrumented. No incorrect final wet-bulb result was detected in the examined trace. The full annual energy impact was not quantified, and this result is not proof of zero impact. Do not edit the EPW, suppress the warning, or change the solver or acceptance criteria on this basis.

## Reproduction and evidence preservation

Retain the original `EP06_psychrometric_evidence.zip`, `audit_ep06_psychrometrics.py`, `audit_ep06_wetbulb_closeout.py`, both audit JSON reports, and the final locally generated `EP06_wetbulb_closeout.json` containing the standalone API result. The API result above is based on the user's terminal output; the final API-enriched JSON was not uploaded for this addendum. The earlier uploaded JSON contains independent phase-root results only. Preserve both failed EP06-C2 and EP06-D3B comparisons.
