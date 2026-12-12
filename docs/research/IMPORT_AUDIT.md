# Import audit — 2026-12-12

204 selected files reconstructed from the release kit and local source review; all recorded SHA-256 digests matched. New building suite on Linux/Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, pytest 9.0.2: 188 passed, 18 failed, 15 setup errors, 1 optional skip. The observed failures were missing frozen fixtures. This was not a full checkout test. Portable C++17/Python wire tests: 5 passed; characterization utility tests: 3 passed. The six required fixtures are listed in FROZEN_INPUTS.json. No tolerances or tests were weakened.

The original local-only archives, third-party raw inputs, generated Unreal assets, personal recordings and private logs remain outside this import. Automated content checks are not licensing clearance. Fresh-checkout testing and reviewed distribution of inputs remain publication gates.
