# EP11A.3 development evidence

Linux container, portable g++ C++17 parser and palette (the same P1Wire.h used in Unreal). Python syntax checks passed for all three scripts. 5 unittest methods passed, including repeated subcases:

- encode/decode source types, byte-exact payload, malformed lengths/header/reserved bytes/CRC rejection;
- Python-to-C++ parity on a synthetic fixture and the previously extracted P1 JPEG raw plane (SHA-256 `2e84e997f3624d7b491582a7e8e3328820e88b1cd055637a383f209a86d82d75`), all 19,200 uint16 codes in original row order, exact re-encoded bytes, matching min/max/sum and candidate conversion;
- native C++ rejection of 12 header/payload corruptions plus truncated frame, per source and fixture;
- palette endpoints, clipping, grayscale midpoint;
- asymmetric synthetic source generation.

Actual raw data is not redistributed. Repeat with `python tests/test_protocol.py --actual-raw PATH_TO_38400_BYTE_PLANE` on a system with g++ and NumPy. Without the optional argument only synthetic fixtures run. Windows mapping, camera producer, native Unreal compilation, Slate display and frame timing are pending on the target machine. No claim of physical calibration or radiometric validation.
