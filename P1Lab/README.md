# Local thermography laboratory

Independent development prototype for civilian building-envelope measurements. The camera temperature codes are not independently calibrated. The lab is separate from the numerical building playback.

From the repository root, with NumPy and g++ available:

```sh
python P1Lab/qualification/protocol_check.py
python P1Lab/characterization/characterization_check.py
```

The portable tests do not require a physical camera or Unreal. The Windows-only producer and viewer require separate runtime verification. For a synthetic run, use `python P1Lab/p1_shared_live.py --synthetic --seconds 120`. The native plugin is included as source; enable it in Unreal on Win64, build the editor with the installed engine/toolchain, create an empty level with one ThermoLiveIRActor, and use Play in New Editor Window. No map asset is shipped in this source-only import.

Physical acquisition additionally requires PyUSB, libusb-package and the separately obtained upstream [p3-ir-camera](https://github.com/jvdillon/p3-ir-camera) project on PYTHONPATH. The upstream dependency is not vendored. Record the upstream revision and review its license before reproducing or distributing any dependencies. Use a compatible local driver, close competing camera software, and keep personal recordings and device logs out of Git. The synthetic and physical streams are distinctly labelled. `p1_shared_verify.py --seconds 30` reads the existing Windows transport; it does not measure optical latency. Raw `.tsir` files are local-only. The characterization tools are prepared but the physical calibration campaign has not been completed.
