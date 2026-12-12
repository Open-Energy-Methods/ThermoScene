"""Independent P1 producer. Retains the tested EP11A2a acquisition API."""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from p1_transport import *

def camera_frames(seconds):
    import usb.backend.libusb1
    import libusb_package
    backend=usb.backend.libusb1.get_backend(find_library=libusb_package.find_library)
    if backend is None: raise RuntimeError("No libusb backend")
    from p3_camera import P3Camera,get_model_config,extract_thermal_data,FrameMarkerMismatchError
    cfg=get_model_config('p1'); cam=P3Camera(config=cfg)
    try:
        cam.connect(); print('Device info:',cam.init(),flush=True); cam.start_streaming()
        end=time.monotonic()+seconds
        while time.monotonic()<end:
            try: frame=cam.read_frame()
            except FrameMarkerMismatchError: continue
            ts=time.time_ns()
            if len(frame)!=77452: continue
            raw=extract_thermal_data(frame,cfg)
            if raw is None or raw.shape!=(HEIGHT,WIDTH) or raw.dtype.kind!='u' or raw.dtype.itemsize!=2: continue
            yield raw.astype('<u2',copy=False).tobytes(),ts
    finally: cam.disconnect()

def replay_frames(path,seconds,fps):
    end=time.monotonic()+seconds; due=time.monotonic()
    if path.suffix=='.bin':
        raw=path.read_bytes()
        if len(raw)!=PAYLOAD: raise ValueError('Expected exactly 38400 raw bytes')
        while time.monotonic()<end:
            yield raw,time.time_ns(); due+=1/fps; time.sleep(max(0,due-time.monotonic()))
    else:
        with path.open('rb') as f:
            while time.monotonic()<end:
                blob=f.read(SIZE)
                if not blob: break
                source,_,_,_,raw=decode(blob)
                if source==SYNTHETIC: raise ValueError("Synthetic recordings are not camera replays; use --synthetic")
                yield raw,time.time_ns(); due+=1/fps; time.sleep(max(0,due-time.monotonic()))

def synthetic_frames(seconds,fps):
    # Deliberately labelled test pattern, not camera data. Asymmetric corners for orientation.
    yy,xx=np.indices((HEIGHT,WIDTH)); start=time.monotonic(); due=start; i=0
    while time.monotonic()-start<seconds:
        temp=8+22*xx/(WIDTH-1); temp[0:15,0:15]=35; temp[-15:,-15:]=5
        temp[(yy-60)**2+(xx-(20+i%120))**2<64]=34
        raw=np.rint((temp+273.15)*64).astype('<u2'); i+=1
        yield raw.tobytes(),time.time_ns(); due+=1/fps; time.sleep(max(0,due-time.monotonic()))

def main():
    p=argparse.ArgumentParser(); modes=p.add_mutually_exclusive_group(); modes.add_argument('--replay',type=Path); modes.add_argument('--synthetic',action='store_true')
    p.add_argument('--seconds',type=float,default=600); p.add_argument('--fps',type=float,default=25); p.add_argument('--record',type=Path); a=p.parse_args()
    if not 0<a.seconds<=600 or not 1<=a.fps<=30: p.error('seconds 0..600, fps 1..30 (replay/test only)')
    if a.record and a.record.suffix!='.tsir': p.error('recording must use .tsir suffix')
    source=SYNTHETIC if a.synthetic else REPLAY if a.replay else LIVE
    frames=synthetic_frames(a.seconds,a.fps) if a.synthetic else replay_frames(a.replay,a.seconds,a.fps) if a.replay else camera_frames(a.seconds)
    n=sent=busy=0; start=time.monotonic(); last=start; rec=None
    try:
        with Writer() as writer:
            if a.record: rec=a.record.open('xb')
            for raw,ts in frames:
                n+=1; blob=writer.publish(raw,n,ts,source)
                if blob is None: busy+=1
                else:
                    sent+=1
                    if rec: rec.write(blob)
                now=time.monotonic()
                if n==1 or now-last>=5:
                    t=np.frombuffer(raw,dtype='<u2').astype(float)/64-273.15
                    print(json.dumps(dict(source=source,session=writer.session,frames=n,published=sent,busy=busy,elapsed_s=round(now-start,3),min_C=float(t.min()),max_C=float(t.max()))),flush=True); last=now
    except KeyboardInterrupt: print('Stopped by operator',flush=True)
    finally:
        frames.close()
        if rec: rec.close()
    elapsed=time.monotonic()-start
    print(json.dumps(dict(status='P1_SHARED_SESSION_COMPLETE' if sent else 'NO_FRAMES',source=source,frames=n,published=sent,busy=busy,elapsed_s=elapsed,published_fps=sent/max(elapsed,1e-9))),flush=True)
    if not sent: raise SystemExit(1)
if __name__=='__main__': main()
