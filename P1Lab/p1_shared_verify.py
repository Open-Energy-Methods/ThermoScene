"""Read-only Windows diagnostic of shared mapping; no USB or Unreal dependencies."""
import argparse
import ctypes as C
from ctypes import wintypes as W
import json
import time
import struct
import os
from p1_transport import BASE,SIZE,decode

def main():
    p=argparse.ArgumentParser();p.add_argument('--seconds',type=float,default=10);a=p.parse_args()
    if os.name!='nt':p.error('Windows only')
    if not 0<a.seconds<=60:p.error('seconds must be 0..60')
    k=C.WinDLL('kernel32',use_last_error=True)
    k.OpenFileMappingW.argtypes=[W.DWORD,W.BOOL,W.LPCWSTR];k.OpenFileMappingW.restype=W.HANDLE
    k.OpenMutexW.argtypes=[W.DWORD,W.BOOL,W.LPCWSTR];k.OpenMutexW.restype=W.HANDLE
    k.MapViewOfFile.argtypes=[W.HANDLE,W.DWORD,W.DWORD,W.DWORD,C.c_size_t];k.MapViewOfFile.restype=C.c_void_p
    k.UnmapViewOfFile.argtypes=[C.c_void_p];k.UnmapViewOfFile.restype=W.BOOL
    k.WaitForSingleObject.argtypes=[W.HANDLE,W.DWORD];k.WaitForSingleObject.restype=W.DWORD
    k.ReleaseMutex.argtypes=[W.HANDLE];k.ReleaseMutex.restype=W.BOOL
    k.CloseHandle.argtypes=[W.HANDLE];k.CloseHandle.restype=W.BOOL
    h=m=v=None
    count=bad=skipped=0; last=None; ages=[]; sources=set(); start=time.monotonic()
    try:
        h=k.OpenFileMappingW(4,False,BASE)
        if not h:raise C.WinError(C.get_last_error())
        m=k.OpenMutexW(0x00100001,False,BASE+'_frame')
        if not m:raise C.WinError(C.get_last_error())
        v=k.MapViewOfFile(h,4,0,0,SIZE)
        if not v:raise C.WinError(C.get_last_error())
        start=time.monotonic()
        while time.monotonic()-start<a.seconds:
            r=k.WaitForSingleObject(m,0)
            if r==0x80:k.ReleaseMutex(m)
            if r==0:
                try:b=C.string_at(v,SIZE)
                finally:k.ReleaseMutex(m)
                try:source,seq,ts,sess,raw=decode(b)
                except ValueError:
                    bad+=1;time.sleep(.005);continue
                if (sess,seq)!=last:
                    age=(time.time_ns()-ts)/1e6
                    if not 0<=age<=1000:
                        bad+=1;time.sleep(.005);continue
                    if last and last[0]==sess:skipped+=max(0,seq-last[1]-1)
                    last=(sess,seq);count+=1;ages.append(age);sources.add(source)
                    if count==1:
                        code=struct.unpack_from('<H',raw,2*(60*160+80))[0]
                        print(json.dumps(dict(source=source,session=sess,sequence=seq,center_raw=code,center_candidate_C=code/64-273.15)),flush=True)
            elif r not in (0x80,0x102):raise C.WinError(C.get_last_error())
            time.sleep(.005)
    finally:
        if v:k.UnmapViewOfFile(v)
        if m:k.CloseHandle(m)
        if h:k.CloseHandle(h)
    elapsed=time.monotonic()-start
    print(json.dumps(dict(status='PASS_SHARED_MEMORY_READ' if count>=2 and not bad else 'CHECK_TRANSPORT',frames=count,skipped=skipped,rejected_attempts=bad,fps=count/elapsed,age_ms_mean=sum(ages)/len(ages) if ages else None,age_ms_max=max(ages) if ages else None,sources=sorted(sources))),flush=True)
    if count<2 or bad:raise SystemExit(1)
if __name__=='__main__':main()
