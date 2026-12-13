"""EP11A.3 wire protocol: latest frame, one producer, Windows named mutex/mapping."""
import ctypes as C
import mmap
import struct
import time
import zlib
import secrets
import os
from contextlib import contextmanager

WIDTH, HEIGHT = 160, 120
PAYLOAD = WIDTH * HEIGHT * 2
HEADER = struct.Struct('<4sHHHHIIQQQII12s')
SIZE = HEADER.size + PAYLOAD
LIVE, REPLAY, SYNTHETIC = 1, 2, 4
BASE = r'Local\ThermoScene_P1_EP11A3_v1'

def encode(raw, sequence, timestamp_ns, session, source):
    if len(raw) != PAYLOAD or source not in (LIVE, REPLAY, SYNTHETIC) or min(sequence,timestamp_ns,session)<=0:
        raise ValueError('invalid frame')
    return HEADER.pack(b'TSIR',1,64,WIDTH,HEIGHT,source,PAYLOAD,sequence,timestamp_ns,session,zlib.crc32(raw),0,b'\0'*12)+raw

def decode(blob):
    if len(blob)!=SIZE: raise ValueError('frame size')
    magic,ver,hs,w,h,source,n,seq,ts,sess,crc,res,pad=HEADER.unpack_from(blob)
    if (magic,ver,hs,w,h,n)!=(b'TSIR',1,64,WIDTH,HEIGHT,PAYLOAD) or source not in (LIVE,REPLAY,SYNTHETIC) or min(seq,ts,sess)<=0 or res or any(pad):
        raise ValueError('header')
    raw=blob[64:]
    if zlib.crc32(raw)!=crc: raise ValueError('CRC')
    return source,seq,ts,sess,raw

class Writer:
    def __init__(self):
        if os.name!='nt': raise RuntimeError('Named transport is Windows-only')
        from ctypes import wintypes as W
        self.k=C.WinDLL('kernel32',use_last_error=True)
        self.k.CreateMutexW.argtypes=[C.c_void_p,W.BOOL,W.LPCWSTR]; self.k.CreateMutexW.restype=W.HANDLE
        self.k.WaitForSingleObject.argtypes=[W.HANDLE,W.DWORD]; self.k.WaitForSingleObject.restype=W.DWORD
        self.k.ReleaseMutex.argtypes=[W.HANDLE]; self.k.ReleaseMutex.restype=W.BOOL
        self.k.CloseHandle.argtypes=[W.HANDLE]; self.k.CloseHandle.restype=W.BOOL
        self.guard=self.lock=self.mem=None; self.owns=False
        try:
            self.guard=self.k.CreateMutexW(None,False,BASE+'_writer')
            if not self.guard: raise C.WinError(C.get_last_error())
            result=self.k.WaitForSingleObject(self.guard,0)
            if result not in (0,0x80): raise RuntimeError('Another producer is active or mutex unavailable')
            self.owns=True
            self.lock=self.k.CreateMutexW(None,False,BASE+'_frame')
            if not self.lock: raise C.WinError(C.get_last_error())
            self.mem=mmap.mmap(-1,SIZE,tagname=BASE,access=mmap.ACCESS_WRITE)
            with self.held(1000) as ok:
                if not ok: raise RuntimeError('Cannot initialize frame mapping')
                self.mem[:]=bytes(SIZE)
            self.session=secrets.randbits(63) or 1
        except BaseException:
            self.close(); raise
    @contextmanager
    def held(self,ms):
        r=self.k.WaitForSingleObject(self.lock,ms)
        if r==0x102:
            yield False; return
        if r not in (0,0x80): raise C.WinError(C.get_last_error())
        try: yield True
        finally:
            if not self.k.ReleaseMutex(self.lock): raise C.WinError(C.get_last_error())
    def publish(self,raw,seq,ts,source):
        blob=encode(raw,seq,ts,self.session,source)
        with self.held(2) as ok:
            if ok: self.mem[:]=blob
        return blob if ok else None
    def close(self):
        if self.mem is not None:
            self.mem.close(); self.mem=None
        if self.lock: self.k.CloseHandle(self.lock); self.lock=None
        if self.guard:
            if self.owns: self.k.ReleaseMutex(self.guard); self.owns=False
            self.k.CloseHandle(self.guard); self.guard=None
    def __enter__(self): return self
    def __exit__(self,*args): self.close()
