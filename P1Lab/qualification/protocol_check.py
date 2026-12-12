"""Portable Python and C++ wire parity test. g++ required for C++ stage."""
import argparse
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'P1Lab'))
from p1_transport import *
RAW=struct.pack('<19200H',*(18000+i%1500 for i in range(19200)))
STAMP=1797069958374094300
class Protocol(unittest.TestCase):
    def test_roundtrip(self):
        for source in (LIVE,REPLAY,SYNTHETIC):
            self.assertEqual(decode(encode(RAW,5,STAMP,12345,source)),(source,5,STAMP,12345,RAW))
    def test_invalid(self):
        good=encode(RAW,5,STAMP,12345,LIVE)
        for offset in (0,4,6,8,10,12,16,44,48,52,64,20000):
            b=bytearray(good);b[offset]^=0xff
            with self.assertRaises(ValueError):decode(b)
        for b in (good[:-1],good+b'\0',bytes(SIZE)):
            with self.assertRaises(ValueError):decode(b)
    def test_encoder(self):
        for args in ((RAW[:-1],5,STAMP,1,LIVE),(RAW,0,STAMP,1,LIVE),(RAW,5,0,1,LIVE),(RAW,5,STAMP,0,LIVE),(RAW,5,STAMP,1,3)):
            with self.assertRaises(ValueError):encode(*args)
    def test_native_parity(self):
        with tempfile.TemporaryDirectory() as d:
            d=Path(d);exe=d/'wirecheck'; inc=ROOT/'unreal/Plugins/ThermoSceneLiveIR/Source/ThermoSceneLiveIR/Private'
            subprocess.run(['g++','-std=c++17','-O2','-Wall','-Wextra','-I',str(inc),str(Path(__file__).with_name('wirecheck.cpp')),'-o',str(exe)],check=True)
            for raw in [RAW]+([EXTRA.read_bytes()] if EXTRA else []):
                values=struct.unpack('<19200H',raw)
                for src in (LIVE,REPLAY,SYNTHETIC):
                    good=encode(raw,5,STAMP,12345,src); path=d/'frame';path.write_bytes(good)
                    decoded=d/"decoded.bin"
                    got=subprocess.check_output([str(exe),str(path),str(decoded)],text=True).split()
                    self.assertEqual(decoded.read_bytes(),raw)
                    self.assertEqual(list(map(int,got[:7])),[src,5,12345,STAMP,min(values),max(values),sum(values)])
                    self.assertAlmostEqual(float(got[7]),min(values)/64-273.15,places=12)
                    self.assertAlmostEqual(float(got[8]),max(values)/64-273.15,places=12)
                    for offset in (0,4,6,8,10,12,16,44,48,52,64,20000):
                        b=bytearray(good);b[offset]^=0xff;path.write_bytes(b)
                        self.assertEqual(subprocess.run([str(exe),str(path)],capture_output=True).returncode,2)
                    path.write_bytes(good[:-1]);self.assertEqual(subprocess.run([str(exe),str(path)],capture_output=True).returncode,2)
    def test_test_pattern(self):
        from p1_shared_live import synthetic_frames
        g=synthetic_frames(.1,25);raw,_=next(g);g.close();self.assertEqual(len(raw),PAYLOAD)
        vals=struct.unpack('<19200H',raw);self.assertGreater(vals[0],vals[-1])
EXTRA=None
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--actual-raw',type=Path);args=p.parse_args();EXTRA=args.actual_raw;unittest.main(argv=[sys.argv[0]],verbosity=2)
