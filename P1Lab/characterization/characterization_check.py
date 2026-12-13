import tempfile,unittest,contextlib,io
from pathlib import Path
import numpy as np
from p1_transport import encode,LIVE,SYNTHETIC,SIZE
from analyze_ep11b import analyze
from summarize_native import summarize
class Tests(unittest.TestCase):
 def test_known_signal(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'data.tsir'; raw=np.full((120,160),18416,dtype='<u2').tobytes();p.write_bytes(b''.join(encode(raw,i+1,10**18+i*10**9,1,SYNTHETIC) for i in range(121)))
   with contextlib.redirect_stdout(io.StringIO()): r=analyze(p,Path(d)/'out',synthetic=True)
   self.assertAlmostEqual(r['last_60s_mean_C'],14.6);self.assertEqual(r['sequence_gaps'],0);self.assertTrue(r['screen_stable_candidate']);self.assertEqual(r['frames'],121);self.assertAlmostEqual(r['last_60s_roi_mean_sd_K'],0)
   with self.assertRaises(ValueError):analyze(p,Path(d)/'live')
 def test_truncation_crc_session(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'data.tsir'; raw=bytes(38400);a=encode(raw,1,100,1,LIVE); b=encode(raw,2,200,2,LIVE)
   for data in [a[:-1],a+ b,a+bytes(b[:-1])+b'X']:
    p.write_bytes(data)
    with self.assertRaises(ValueError):analyze(p,Path(d)/'out')
 def test_log(self):
  line=lambda n:f'P1_NATIVE status=LIVE / UNCORRECTED accepted={n} upload_cleanup={n-1} skipped=4 rejected=0 receive_fps=25.00 upload_cleanup_fps=24.90 age_ms=19.0 seq={n+4}'
  r=summarize(line(100)+'\n'+line(225));self.assertEqual(r['accepted_delta'],125);self.assertEqual(r['skipped_delta'],0)
  with self.assertRaises(ValueError):summarize(line(225)+'\n'+line(100))
if __name__=='__main__':unittest.main()
