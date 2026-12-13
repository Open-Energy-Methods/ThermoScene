"""Summarize a manually isolated stable interval from native diagnostic lines."""
import argparse,json,re,statistics
from pathlib import Path
P=re.compile(r'P1_NATIVE status=(.*?) accepted=(\d+) upload_cleanup=(\d+) skipped=(\d+) rejected=(\d+) receive_fps=([\d.]+) upload_cleanup_fps=([\d.]+) age_ms=(-?[\d.]+) seq=(\d+)')
def summarize(text):
    rows=[(m[0],*[int(v) for v in m[1:5]],*[float(v) for v in m[5:8]],int(m[8])) for m in P.findall(text)]
    if len(rows)<2: raise ValueError('Need at least two periodic P1_NATIVE lines')
    if any('LIVE / UNCORRECTED'!=r[0] for r in rows): raise ValueError('Select live-only interval')
    if any(any(b[i]<a[i] for i in [1,2,3,4,8]) for a,b in zip(rows,rows[1:])): raise ValueError('Counter reset; isolate one session')
    a,b=rows[0],rows[-1];delta=[b[i]-a[i] for i in range(1,5)]
    return dict(status='COMPLETE_NATIVE_LOG_SCREEN_NOT_PRESENTATION_BENCHMARK',samples=len(rows),accepted_delta=delta[0],upload_cleanup_delta=delta[1],skipped_delta=delta[2],rejected_delta=delta[3],receive_fps_sample_median=statistics.median(r[5] for r in rows),upload_cleanup_fps_sample_median=statistics.median(r[6] for r in rows),upload_cleanup_fps_sample_min=min(r[6] for r in rows),host_age_ms_sample_max=max(r[7] for r in rows),notes='Periodic rate samples, not time-weighted; no inferred exact interval duration. No optical latency or presented FPS measurement.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('log',type=Path);a=p.parse_args();print(json.dumps(summarize(a.log.read_text(encoding='utf-8-sig',errors='replace')),indent=2))
