"""Offline characterization of EP11A3 TSIR records; no calibration inferred."""
import argparse, csv, hashlib, json, math
from pathlib import Path
import numpy as np
from p1_transport import SIZE, WIDTH, HEIGHT, LIVE, SYNTHETIC, decode, encode


def analyze(path, out, roi=(60,40,40,40), synthetic=False):
    x,y,w,h=roi
    if not (x>=0 and y>=0 and w>=1 and h>=1 and x+w<=WIDTH and y+h<=HEIGHT):
        raise ValueError('ROI outside detector')
    size=path.stat().st_size
    if size==0 or size%SIZE: raise ValueError('empty or truncated recording')
    n=0; gaps=0; first=last=seq0=seqprev=session=None; sha=hashlib.sha256(); rows=[]; means=[]; times=[]; temporal=[]; pixel_sum=None; pixel_sq=None; pix_n=0; jumps=[]; prev=None
    # Per-frame scalar records only; per-pixel moments use bounded arrays.
    with path.open('rb') as f:
        while (blob:=f.read(SIZE)):
            sha.update(blob)
            src,seq,ts,sess,raw=decode(blob)
            if src!=(SYNTHETIC if synthetic else LIVE): raise ValueError('unexpected source; live data required by default')
            if n==0: first=ts; seq0=seq; session=sess
            else:
                if sess!=session or seq<=seqprev or ts<=last: raise ValueError('session change, repeated sequence or nonmonotonic host timestamp')
                gaps+=seq-seqprev-1
            t=(ts-first)*1e-9
            a=np.frombuffer(raw,dtype='<u2').reshape(HEIGHT,WIDTH)[y:y+h,x:x+w].astype(np.float64)/64-273.15
            m=float(a.mean()); s=float(a.std()); means.append(m);times.append(t);temporal.append(s)
            if prev is not None and abs(m-prev)>=0.25: jumps.append({'time_s':t,'delta_K':m-prev,'sequence':seq})
            prev=m
            # Last 60 s computed in second pass for exact window, avoiding startup bias.
            n+=1; last=ts;seqprev=seq
    if n<2: raise ValueError('need at least two frames')
    t=np.asarray(times); m=np.asarray(means); s=np.asarray(temporal); duration=float(t[-1]); tail=t>=max(0,duration-60)
    with path.open('rb') as f:
        for i in range(n):
            blob=f.read(SIZE)
            if not tail[i]: continue
            _,_,_,_,raw=decode(blob)
            a=np.frombuffer(raw,dtype='<u2').reshape(HEIGHT,WIDTH)[y:y+h,x:x+w].astype(np.float64)/64-273.15
            if pixel_sum is None: pixel_sum=np.zeros_like(a);pixel_sq=np.zeros_like(a)
            pixel_sum+=a;pixel_sq+=a*a;pix_n+=1
    block=np.floor(t).astype(int)
    for k in np.unique(block):
        mask=block==k; v=m[mask]; rows.append([int(k),int(mask.sum()),float(v.mean()),float(v.std(ddof=1)) if len(v)>1 else None,float(s[mask].mean()),float(v.min()),float(v.max())])
    tt=t[tail]; mm=m[tail]; slope=float(np.polyfit(tt-tt[0],mm,1)[0]*60) if len(tt)>1 else None
    # Difference between two nonoverlapping 30 s windows at end (if both available).
    a=(t>=duration-60)&(t<duration-30); b=t>=duration-30
    delta=float(m[b].mean()-m[a].mean()) if duration>=60 and a.any() and b.any() else None
    pix_sd=np.sqrt(np.maximum(0,(pixel_sq-pixel_sum**2/pix_n)/max(1,pix_n-1)))
    report=dict(status='SYNTHETIC_ANALYZER_TEST_NOT_MEASUREMENT' if synthetic else 'COMPLETE_LIVE_CHARACTERIZATION_NOT_CALIBRATION',source='synthetic' if synthetic else 'P1_USB_LIVE',sha256=sha.hexdigest(),bytes=size,session=session,frames=n,sequence_first=seq0,sequence_last=seqprev,sequence_gaps=gaps,span_s=duration,recorded_fps=(n-1)/duration,roi_xywh=list(roi),candidate_conversion='raw/64 - 273.15',first_10s_mean_C=float(m[t<10].mean()),last_60s_mean_C=float(mm.mean()),last_60s_roi_mean_sd_K=float(mm.std(ddof=1)) if len(mm)>1 else None,last_60s_roi_mean_range_K=float(np.ptp(mm)),last_60s_mean_spatial_sd_K=float(s[tail].mean()),last_60s_median_pixel_temporal_sd_K=float(np.median(pix_sd)) if pix_n>1 else None,last_60s_slope_K_per_min=slope,last_two_30s_mean_difference_K=delta,roi_mean_jump_threshold_K=0.25,roi_mean_jumps_count=len(jumps),roi_mean_jumps_first_100=jumps[:100],screen_stable_candidate=(abs(slope)<=0.05 and abs(delta)<=0.10) if slope is not None and delta is not None else None,notes=['Stability screen is analyst-selected, not manufacturer specification.','Pixel temporal SD includes target drift, camera drift and noise; not NETD.','No independent reference; no absolute accuracy or calibration established.','Host timestamp span is not optical latency.'])
    out.mkdir(parents=True,exist_ok=False)
    with (out/'roi_1s.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.writer(f);wr.writerow(['elapsed_second','frames','mean_candidate_C','roi_mean_temporal_sd_K','mean_spatial_sd_K','min_roi_mean_C','max_roi_mean_C']);wr.writerows(rows)
    (out/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k!='roi_mean_jumps_first_100'},indent=2,allow_nan=False))
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('record',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--roi',nargs=4,type=int,default=[60,40,40,40]);p.add_argument('--synthetic-test',action='store_true'); a=p.parse_args();analyze(a.record,a.out,a.roi,a.synthetic_test)
