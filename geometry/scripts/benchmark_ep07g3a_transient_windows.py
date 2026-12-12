#!/usr/bin/env python3
"""EP07-G3A: isolated transient window components under measured weather; not coupled validation."""
import argparse,csv,datetime as dt,json,math,hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from assess_ep07g2b_convection import coefficients
SIGMA=5.670374419e-8
TREF=293.15
INDOOR=298.15
ARCHIVE='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
STATUS='PASS_G3A_transient_window_component_diagnostic_not_coupled_validation'
START=dt.datetime.fromisoformat('2013-08-21T00:00:00+01:00')
PHASES=[('initialization',48),('constant_30',168),('ROLBS',360),('reinitialization',144),('free_float_to_logged_end',168)]
def check(ok,msg):
    if not ok: raise ValueError(msg)
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p,h):
    check(sha(p)==h,'Checksum mismatch '+str(p))
    with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def num(r,k):
    x=float(r[k]);check(math.isfinite(x),'Nonfinite '+k);return x

def system(rmid,closed,hout,tout,lw,sw,eps,cap,indoor=INDOOR,hcav=5.):
    # Per square metre; indices: outdoor-side pane/frame, indoor-side pane/frame, blind.
    # When stowed, blind isolated with retained state; no hidden thermal reset.
    ids=np.array([0,1,2] if closed else [0,1]);n=len(ids);K=np.zeros((n,n));s=np.asarray(sw,dtype=float)[ids].copy()
    def link(i,j,g):K[i,i]-=g;K[j,j]-=g;K[i,j]+=g;K[j,i]+=g
    link(0,1,1/rmid)
    if closed:link(0,2,hcav)
    ext=2 if closed else 0;eo=.9 if closed else eps;ei=eps
    hr_o=4*eo*SIGMA*TREF**3;hr_i=4*ei*SIGMA*TREF**3
    # Linearized emitted longwave; incoming irradiance retained explicitly.
    qout=hout*tout+eo*(lw-SIGMA*TREF**4)+hr_o*TREF
    qin=3*indoor+ei*SIGMA*(indoor**4-TREF**4)+hr_i*TREF
    K[ext,ext]-=hout+hr_o;K[1,1]-=3+hr_i;s[ext]+=qout;s[1]+=qin
    return ids,K,s,np.asarray(cap)[ids],ext,qout,qin,hout+hr_o,3+hr_i

def advance(T,dt_s,sys):
    ids,K,s,C,ext,qo,qi,ho,hi=sys;old=T[ids];ss=np.linalg.solve(-K,s)
    # Symmetric similarity transform of C^-1 K. All active modes are decaying.
    root=np.sqrt(C);lam,V=np.linalg.eigh(K/root[:,None]/root[None,:]);check(max(lam)<0,'Unstable active system')
    z=V.T@(root*(old-ss));x=lam*dt_s;end=ss+(V@(np.exp(x)*z))/root;mean=ss+(V@((np.expm1(x)/x)*z))/root
    Tout=T.copy();Tout[ids]=end;M=T.copy();M[ids]=mean
    qext=qo-ho*mean[ext];qroom=hi*mean[1]-qi
    # Active solar input reconstructed by removing exterior/interior boundary source.
    solars=float(s.sum()-qo-qi);res=float(C@(end-old)-dt_s*(qext+solars-qroom))
    check(abs(res)<1e-5 and np.all(np.isfinite(Tout)) and min(Tout)>200 and max(Tout)<450,'Component conservation or temperature range')
    return Tout,M,ss,qext,qroom,res

def fixture():
    cap=[7500.,7500.,2700.];r=1/1.1-.04-.13
    for closed in (False,True):
        sy=system(r,closed,12.,TREF,SIGMA*TREF**4,[0,0,0],.837,cap,indoor=TREF);a=advance(np.full(3,TREF),600,sy);check(max(abs(a[0]-TREF))<1e-10,'Isothermal test')
        sy=system(r,closed,12.,283.15,340.,[0,0,250] if closed else [120,100,0],.837,cap);a=advance(np.array([290.,300.,295.]),600,sy);ids,K,s,C,*_=sy
        # Independent augmented matrix exponential for endpoint and integrated state.
        n=len(ids);A=np.zeros((2*n+1,2*n+1));A[:n,:n]=K/C[:,None];A[:n,-1]=s/C;A[n:2*n,:n]=np.eye(n);z=np.r_[np.array([290.,300.,295.])[ids],np.zeros(n),1.];ref=expm(A*600)@z
        check(max(abs(ref[:n]-a[0][ids]))<1e-9 and max(abs(ref[n:2*n]/600-a[1][ids]))<1e-9,'Independent matrix exponential')
        ss=a[2];check(max(abs(K@ss+s))<1e-9,'Steady state')
        # Half-step composition; average integral consistent.
        h1=advance(np.array([290.,300.,295.]),300,sy);h2=advance(h1[0],300,sy);check(max(abs(h2[0]-a[0]))<1e-9 and max(abs((h1[1]+h2[1])/2-a[1]))<1e-9,'Time composition')
    # Dark resistance retains reference U under reference *combined* films.
    check(abs(1/(.04+r+.13)-1.1)<1e-12,'Reference U')
    # Stowed blind state remains unchanged; redeploy uses retained temperature.
    a=advance(np.array([290.,300.,310.]),600,system(r,False,12.,283.15,340.,[100,80,0],.837,cap));check(a[0][2]==310.,'Stowed state changed')
    b=advance(a[0],600,system(r,True,12.,283.15,340.,[0,0,250],.837,cap));check(abs(b[0][2]-310)>1e-3,'Blind inactive')
    # Independent nonlinear radiation comparison for selected strong forcing; diagnostic only.
    out=[]
    for capacity in (5000.,15000.,30000.):
        C=[capacity/2,capacity/2,2700.];T=np.array([293.15]*3);sy=system(1/.999999-.17,False,12.,288.59,350.6,[533.38,0,0],.9,C);a=advance(T,600,sy);ids,K,s,cc,ext,qo,qi,ho,hi=sy
        def rhs(t,z):
            q=K@z+s
            for i,eps in ((0,.9),(1,.9)):
                q[i]+=eps*SIGMA*(TREF**4+4*TREF**3*(z[i]-TREF)-z[i]**4)
            return q/cc
        z=solve_ivp(rhs,(0,600),T[ids],method='Radau',rtol=1e-10,atol=1e-10);check(z.success,'Nonlinear fixture');out.append(dict(frame_capacity_J_m2K=capacity,dynamic_exposed_C=float(a[0][0]-273.15),massless_exposed_C=float(a[2][0]-273.15),nonlinear_exposed_C=float(z.y[0,-1]-273.15)))
    print('PASS_G3A_transient_component_self_tests',flush=True);return out

def run(root,output):
    cpath=root/'audit/Annex58_EP07B2_constructions.json';c=read(cpath);p=read(root/'prepared/manifest.json');l=read(root/'longwave/manifest.json');g=read(root/'glazing/manifest.json');s=read(root/'solar/manifest.json')
    check(c['source']['archive_sha256']==ARCHIVE and g['construction_sha256']==sha(cpath) and g['solar_manifest_sha256']==sha(root/'solar/manifest.json') and s['EP07C_manifest_sha256']==l['prepared_manifest_sha256']==sha(root/'prepared/manifest.json'),'Input provenance')
    wins=c['windows']['assemblies'];layers=c['windows']['glazing_layers'];pane=[x['thickness_m']*x['density_kg_m3']*x['specific_heat_J_kgK'] for x in (layers[0],layers[-1])];check(len(wins)==7 and pane==[7500.,7500.],'Window register changed');output.mkdir(parents=True,exist_ok=True)
    report=dict(status=STATUS,assumptions=dict(indoor_air_and_radiant_C=25.,pane_capacity_J_m2K=pane,frame_total_capacity_J_m2K=15000.,blind_capacity_J_m2K=2700.,blind_gap_W_m2K=5.,radiation_linearization_C=20.,initial_C=20.,frame_open_absorptance=.6,frame_closed_absorptance=.32,convection='G2B emmel_natural3'),self_tests=fixture(),input_hashes={str(x.relative_to(root)):sha(x) for x in [cpath,*[root/k/'manifest.json' for k in ('prepared','solar','longwave','glazing')]]},script_sha256=sha(Path(__file__)),resolutions={},notes=['Isolated, prescribed indoor air and radiant temperature, no room predictions or measured indoor temperature used.','Pane and frame nodes are lumped exposed-temperature proxies; reference effective core U includes edge once. No separate gas-gap radiation/convection, pane gradients, measured frame/blind masses, spectral emissivity or cavity airflow.','Closed blind separate for glass/frame area; stored blind insulated when retracted, no reset, no housing heat exchange.','Linearized emitted LW about 20 C; exact integration applies to affine model, not nonlinear radiation.','No SHGC addition; transmitted solar reported separately and not imposed on prescribed room. No empirical window-temperature targets.'])
    endpoints={}
    for m in (60,10):
        wname=f'weather_{m}min.csv';lname=f'exterior_longwave_{m}min.csv';gname=f'glazing_{m}min.csv';weather=rows(root/'prepared'/wname,p['files'][wname]['sha256']);lw=rows(root/'longwave'/lname,l['resolutions'][str(m)]['sha256']);opt=rows(root/'glazing'/gname,g['resolutions'][str(m)]['file_sha256']);check(len(weather)==len(lw)==984*60//m and len(opt)==14*len(weather),'Grid count')
        groups={};
        for q in opt:groups.setdefault((q['house'],q['interval_end']),[]).append(q)
        stats={};T={};res=0.;ends={};outpath=output/f'windows_{m}min.csv';step=m*60;phases=[p for p,h in PHASES for _ in range(h*60//m)]
        with outpath.open('w',encoding='utf-8',newline='') as fp:
            writer=None
            for i,(w,v) in enumerate(zip(weather[:len(phases)],lw)):
                end=(START+dt.timedelta(minutes=(i+1)*m)).isoformat();check(w['interval_end']==v['interval_end']==end and w['phase']==v['phase']==phases[i],'Weather grid');h=coefficients(num(w,'wind_m_s'),num(w,'wind_direction_deg'),'emmel_natural3');to=num(w,'ambient_C')+273.15
                for house in ('N2','O5'):
                    ww=groups[house,end];check(len(ww)==7,'Window count')
                    for j,(win,q) in enumerate(zip(wins,ww),1):
                        face=win['facade'];closed=face=='S' and (house=='N2' or phases[i] in ('initialization','reinitialization'));check(int(q['window_id'])==j and q['room']==win['room'] and q['facade']==face and bool(int(q['closed_blind']))==closed and q['phase']==phases[i],'Optics map');ag=win['glass_area_m2'];af=win['frame_area_m2'];check(abs(num(q,'glass_area_m2')-ag)<1e-9,'Glass area');irr=max(0.,num(w,'vertical_'+face.lower()+'_W_m2'));L=num(v,'west_measured_W_m2' if face=='W' else 'vertical_ambient_proxy_W_m2')
                        check(abs(num(q,'incident_W')-sum(num(q,k+'_W') for k in ('transmitted','glass_reflected','outer_absorbed','inner_absorbed','blind_absorbed','blind_reflected','table_residual')))<1e-7,'Optical closure')
                        for part,area,U,eps,cap,sw in [('glass',ag,(win['components']['glass_W_K']+win['components']['edge_W_K'])/ag,.837,[*pane,2700.],[num(q,k+'_W')/ag for k in ('outer_absorbed','inner_absorbed','blind_absorbed')]),('frame',af,c['windows']['frame_U_W_m2K'],.9,[7500.,7500.,2700.],[0.,0.,.32*irr] if closed else [.6*irr,0.,0.])]:
                            key=(house,j,part);sy=system(1/U-.17,closed,h[face],to,L,sw,eps,cap);old=T.get(key,np.full(3,293.15));z,mean,ss,qe,qr,e=advance(old,step,sy);T[key]=z;res=max(res,abs(e));ex=sy[4];sd=float(ss[ex]);d=float(z[ex]-sd);group=stats.setdefault(house+'/'+part,dict(n=0,sumsq=0.,max_abs_dynamic_minus_massless_K=0.,max_event=None,min_exposed_C=1e9,max_exposed_C=-1e9,room_heat_kWh=0.,absorbed_kWh=0.));group['n']+=1;group['sumsq']+=d*d;group['min_exposed_C']=min(group['min_exposed_C'],float(z[ex]-273.15));group['max_exposed_C']=max(group['max_exposed_C'],float(z[ex]-273.15));group['room_heat_kWh']+=qr*area*step/3.6e6;group['absorbed_kWh']+=sum(sw)*area*step/3.6e6
                            if abs(d)>group['max_abs_dynamic_minus_massless_K']:group['max_abs_dynamic_minus_massless_K']=abs(d);group['max_event']=dict(window=j,face=face,interval_end=end,closed=closed,exposed_dynamic_C=float(z[ex]-273.15),exposed_massless_C=sd-273.15,irradiance_W_m2=irr)
                            rec=dict(house=house,window_id=j,room=win['room'],face=face,part=part,area_m2=area,closed=int(closed),interval_end=end,phase=phases[i],exposed_end_C=float(z[ex]-273.15),exposed_mean_C=float(mean[ex]-273.15),massless_exposed_C=sd-273.15,outer_pane_or_frame_end_C=float(z[0]-273.15),inner_pane_or_frame_end_C=float(z[1]-273.15),blind_end_C=float(z[2]-273.15) if closed else '',room_heat_W=qr*area,outdoor_heat_into_W=qe*area,absorbed_W=sum(sw)*area,transmitted_W=num(q,'transmitted_W') if part=='glass' else 0.,storage_change_J=float(np.asarray(cap)@(z-old))*area,energy_residual_J_m2=e)
                            if writer is None:writer=csv.DictWriter(fp,fieldnames=list(rec),lineterminator='\n');writer.writeheader()
                            writer.writerow(rec)
                            if (i+1)*m%60==0:ends[key,end]=(float(z[ex]),sd,closed)
        for group in stats.values():group['rms_dynamic_minus_massless_K']=math.sqrt(group.pop('sumsq')/group['n'])
        report['resolutions'][str(m)]=dict(intervals=len(phases),component_intervals=len(phases)*28,max_energy_residual_J_m2=res,groups=stats,sha256=sha(outpath));endpoints[m]=ends
        print(m,'min:',len(phases)*28,'component intervals; conservation',res,flush=True)
    comp={}
    check(endpoints[60].keys()==endpoints[10].keys(),'Endpoint grid mismatch')
    for (key,t),a in endpoints[60].items():
        b=endpoints[10][key,t];check(a[2]==b[2],'Blind endpoint mismatch');h,j,part=key;d=b[0]-a[0];dm=b[1]-a[1];r=comp.setdefault(h+'/'+part,dict(n=0,dynamic_sq=0.,massless_sq=0.,dynamic_max_K=0.,massless_max_K=0.,dynamic_worst=None));r['n']+=1;r['dynamic_sq']+=d*d;r['massless_sq']+=dm*dm;r['massless_max_K']=max(r['massless_max_K'],abs(dm))
        if abs(d)>r['dynamic_max_K']:r['dynamic_max_K']=abs(d);r['dynamic_worst']=dict(window=j,interval_end=t,hourly_C=a[0]-273.15,native_C=b[0]-273.15)
    for k,r in comp.items():r['dynamic_rms_K']=math.sqrt(r.pop('dynamic_sq')/r['n']);r['massless_rms_K']=math.sqrt(r.pop('massless_sq')/r['n']);print(k,'hourly/native max K massless -> dynamic:',r['massless_max_K'],'->',r['dynamic_max_K'],'RMS:',r['massless_rms_K'],'->',r['dynamic_rms_K'])
    report['hourly_native_endpoint_comparison']=comp;path=root/'audit/Annex58_EP07G3A_transient_windows.json';path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(STATUS);print('Saved:',path);return report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:fixture();return
    check(a.root is not None,'--root required');run(a.root,a.root/'windows_g3a')
if __name__=='__main__':main()
