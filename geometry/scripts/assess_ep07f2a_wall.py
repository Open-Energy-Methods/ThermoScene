#!/usr/bin/env python3
"""Conditional west-south wall conduction assessment; measured surface temperatures are inputs."""
import argparse, csv, hashlib, zipfile
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, expm
import assess_ep07f_empirical as f1
import qualify_ep07e3c_full as legacy
check=legacy.check
STATUS='PASS_conditional_wall_assessment_not_building_validation'
REGISTER='46cd5fdd05fe8e23f41d0c0467187578ae64a2f8d94f35d8d3c95b543ab162a9'
CHANNELS=('wall_inner_C','wall_outer_C','wall_layer1_C','wall_inner_HF_W_m2','wall_layer1_HF_W_m2')

class Wall:
    def __init__(self,layers,n,step,interface_layer=2):
        self.n=n;self.step=step;self.R=np.repeat([x['thickness_m']/x['conductivity_W_mK']/n for x in layers],n);self.C=np.repeat([x['thickness_m']*x['density_kg_m3']*x['specific_heat_J_kgK']/n for x in layers],n)
        check(np.all(self.R>0) and np.all(self.C>0),'Invalid wall properties')
        self.k=1/(.5*(self.R[:-1]+self.R[1:]));self.ko=2/self.R[0];self.ki=2/self.R[-1];self.j=interface_layer*n-1;check(0<=self.j<len(self.k),'Interface index')
        K=np.diag(-np.r_[self.ko,self.k]-np.r_[self.k,self.ki])+np.diag(self.k,1)+np.diag(self.k,-1)
        self.K=K;self.B=np.zeros((len(self.C),2));self.B[0,0]=self.ko;self.B[-1,1]=self.ki
        self.sqrtC=np.sqrt(self.C);lam,self.V=eigh(K/self.sqrtC[:,None]/self.sqrtC[None,:]);check(lam.max()<0,'Unstable wall')
        z=lam*step;self.decay=np.exp(z);self.phi=np.expm1(z)/z
        self.center_R=np.cumsum(self.R)-self.R/2
    def steady(self,b):return b[0]+(b[1]-b[0])*self.center_R/self.R.sum()
    def advance(self,t,b):
        ss=self.steady(b);q=self.V.T@(self.sqrtC*(t-ss));end=ss+(self.V@(self.decay*q))/self.sqrtC;mean=ss+(self.V@(self.phi*q))/self.sqrtC
        j=self.j;flux=self.k[j]*(mean[j]-mean[j+1]);iface=mean[j]-flux*self.R[j]/2
        qo=self.ko*(b[0]-mean[0]);qi=self.ki*(mean[-1]-b[1]);res=float(self.C@(end-t)-self.step*(qo-qi))
        return end,np.array([iface,qi,flux,qo]),res

def simulate(rows,layers,n,minutes,initial):
    m=Wall(layers,n,minutes*60);b0=np.array([float(rows[0]['wall_outer_C']),float(rows[0]['wall_inner_C'])]);t=m.steady(b0) if initial=='first_boundary_steady' else np.full(len(m.C),float(initial));y=[];res=[]
    for r in rows:
        b=np.array([float(r['wall_outer_C']),float(r['wall_inner_C'])]);t,v,e=m.advance(t,b);y.append(v);res.append(e)
    y=np.asarray(y);check(np.isfinite(y).all() and max(abs(np.asarray(res)))<1e-4,'Wall conservation gate J/m2');return y,dict(max_interval_energy_residual_J_m2=float(max(abs(np.asarray(res)))),signed_total_energy_residual_J_m2=float(sum(res)))

def score(rows,y,minutes):
    out={}
    for ph in legacy.PHASES:
        ids=[i for i,r in enumerate(rows) if r['phase']==ph and not int(r['outage_review'])];a=y[ids];o=np.array([[float(rows[i][k]) for k in ('wall_layer1_C','wall_inner_HF_W_m2','wall_layer1_HF_W_m2')] for i in ids]);out[ph]=dict(intervals=len(ids),interface_temperature_K=f1.stats(a[:,0],o[:,0]),inner_flux_inward_candidate_W_m2=f1.stats(a[:,1],o[:,1]),inner_flux_opposite_sign_W_m2=f1.stats(-a[:,1],o[:,1]),interface_flux_inward_candidate_W_m2=f1.stats(a[:,2],o[:,2]),interface_flux_opposite_sign_W_m2=f1.stats(-a[:,2],o[:,2]),inner_flux_energy_kWh_m2=dict(predicted_inward=float(a[:,1].sum()*minutes/60000),observed_raw=float(o[:,1].sum()*minutes/60000)),interface_flux_energy_kWh_m2=dict(predicted_inward=float(a[:,2].sum()*minutes/60000),observed_raw=float(o[:,2].sum()*minutes/60000)))
    return out

def self_test():
    layers=[dict(thickness_m=.1,conductivity_W_mK=.5,density_kg_m3=1000,specific_heat_J_kgK=1000)]*3;m=Wall(layers,3,600);b=np.array([10.,30.]);t=m.steady(b);end,v,e=m.advance(t,b);check(np.max(abs(end-t))<1e-12 and abs(v[1]-(10-30)/.6)<1e-10 and abs(v[2]-v[1])<1e-10 and abs(v[0]-(10+20*2/3))<1e-10,'Analytical steady state')
    # Independent augmented matrix exponential computes both state and integral.
    t=np.linspace(12,24,len(m.C));N=len(t);A=np.zeros((2*N+1,2*N+1));A[:N,:N]=m.K/m.C[:,None];A[:N,-1]=m.B@b/m.C;A[N:2*N,:N]=np.eye(N);ref=expm(A*m.step)@np.r_[t,np.zeros(N),1.];end,v,e=m.advance(t,b);avg=ref[N:2*N]/m.step;check(np.max(abs(end-ref[:N]))<1e-10 and abs(v[1]-m.ki*(avg[-1]-b[1]))<1e-9 and abs(e)<1e-6,'Independent exponential transient');print('PASS_F2A_wall_self_tests')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--archive',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    check(a.root is not None and a.archive is not None,'--root and --archive required');r=a.root;prep=r/'prepared';man=legacy.read(prep/'manifest.json');check(man['archive_sha256']==f1.ARCHIVE and legacy.sha(a.archive)==f1.ARCHIVE and man['revision']=='EP07-C parser correction 1','Archive or prepared provenance')
    with zipfile.ZipFile(a.archive) as z:
        names=[n for n in z.namelist() if n.endswith('2013_09_20_Measurement_uncertainty_of_sensors.xlsx')];check(len(names)==1 and hashlib.sha256(z.read(names[0])).hexdigest()==REGISTER,'Sensor register provenance')
    cp=r/'audit/Annex58_EP07B2_constructions.json';c=legacy.read(cp);check(c['source']['archive_sha256']==f1.ARCHIVE and c['status']=='PASS_construction_register_consistency_not_solver_ready','Construction provenance');mesh=r/'replay_full/summary_mesh.json'
    if mesh.exists():check(legacy.read(mesh)['identity']['inputs']['construction']==legacy.sha(cp),'Frozen hourly construction mismatch')
    layers=c['assemblies']['extwall_Ws']['layers'];check([x['name'] for x in layers]==['exterior plaster','EPS','former external plaster','honeycomb brick','interior plaster'],'Unexpected layer ordering')
    reports={};obs_hash={};fields=['interval_end','phase','outage_review','predicted_interface_mean_C','predicted_inner_inward_mean_W_m2','predicted_interface_inward_mean_W_m2','predicted_outer_inward_mean_W_m2',*CHANNELS];dest=r/'wall_conditional';dest.mkdir(exist_ok=True)
    for h in f1.HOUSES:
        reports[h]={}
        for minutes in (60,10):
            rows,oh=f1.read_observations(prep,man,h,minutes);obs_hash[f'{h}_{minutes}min']=oh;check(all(np.isfinite(float(x[k])) for x in rows for k in CHANNELS),'Nonfinite wall observation')
            results={};ys={}
            for label,n,initial in [('n16_steady',16,'first_boundary_steady'),('n32_steady',32,'first_boundary_steady'),('n64_steady',64,'first_boundary_steady'),('n16_init20',16,20),('n16_init25',16,25)]:
                y,e=simulate(rows,layers,n,minutes,initial);ys[label]=y;results[label]=dict(cells_per_layer=n,initialization=initial,conservation=e,metrics=score(rows,y,minutes))
            comps={}
            for label in ('n32_steady','n64_steady','n16_init20','n16_init25'):
                comps[label]={}
                for ph in legacy.PHASES:
                    ids=[i for i,x in enumerate(rows) if x['phase']==ph];d=ys[label][ids]-ys['n16_steady'][ids];comps[label][ph]={'max_abs_delta':np.max(abs(d),axis=0).tolist(),'rms_delta':np.sqrt(np.mean(d*d,axis=0)).tolist()}
            fine=ys['n64_steady']-ys['n32_steady'];y=ys['n16_steady'];path=dest/f'{h}_{minutes}min.csv'
            with path.open('w',newline='',encoding='utf-8') as fp:
                wr=csv.DictWriter(fp,fieldnames=fields,lineterminator='\n');wr.writeheader()
                for row,v in zip(rows,y):wr.writerow({**{k:row[k] for k in ('interval_end','phase','outage_review',*CHANNELS)},**dict(zip(fields[3:7],map(float,v)))})
            reports[h][str(minutes)]=dict(cases=results,sensitivity_vs_n16_steady=comps,mesh32_to64_max_abs_delta=np.max(abs(fine),axis=0).tolist(),mesh32_to64_rms_delta=np.sqrt(np.mean(fine*fine,axis=0)).tolist(),file=path.name,sha256=legacy.sha(path));print(f'{h} {minutes}min:')
            for ph in ('constant_30','ROLBS','free_float_to_logged_end'):
                q=results['n16_steady']['metrics'][ph];print(f"  {ph}: BL1 bias {q['interface_temperature_K']['bias']:+.3f} K, RMSE {q['interface_temperature_K']['RMSE']:.3f} K; inner HF RMSE {q['inner_flux_inward_candidate_W_m2']['RMSE']:.3f} W/m2; BL1 HF provisional RMSE {q['interface_flux_inward_candidate_W_m2']['RMSE']:.3f} W/m2")
            print('  mesh maximum [BL1 K, inner HF, BL1 HF, outer HF W/m2]:',np.max(abs(ys['n32_steady']-y),axis=0).tolist());print('  mesh 32->64 maximum:',np.max(abs(fine),axis=0).tolist())
    report=dict(status=STATUS,archive_sha256=f1.ARCHIVE,sensor_register_sha256=REGISTER,construction_sha256=legacy.sha(cp),prepared_manifest_sha256=legacy.sha(prep/'manifest.json'),script_sha256=legacy.sha(Path(__file__)),observation_sha256=obs_hash,frozen_hourly_construction_crosscheck=mesh.exists(),assembly='extwall_Ws',interface_depth_from_outside_m=.09,outputs_order=['interface_C','inner_inward_W_m2','interface_inward_W_m2','outer_inward_W_m2'],reports=reports,notes=['Measured inner and outer surface interval averages are imposed as piecewise-constant Dirichlet boundaries, not prediction targets. BL1 temperature is an independent conditional target. No building model or physical parameter fitting.','BL1 temperature sensor description southern half, interface between EPS and former exterior plaster. BL1 heat-flux channel name southern but register description northern; IS heat-flux description also contradicts IS label by naming boundary layer. Both heat-flux comparisons are provisional, both sign conventions reported. Inward (outside to room) sign is candidate, not independently documented.','First-boundary steady initialization and 20/25 C uniform alternatives; no measured BL1 temperature used for initialization. No phase resets. Exclude flagged O5 observations from scoring, not from boundary forcing.','Exact linear state and interval-mean solution under piecewise constant measured surface averages; unresolved within-interval forcing and point-to-1D representativeness. No thermal bridges or moisture. No empirical acceptance thresholds. No change to frozen solver.'])
    out=r/'audit/Annex58_EP07F2A_wall_assessment.json';legacy.write(out,report);print(STATUS);print('Saved:',out)
if __name__=='__main__':main()
