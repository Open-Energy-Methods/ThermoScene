#!/usr/bin/env python3
"""EP07-G2B: wind-dependent exterior sensible convection on G2A; no parameter fit."""
import argparse,csv,math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay
import assess_ep07f_empirical as f1
import assess_ep07f2b_coupled_wall as f2b
import assess_ep07g1_bridges as g1
import assess_ep07g2a_leakage as g2a
check=legacy.check
BASE=g2a.Leakage
ANGLES=g2a.ANGLES
# Emmel et al. (2007), as documented in EnergyPlus Engineering Reference, EmmelVertical.
# Published forced term uses weather-station 10 m wind; no G2A shelter multiplier.
SOURCE='https://bigladdersoftware.com/epx/docs/26-2/engineering-reference/outside-surface-heat-balance.html#emmel'
COEFF=((5.15,.81),(3.34,.84),(4.78,.71),(4.05,.77),(3.54,.76))
VARIANTS={'emmel_natural3':3.,'emmel_natural15':1.5,'emmel_natural45':4.5,'constant12':None}
STATUS='PASS_G2B_convection_sensitivity_scoring_accuracy_not_qualified'

def coefficients(wind,direction,variant):
    check(math.isfinite(wind) and wind>=0 and math.isfinite(direction),'Invalid wind')
    natural=VARIANTS[variant]
    if natural is None:return dict.fromkeys(ANGLES,12.)
    result={}
    for face,az in ANGLES.items():
        theta=abs((direction-az+180)%360-180)
        idx=int(np.searchsorted([22.5,67.5,112.5,157.5],theta,side='left'))
        a,b=COEFF[idx];result[face]=natural+a*wind**b
    return result

class Convection(BASE):
    convection_variant='emmel_natural3'
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.D_original=self.D.copy();self.hext_original=self.hext.copy();self.facade_ids={f:np.array([i for i in self.ext_idx if self.s[i]['boundary']==f],dtype=int) for f in ANGLES}
        check(sum(len(x) for x in self.facade_ids.values())==28,'Exterior surface inventory changed')
    def apply_wind(self,b):
        h=coefficients(b['wind_m_s'],b['wind_direction_deg'],self.convection_variant)
        # Reset from original each interval, including repeated calls and blind switches.
        self.hext[:]=self.hext_original;self.D[:]=self.D_original
        for f,ids in self.facade_ids.items():
            v=self.A[ids]*h[f];self.D[ids,ids]-=v-self.hext_original[ids];self.hext[ids]=v
        return h
    def measured_forcing(self,b,windows):
        self.apply_wind(b)
        return super().measured_forcing(b,windows)

def simulate(g,c,l,data,a,house):
    Convection.convection_variant=a.convection_variant
    prev=g2a.Leakage;g2a.Leakage=Convection
    try:rep=g2a.simulate(g,c,l,data,a,house)
    finally:g2a.Leakage=prev
    p=a.output_dir/rep['file'];rows=f1.csv_rows(p);stats={}
    for row,(r,b,w) in zip(rows,data):
        check(row['interval_end']==r['interval_end'],'Convection export alignment')
        h=coefficients(b['wind_m_s'],b['wind_direction_deg'],a.convection_variant)
        row.update({f'exterior_h_{k}_W_m2K':v for k,v in h.items()})
        ph=stats.setdefault(row['phase'],{k:[] for k in ANGLES})
        for k,v in h.items():ph[k].append(v)
    stats={ph:{k:dict(min=float(min(v)),mean=float(np.mean(v)),max=float(max(v))) for k,v in h.items()} for ph,h in stats.items()}
    with p.open('w',encoding='utf-8',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    rep.update(sha256=legacy.sha(p),convection_variant=a.convection_variant,phase_facade_h_W_m2K=stats)
    return rep

def self_test(g,c,l):
    check(coefficients(0,0,'emmel_natural3')==dict.fromkeys(ANGLES,3.),'Calm limit')
    for ang,(a,b) in zip((0,45,90,135,180),COEFF):check(abs(coefficients(4,ang,'emmel_natural3')['N']-(3+a*4**b))<1e-12,'Correlation bin')
    for ang in (22.5,67.5,112.5,157.5):
        i=(22.5,67.5,112.5,157.5).index(ang);check(abs(coefficients(1,ang,'emmel_natural3')['N']-3-COEFF[i][0])<1e-12,'Bin boundary')
    check(coefficients(3,360,'emmel_natural3')==coefficients(3,0,'emmel_natural3'),'Angle wrapping')
    Convection.config=BASE.config=g2a.register(g,'N2','wind_stack');m=Convection(g,c,l,2,False);base=BASE(g,c,l,2,False)
    T=np.full(len(m.C),293.15);T[:7]=np.linspace(301.8,302.8,7);y=np.r_[T,np.zeros(25)];b=dict(outside=280.,cellar=285.,attic=287.,raw=290.,supply=120.,exhaust=120.,wind_m_s=4.,wind_direction_deg=270.,duct='physical',setpoint=303.15,kp=1000.,cap=2000.,power=np.zeros(7));f=m.forcing(g1.replay_boundary());N=len(m.C)
    Convection.convection_variant='constant12';m.apply_wind(b);check(np.array_equal(m.D,base.D) and np.array_equal(m.hext,base.hext),'Constant control matrices');check(np.max(abs(m.rhs_probe(0,y,b,f)-base.rhs_probe(0,y,b,f)))<1e-12,'Constant control RHS')
    Convection.convection_variant='emmel_natural3';m.apply_wind(b);D=m.D.copy();m.apply_wind(b);check(np.array_equal(D,m.D),'Non-idempotent h update');check(np.array_equal(m.ext_eps,base.ext_eps) and np.array_equal(m.L,base.L),'Radiation changed');check(np.max(abs(m.rhs_probe(0,y,b,f)-base.rhs_probe(0,y,b,f)))>1e-7,'Convection inactive')
    r=m.rhs_probe(0,y,b,f);energy=abs(float(m.C@r[:N]-3.6e6*r[N:N+5].sum()));check(energy<1e-5,'Energy closure');v=np.zeros_like(y);v[:7]=np.linspace(-.8,.7,7);v[m.wallcells]=np.linspace(-.3,.3,m.wallcells.stop-m.wallcells.start);eps=1e-4;J=m.jac_probe(0,y,b,f);fd=(m.rhs_probe(0,y+eps*v,b,f)-m.rhs_probe(0,y-eps*v,b,f))/(2*eps);err=float(max(abs(J@v-fd)));check(err<1e-5,'Convection Jacobian')
    print('PASS_G2B_correlation_matrix_and_coupling_self_tests',flush=True);return dict(instant_energy_residual_W=energy,directional_J_error=err,exterior_surface_count=sum(map(len,m.facade_ids.values())))

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',required=True,type=Path);p.add_argument('--archive',required=True,type=Path);p.add_argument('--variant',choices=VARIANTS,default='emmel_natural3');a=p.parse_args();r=a.root;check(legacy.sha(a.archive)==f1.ARCHIVE,'Source archive mismatch')
    o=SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')},leakage_variant='wind_stack',convection_variant=a.variant);g,c,l=map(legacy.read,(o.geometry,o.construction,o.longwave/'manifest.json'));oldid=legacy.identities(o);cfg=legacy.CASES['hourly_n16'];test=self_test(g,c,l);hours=888;dest=r/'convection_g2b';dest.mkdir(exist_ok=True);o.output_dir=dest
    prior=legacy.read(r/'audit/Annex58_EP07G2A_wind_stack.json');check(prior['hours']==hours and prior['status']==g2a.STATUS,'G2A full result required');pid=prior['identity'];check(all(pid[k]==oldid[k] for k in ('inputs','consumed_tables','environment')) and all(pid['scripts'].get(k)==v for k,v in oldid['scripts'].items()),'G2A lineage mismatch');check(all(legacy.sha(Path(__file__).with_name(k))==v for k,v in pid['scripts'].items()),'G2A script mismatch');check(prior['registers']=={h:g2a.register(g,h,'wind_stack') for h in f1.HOUSES},'Leakage register mismatch');newid={**pid,'scripts':{**pid['scripts'],Path(__file__).name:legacy.sha(Path(__file__))},'integration':'G2B_interval_facade_h_v1','convection_variant':a.variant,'correlation_source':SOURCE};preds={};bases={};reports={};comparison={};g2hash={}
    for h in f1.HOUSES:
        bm,br=legacy.read_case(r/'leakage_g2a'/'hourly_n16_wind_stack'/h,pid,cfg,h,hours);check(bm['report']==prior['reports'][h],'G2A report mismatch');orig=replay.simulate;replay.simulate=simulate
        try:nm,nr=legacy.run_case(o,newid,'hourly_n16_'+a.variant,cfg,h,hours)
        finally:replay.simulate=orig
        reports[h]=nm['report'];check(reports[h]['convection_variant']==a.variant and reports[h]['max_wall_residual_J_m2']<.02 and reports[h]['solver_max_mass_residual_m3_h']<1e-6,'G2B integrity');preds[h]=nr;bases[h]=br;g2hash[h]=bm['report']['sha256'];comparison[h]=legacy.compare(br,nr,60,60)
        if a.variant=='constant12':check(legacy.gate(comparison[h],'tight'),'Constant control mismatch')
        else:check(comparison[h]['all']['surface_endpoint_max_K']>1e-3,'Convection inactive')
        print(h,'phase facade h W/m2K:',reports[h]['phase_facade_h_W_m2K'],flush=True)
    man=legacy.read(o.prepared/'manifest.json');scores={};obs={};obsh={}
    for h in f1.HOUSES:
        ob,obsh[h]=f1.read_observations(o.prepared,man,h,60);check(prior['observation_sha256'][h]==obsh[h],'Observation provenance');obs[h]=ob[:hours];scores[h]=dict(G2A=f1.score(bases[h],obs[h],60,h),G2B=f1.score(preds[h],obs[h],60,h),wall_G2A=f2b.score(bases[h],obs[h],h,60),wall_G2B=f2b.score(preds[h],obs[h],h,60))
        for ph,s in scores[h]['G2B'].items():
            bs=scores[h]['G2A'][ph];print(f"{h} {ph}: all-room RMSE {bs['temperature_K_equal_room_weight']['RMSE']:.3f} -> {s['temperature_K_equal_room_weight']['RMSE']:.3f} K; living RMSE {bs['per_room_K']['living']['RMSE']:.3f} -> {s['per_room_K']['living']['RMSE']:.3f} K; heater {s['heating']['predicted_kWh']:.3f}/{s['heating']['observed_kWh']:.3f} kWh");print('  Wall RMSE (outer, inner, BL1):',[(round(scores[h]['wall_G2A'][ph]['metrics'][k]['RMSE'],3),round(scores[h]['wall_G2B'][ph]['metrics'][k]['RMSE'],3)) for k in f2b.KEYS[:3]])
    result=dict(status=STATUS,hours=hours,variant=a.variant,identity=newid,self_tests=test,G2A_sha256=g2hash,observation_sha256=obsh,reports=reports,comparisons=comparison,scores=scores,paired=dict(G2A=f1.paired(bases,obs,60),G2B=f1.paired(preds,obs,60)),notes=['Emmel forced coefficient plus assumed constant natural component, not complete EnergyPlus algorithm.','Same facade coefficient applied to all outdoor vertical surfaces; radiation remains explicit. No local roughness or rain model. Attic/cellar and indoor coefficients unchanged.','Weather station wind used without the G2A leakage shelter multiplier.','Hourly forcing held constant within interval. New configuration not independently mesh-qualified; no fitting or empirical acceptance gate.'])
    path=r/'audit'/f'Annex58_EP07G2B_{a.variant}.json';legacy.write(path,result);print(STATUS);print('Saved:',path)
if __name__=='__main__':main()
