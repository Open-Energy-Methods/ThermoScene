#!/usr/bin/env python3
"""EP07-G1: source-supported, additive junction conductance sensitivity, not calibration."""
import argparse,csv,math,hashlib,zipfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import sparse
import qualify_ep07e3c_full as legacy
import replay_ep07e3b_experiment as replay
import assess_ep07f_empirical as f1
import assess_ep07f2b_coupled_wall as f2b

check=legacy.check
BASE=f2b.Probe
ROOMS=tuple(replay.ROOMS)
BOUND=('outside','cellar','attic')
VARIANTS=('mapped','spec_full','ods_net','columns','ext_outdoor','ext_adjacent')

def register(g,c,variant):
    check(variant in VARIANTS,'Unknown bridge variant')
    tb=c['thermal_bridges']; rows=[]
    def add(category,room,bound,H,source,**extra):
        check(room in ROOMS and bound in BOUND and math.isfinite(H) and H>=0,'Invalid bridge link')
        rows.append(dict(category=category,room=room,boundary=bound,H_W_K=float(H),source=source,**extra))
    internal=tb['internal']; fp=internal['floor_psi_ODS' if variant=='ods_net' else 'floor_psi_spec']; cp=internal['ceiling_psi_spec']; full=variant=='spec_full'
    for p in g['partitions']:
        thick=p['candidate_construction']=='intwall_1'; check(thick or p['candidate_construction']=='int_wall_2','Partition construction');i=0 if thick else 1
        L=p['clear_overlap_length_m']; cut=p['nominal_plan_opening_m2']/1.95 if p['opening_kind']!='none' and not full else 0.; floor=L-cut;check(floor>0,'Invalid door deduction')
        for room in p['rooms']:
            for category,bound,psi,length,source in [('partition_floor','cellar',fp[i],floor,'ODS floor' if variant=='ods_net' else 'v6 Table 4b'),('partition_ceiling','attic',cp[i],L,'v6 Table 4c')]:
                add(category,room,bound,.5*psi*length,source,partition=p['rooms'],length_m=length,psi_W_mK=psi,share=.5)
    w=tb['window'];check(len(g['windows'])==7,'Window inventory')
    for j,x in enumerate(g['windows'],1):
        for name,length in [('sill',x['width_m']),('lintel',x['width_m']),('reveal',2*x['height_without_housing_m'])]:
            psi=w[name+'_psi'];add('window_'+name,x['room'],'outside',psi*length,'v6 sec 3.7, analogous DIN window installation values',window_id=j,length_m=length,psi_W_mK=psi)
    # Column position allocation is intentionally excluded from the mapped case.
    if variant=='columns':
        area=sum(r['area_m2'] for r in g['rooms'].values());col=tb['columns']
        for room,r in g['rooms'].items():
            for cat,bound,k in [('column_floor','cellar','floor_sum_W_K'),('column_ceiling','attic','ceiling_sum_W_K')]:
                add(cat,room,bound,col[k]*r['area_m2']/area,'v6 Table 4d; hypothetical room area share',share=r['area_m2']/area)
    # Reference-state-equivalent scenarios, NOT an identified multi-boundary matrix.
    # No west or mixed corners; clear room face lengths only; no gap extrapolation.
    extref=[]
    for f in g['external_faces']:
        if f['facade']=='W':continue
        case=tb['external_cases'][1 if f['facade']=='E' else 0]; L=f['length_m']
        for cat,bound,k in [('external_floor','cellar','floor_psi'),('external_ceiling','attic','ceiling_psi')]:
            psi=case[k];H=psi*L;extref.append(dict(category=cat,room=f['room'],facade=f['facade'],length_m=L,psi_W_mK=psi,reference_extra_W=20*H))
            if variant in ('ext_outdoor','ext_adjacent'):
                add(cat,f['room'],'outside' if variant=='ext_outdoor' else bound,H if variant=='ext_outdoor' else 2*H,'ODS reference delta 20 K; assumed all excess to one boundary',facade=f['facade'],length_m=L,psi_W_mK=psi)
    mat=np.zeros((7,3));tot={}
    for r in rows:
        H=r['H_W_K'];mat[ROOMS.index(r['room']),BOUND.index(r['boundary'])]+=H;tot[r['category']]=tot.get(r['category'],0.)+H
    check(np.all(mat>=0) and abs(mat.sum()-sum(tot.values()))<1e-10,'Bridge register closure')
    check(abs(sum(tot['window_'+k] for k in ('sill','lintel','reveal'))-(.19*10.6+.08*23.22))<1e-10,'Window length reference')
    check(abs(tot['partition_ceiling']-internal['ceiling_spec_candidate_psiL_W_K'])<1e-10,'Partition ceiling reference')
    if full:check(abs(tot['partition_floor']-internal['floor_spec_candidate_psiL_W_K'])<1e-10,'Partition floor reference')
    return dict(variant=variant,room_order=list(ROOMS),boundary_order=list(BOUND),links=rows,category_H_W_K=tot,room_boundary_H_W_K=mat.tolist(),boundary_H_W_K=dict(zip(BOUND,mat.sum(axis=0).tolist())),external_reference_cases_not_identified=extref,notes=['Incremental steady air-to-boundary conductances; no local junction temperature prediction.','Equal adjacent-room shares for internal partitions; floor subtracts six plan door widths except spec_full.','Window installation psi distinct from glass-edge psi already in baseline. Blind housing and threshold geometry unresolved.','External allocation variants reproduce only the reference excess at room 20, outdoor 0, cellar/attic 10 C; not physical bounds or unique coefficients. West and mixed corners omitted.','Column allocation optional hypothetical area share. Existing reference films implicit in psi, not added again.'])

def flow(H,T,b):
    return H@(np.array([b[k] for k in BOUND]))-H.sum(axis=1)*T[:7]

class Bridges(BASE):
    variant='mapped'
    def __init__(self,g,c,l,n,closed=False):
        super().__init__(g,c,l,n,closed);self.bridge_register=register(g,c,self.variant);self.bridge_H=np.asarray(self.bridge_register['room_boundary_H_W_K']);self.bridge_sum=self.bridge_H.sum(axis=1)
    def rhs_probe(self,t,y,b,f):
        r=super().rhs_probe(t,y,b,f);q=flow(self.bridge_H,y,b);N=len(self.C)
        r[:7]+=q/self.C[:7];r[N+2]+=q.sum()/3.6e6 # legacy combined sensible boundary ledger; disaggregated on export
        return r
    def jac_probe(self,t,y,b,f):
        J=super().jac_probe(t,y,b,f).tolil();N=len(self.C)
        for i,k in enumerate(self.bridge_sum):
            J[i,i]-=k/self.C[i];J[N+2,i]-=k/3.6e6
        return J.tocsc()

def simulate(g,c,l,data,a,house):
    reg=register(g,c,a.variant);H=np.asarray(reg['room_boundary_H_W_K']);base=f2b.Probe;Bridges.variant=a.variant;f2b.Probe=Bridges
    try:rep=f2b.simulate(g,c,l,data,a,house)
    finally:f2b.Probe=base
    p=a.output_dir/rep['file'];rows=list(csv.DictReader(p.open(encoding='utf-8',newline='')));check(len(rows)==len(data[:a.hours]),'Bridge output count')
    phases={};groups={};worst=0.
    for row,(r,b,w) in zip(rows,data):
        check(row['interval_end']==r['interval_end'],'Bridge export time mismatch');T=np.array([float(row[x+'_mean_C'])+273.15 for x in ROOMS]);dt=int(row['dt_s']);q=flow(H,T,b);e=float(q.sum()*dt/3.6e6)
        # Independent sum over physical links. Exact integral of linear flow from integrated mean air temperature.
        independent=math.fsum(x['H_W_K']*(b[x['boundary']]-T[ROOMS.index(x['room'])])*dt/3.6e6 for x in reg['links']);worst=max(worst,abs(e-independent));check(abs(e-independent)<1e-12,'Bridge ledger disagreement')
        row['bridge_signed_kWh']=e;row['ordinary_boundary_convection_kWh']=float(row['boundary_convection_kWh'])-e
        ph=row['phase'];phases[ph]=phases.get(ph,0.)+e;gg=groups.setdefault(ph,{})
        for x in reg['links']:
            cat=x['category'];gg[cat]=gg.get(cat,0.)+x['H_W_K']*(b[x['boundary']]-T[ROOMS.index(x['room'])])*dt/3.6e6
    check(all(abs(sum(groups[k].values())-v)<1e-10 for k,v in phases.items()),'Phase bridge ledger disagreement')
    with p.open('w',encoding='utf-8',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    rep.update(sha256=legacy.sha(p),bridge_phase_signed_kWh=phases,bridge_category_phase_signed_kWh=groups,bridge_ledger_independent_max_delta_kWh=worst,bridge_register=reg)
    return rep

def self_test(g,c,l):
    variants={v:register(g,c,v) for v in VARIANTS};H=np.array(variants['mapped']['room_boundary_H_W_K']);T=np.full(7,293.15);b=dict(outside=273.15,cellar=283.15,attic=283.15);check(np.max(abs(flow(H,T,dict.fromkeys(BOUND,293.15))))<1e-10,'Isothermal bridge equilibrium');check(np.max(flow(H,T,b))<0,'Cold boundary sign')
    ex=[]
    for v in ('ext_outdoor','ext_adjacent'):
        hv=np.array(variants[v]['room_boundary_H_W_K']);extra=float(-flow(hv-H,T,b).sum());expected=sum(r['reference_extra_W'] for r in variants[v]['external_reference_cases_not_identified']);check(abs(extra-expected)<1e-10,'Reference allocation equivalence');ex.append(extra)
    for v in ('mapped','ext_adjacent'):
        Bridges.variant=v;m=Bridges(g,c,l,2,False);z=np.r_[m.initial(),np.zeros(20)];N=len(m.C);z[:7]=np.linspace(296.,300.,7);b0=dict(outside=280.,cellar=285.,attic=287.,raw=290.,supply=120.,exhaust=120.,duct='physical',setpoint=303.15,kp=1000.,cap=2000.,power=np.zeros(7));f=m.forcing(replay_boundary());base=BASE(g,c,l,2,False)
        r=m.rhs_probe(0,z,b0,f);rb=base.rhs_probe(0,z,b0,f);q=flow(m.bridge_H,z,b0);check(np.max(abs((r-rb)[:7]*m.C[:7]-q))<1e-8 and abs((r-rb)[N+2]*3.6e6-q.sum())<1e-8,'Coupled bridge power insertion');check(abs(m.C@(r[:N]-rb[:N])-(r[N:N+5]-rb[N:N+5]).sum()*3.6e6)<1e-8,'Whole-system bridge closure')
        vec=np.zeros_like(z);vec[:7]=np.linspace(-.9,.8,7);eps=1e-4;J=m.jac_probe(0,z,b0,f)-base.jac_probe(0,z,b0,f);fd=((m.rhs_probe(0,z+eps*vec,b0,f)-base.rhs_probe(0,z+eps*vec,b0,f))-(m.rhs_probe(0,z-eps*vec,b0,f)-base.rhs_probe(0,z-eps*vec,b0,f)))/(2*eps);check(max(abs(J@vec-fd))<1e-9,'Bridge Jacobian insertion')
    print('PASS_G1_bridge_register_and_conservation_self_tests',flush=True);return variants

def replay_boundary():
    from benchmark_ep07e3a_network import boundary
    return boundary(7,17,12,14,310,0,0,120,120)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',required=True,type=Path);p.add_argument('--archive',required=True,type=Path);p.add_argument('--variant',choices=VARIANTS,default='mapped');p.add_argument('--smoke',action='store_true');a=p.parse_args();r=a.root;check(legacy.sha(a.archive)==f1.ARCHIVE,'Source archive mismatch');o=SimpleNamespace(geometry=r/'audit/Annex58_EP07B1_geometry.json',construction=r/'audit/Annex58_EP07B2_constructions.json',network=r/'audit/Annex58_EP07E3A_network.json',**{k:r/k for k in ('prepared','longwave','solar','glazing','airflow')},variant=a.variant);g,c,l=map(legacy.read,(o.geometry,o.construction,o.longwave/'manifest.json'));check(c['source']['geometry_file_sha256']==legacy.sha(o.geometry),'Geometry provenance')
    with zipfile.ZipFile(a.archive) as z:
        for name,expected in c['source']['source_file_sha256'].items():check(hashlib.sha256(z.read(name)).hexdigest()==expected,'Construction source mismatch '+name)
    regs=self_test(g,c,l);reg=regs[a.variant];print('Bridge H by category (W/K):',reg['category_H_W_K']);print('Bridge H by boundary (W/K):',reg['boundary_H_W_K']);oldid=legacy.identities(o);cfg=legacy.CASES['hourly_n16'];hours=2 if a.smoke else 888;dest=r/('bridges_g1_smoke' if a.smoke else 'bridges_g1');dest.mkdir(exist_ok=True);o.output_dir=dest
    newid={**oldid,'scripts':{**oldid['scripts'],**{n:legacy.sha(Path(__file__).with_name(n)) for n in (Path(__file__).name,'assess_ep07f2b_coupled_wall.py','assess_ep07f2a_wall.py','assess_ep07f_empirical.py')}},'integration':'G1_linear_incremental_bridge_v1','variant':a.variant,'bridge_register':reg}
    if not a.smoke:
        mesh=legacy.read(r/'replay_full/summary_mesh.json');check(mesh['identity']==oldid and mesh['status']=='PASS_hourly_numerical_screen_not_empirical_validation' and mesh['hours']==888 and all(mesh['gates'][h]=={'mesh':True,'tight':True} for h in f1.HOUSES),'Qualified hourly baseline required')
        prior=legacy.read(r/'audit/Annex58_EP07F2B_coupled_wall_assessment.json');check(prior['status']==f2b.STATUS and prior['hours']==888 and all(prior['identity'][k]==oldid[k] for k in ('inputs','consumed_tables','environment')) and all(prior['identity']['scripts'].get(k)==v for k,v in oldid['scripts'].items()),'Prior F2B provenance mismatch')
    reports={};preds={};comparisons={};basepreds={};basehash={}
    for h in f1.HOUSES:
        if a.smoke:bm,br=legacy.run_case(o,oldid,'smoke_original',cfg,h,hours)
        else:
            bm,br=legacy.read_case(r/'replay_full/hourly_n16'/h,oldid,cfg,h,hours);check(bm['report']==mesh['reports'][h]['hourly_n16'],'Baseline manifest mismatch')
        oldsim=replay.simulate;replay.simulate=simulate
        try:nm,nr=legacy.run_case(o,newid,'hourly_n16_'+a.variant,cfg,h,hours)
        finally:replay.simulate=oldsim
        rep=nm['report'];check(rep['bridge_register']==reg and rep['max_wall_residual_J_m2']<.02 and rep['bridge_ledger_independent_max_delta_kWh']<1e-12,'Bridge output integrity');check(all(abs(float(x['boundary_convection_kWh'])-float(x['ordinary_boundary_convection_kWh'])-float(x['bridge_signed_kWh']))<1e-12 for x in nr),'Bridge ledger split');reports[h]=rep;preds[h]=nr;basepreds[h]=br;basehash[h]=bm['report']['sha256'];comparisons[h]=legacy.compare(br,nr,60,60);check(comparisons[h]['all']['air_endpoint_max_K']>1e-3,'Bridge path did not affect coupled temperatures');print(h,'bridge phase signed kWh:',rep['bridge_phase_signed_kWh'],flush=True)
    # Only open observations after predictions have completed. Compare on identical target grids.
    man=legacy.read(o.prepared/'manifest.json');check(man['archive_sha256']==f1.ARCHIVE,'Observation archive mismatch');scores={};obsh={};obs={}
    for h in f1.HOUSES:
        ob,obsh[h]=f1.read_observations(o.prepared,man,h,60);obs[h]=ob[:hours];scores[h]=dict(baseline=f1.score(basepreds[h],obs[h],60,h),corrected=f1.score(preds[h],obs[h],60,h),wall=f2b.score(preds[h],obs[h],h,60))
        if not a.smoke:
            check(prior['baseline_sha256'][h]==basehash[h] and prior['observation_sha256'][h]==obsh[h],'Prior F2B baseline/observation mismatch');pm,pr=legacy.read_case(r/'wall_coupled/hourly_n16_probe'/h,prior['identity'],cfg,h,hours);check(pm['report']==prior['reports'][h],'Prior F2B report mismatch');scores[h]['wall_baseline']=f2b.score(pr,obs[h],h,60)
        for ph,s in scores[h]['corrected'].items():
            bs=scores[h]['baseline'][ph];print(f"{h} {ph}: all-room RMSE {bs['temperature_K_equal_room_weight']['RMSE']:.3f} -> {s['temperature_K_equal_room_weight']['RMSE']:.3f} K; living RMSE {bs['per_room_K']['living']['RMSE']:.3f} -> {s['per_room_K']['living']['RMSE']:.3f} K; heater {s['heating']['predicted_kWh']:.3f}/{s['heating']['observed_kWh']:.3f} kWh")
            if not a.smoke:
                old=scores[h]['wall_baseline'][ph]['metrics'];new=scores[h]['wall'][ph]['metrics'];print('  Wall RMSE (outer, inner, BL1):',[(round(old[k]['RMSE'],3),round(new[k]['RMSE'],3)) for k in f2b.KEYS[:3]])
    status='PASS_G1_smoke_not_qualified' if a.smoke else 'PASS_G1_bridge_sensitivity_scoring_accuracy_not_qualified';result=dict(status=status,hours=hours,variant=a.variant,identity=newid,baseline_sha256=basehash,observation_sha256=obsh,register=reg,all_variant_registers=regs,reports=reports,comparisons=comparisons,scores=scores,paired=dict(baseline=f1.paired(basepreds,obs,60),corrected=f1.paired(preds,obs,60)),notes=['Only partial source-supported bridge paths in mapped case. No fit or empirical gate.','Boundary convection ledger includes bridges for legacy closure; ordinary_boundary_convection_kWh and bridge_signed_kWh are a split, not extra contributions.','New physical case not independently mesh qualified. No local bridge surface temperatures predicted.'])
    path=dest/f'summary_{a.variant}.json' if a.smoke else r/'audit'/f'Annex58_EP07G1_{a.variant}.json';legacy.write(path,result);print(status);print('Saved:',path)
if __name__=='__main__':main()
