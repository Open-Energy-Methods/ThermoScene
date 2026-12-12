#!/usr/bin/env python3
"""EP08C follow-up: conservative boundary-graded finite-volume mesh screen."""
import argparse, json, math
from pathlib import Path
import numpy as np
import simulate_ep08c_fzk as sim
import compile_ep08b_fzk_network as b8
check=b8.check
PASS='PASS_EP08C_graded_mesh_synthetic_screen_not_validation'

class GradedModel(sim.Model):
    def __init__(self,d,cells=16,window_capacity=15000.):
        super().__init__(d,cells=cells,window_capacity=window_capacity)
        # Same geometry, conductivity, capacity, and physical model; only grid changes.
        faces=(1-np.cos(np.linspace(0,np.pi,cells+1)))/2
        widths=np.diff(faces);centres=(faces[1:]+faces[:-1])/2
        distances=np.diff(np.r_[0.,centres,1.]);check(np.min(widths)>0 and abs(widths.sum()-1)<1e-14 and abs(distances.sum()-1)<1e-14,'Invalid graded grid')
        self.widths=widths;self.distances=distances
        start=self.nz
        for p in self.paths:
            if not p['candidate_storage_layers']:continue
            layer=p['candidate_storage_layers'][0];r=p['material_R_m2K_W'];A=p['area_m2'];ids=list(range(start,start+cells));start+=cells;self.C[ids]=layer['capacity_J_K']*widths
            check(abs(self.C[ids].sum()-layer['capacity_J_K'])<1e-7*layer['capacity_J_K'],'Capacity mismatch')
            left,right=[self.surface[sid] for sid in p['surface_ids']];chain=[left]+ids+[right]
            for k,(i,j) in enumerate(zip(chain,chain[1:])):
                old=A*cells/r*(2 if k in (0,cells) else 1);new=A/r/distances[k];check(math.isclose(self.L[i,j],-old,rel_tol=1e-12),'Uniform edge mismatch');delta=new-old
                self.L[i,i]+=delta;self.L[j,j]+=delta;self.L[i,j]-=delta;self.L[j,i]-=delta
            check(abs(sum(r*distances)-r)<1e-12,'Core resistance mismatch')
        check(start==self.N-len(self.dynamic_windows),'Cell registry mismatch')
        check(np.max(abs(self.L.sum(axis=1)))<1e-7 and np.max(abs(self.L-self.L.T))<1e-12,'Graded graph conservation/reciprocity')

def tests(m):
    w=sim.weather(12,False);w.update(outdoor_K=293.15,ground_K=293.15,sky_K=293.15,dni=0.,dhi=0.,ghi=0.,ach=0.)
    x=np.full(m.N,293.15);_,q,e,_,_=m.evaluate(x,m.prepare(w));check(max(np.max(abs(q)),np.max(abs(e)))<1e-6,'Graded isothermal equilibrium')
    # Independent constant-flux series calculation at unequal endpoint temperatures.
    maxerr=0.
    for p in m.paths:
        if not p['candidate_storage_layers']:continue
        A=p['area_m2'];r=p['material_R_m2K_W'];T=280+20*np.r_[0.,np.cumsum(m.distances)];flux=A/r/m.distances*np.diff(T);maxerr=max(maxerr,float(np.max(abs(flux-20*A/r))))
    check(maxerr<1e-6,'Graded series flux')
    f=m.prepare(sim.weather(12,True));y=np.r_[x-1.1,np.zeros(len(sim.LEDGER)+m.nz)];v=np.r_[np.sin(np.arange(m.N)),np.zeros(len(sim.LEDGER)+m.nz)];eps=1e-4;err=float(np.max(abs(m.jac(0,y,f)@v-(m.rhs(0,y+eps*v,f)-m.rhs(0,y-eps*v,f))/(2*eps))));check(err<2e-6,'Graded directional Jacobian')
    return dict(max_series_flux_error_W=maxerr,directional_jacobian_max=err)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=Path('.'));ap.add_argument('--hours',type=int,default=24);ap.add_argument('--minutes',type=int,choices=(10,60),default=10);a=ap.parse_args();check(1<=a.hours<=72,'Expected short campaign');d,src=sim.read_network(a.root);base=sim.tests(d);test=tests(GradedModel(d));print('PASS_EP08C_graded_mesh_series_and_Jacobian_tests',flush=True)
    out=a.root/'geometry/processed/ep08c_graded'/f'{a.hours}h_{a.minutes}min';reports={};tables={}
    for name,cells,rtol,heated in [('n16',16,2e-7,True),('n32',32,2e-7,True),('tight',16,2e-8,True),('free_float',16,2e-7,False)]:
        m=GradedModel(d,cells);rep,rows=sim.simulate(m,a.hours,a.minutes,rtol,heated);p=out/f'{name}_{a.minutes}min.csv';sim.write_csv(p,rows);rep.update(csv_path=str(p.relative_to(a.root)).replace('\\','/'),csv_sha256=b8.sha(p),cells=cells,first_cell_fraction=float(m.widths[0]),rtol=rtol,heated=heated);reports[name]=rep;tables[name]=rows;print(f"{name}: {rep['intervals']} intervals | heater {rep['energy_kWh']['heating']:.6f} kWh | max energy residual {rep['max_interval_energy_residual_J']:.3e} J",flush=True)
    comps={k:sim.compare(tables['n16'],tables[k]) for k in ('n32','tight')};limits={'n32':dict(air_mean_max_K=.05,air_end_max_K=.05,surface_end_max_K=.1,heating_relative=.005),'tight':dict(air_mean_max_K=.002,air_end_max_K=.002,surface_end_max_K=.005,heating_relative=.0005)};gates={k:{key:bool(v<=limits[k][key]) for key,v in c.items()} for k,c in comps.items()};passed=all(all(v.values()) for v in gates.values());status=PASS if passed else 'COMPLETE_EP08C_graded_mesh_refinement_gate_not_passed'
    result=dict(status=status,network_sha256=src,script_sha256=b8.sha(Path(__file__)),solver_sha256=b8.sha(Path(sim.__file__)),ifc_sha256=d['ifc_sha256'],hours=a.hours,minutes=a.minutes,tests=dict(base=base,graded=test),reports=reports,comparisons=comps,limits=limits,gates=gates,mesh='cosine-spaced cell faces, midpoint centres, capacity proportional to cell width, exact series-resistance distances',scope='Same synthetic physical assumptions as simulate_ep08c_fzk.py; no measurement validation; only heated case refinement tested, no wall flux or forcing resolution qualification.')
    p=out/f'EP08C_FZK_graded_{a.minutes}min_report.json';b8.publish(p,result);print(json.dumps(comps,indent=2));print(status);print('Saved:',p);check(passed,'Graded mesh refinement criteria not met; report preserved')
if __name__=='__main__':main()
