#!/usr/bin/env python3
"""EP08C final targeted mesh screen: graded N32 vs N64, same synthetic forcing."""
import argparse,csv,json,math
from pathlib import Path
import simulate_ep08c_fzk as sim
import screen_ep08c_graded_mesh as graded
import compile_ep08b_fzk_network as b8
check=b8.check
PASS='PASS_EP08C_graded32_synthetic_screen_not_validation'

def reuse(root,src,hours,minutes):
    p=root/'geometry/processed/ep08c_graded'/f'{hours}h_{minutes}min'/f'EP08C_FZK_graded_{minutes}min_report.json';d=b8.read(p)
    check(d['network_sha256']==src and d['script_sha256']==b8.sha(Path(graded.__file__)) and d['solver_sha256']==b8.sha(Path(sim.__file__)),'Graded reference lineage mismatch');check(d['hours']==hours and d['minutes']==minutes,'Graded reference grid');r=d['reports']['n32'];check(r['cells']==32 and r['rtol']==2e-7 and r['heated'] and r['max_interval_energy_residual_J']<.02,'Reference configuration mismatch');f=root/r['csv_path'];check(b8.sha(f)==r['csv_sha256'],'Graded reference CSV checksum mismatch')
    with f.open(newline='',encoding='utf-8') as fp:rows=[{k:float(v) for k,v in x.items()} for x in csv.DictReader(fp)]
    check(len(rows)==hours*60//minutes and all(abs(x['hour_end']-(i+1)*minutes/60)<1e-10 and all(math.isfinite(v) for v in x.values()) for i,x in enumerate(rows)),'Reference CSV grid/finite check');return r,rows,b8.sha(p)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--hours',type=int,default=24);p.add_argument('--minutes',type=int,choices=(10,60),default=10);p.add_argument('--reuse-graded32',action='store_true');a=p.parse_args();check(1<=a.hours<=72,'Short scenario only');d,src=sim.read_network(a.root);bt=sim.tests(d);gt=graded.tests(graded.GradedModel(d,32));out=a.root/'geometry/processed/ep08c_refined'/f'{a.hours}h_{a.minutes}min';reports={};tables={};prior=None
    for name,cells,rtol in [('n32',32,2e-7),('n64',64,2e-7),('tight32',32,2e-8)]:
        if name=='n32' and a.reuse_graded32:
            rep,rows,prior=reuse(a.root,src,a.hours,a.minutes);print('REUSE verified graded N32',flush=True)
        else:
            m=graded.GradedModel(d,cells);rep,rows=sim.simulate(m,a.hours,a.minutes,rtol,True)
        dest=out/f'{name}_{a.minutes}min.csv';sim.write_csv(dest,rows);rep.update(csv_path=str(dest.relative_to(a.root)).replace('\\','/'),csv_sha256=b8.sha(dest),cells=cells,rtol=rtol,heated=True);reports[name]=rep;tables[name]=rows;print(f"{name}: {rep['intervals']} intervals | heater {rep['energy_kWh']['heating']:.6f} kWh | max energy residual {rep['max_interval_energy_residual_J']:.3e} J",flush=True)
    comps={k:sim.compare(tables['n32'],tables[k]) for k in ('n64','tight32')};limits={'n64':dict(air_mean_max_K=.05,air_end_max_K=.05,surface_end_max_K=.1,heating_relative=.005),'tight32':dict(air_mean_max_K=.002,air_end_max_K=.002,surface_end_max_K=.005,heating_relative=.0005)};gates={k:{key:bool(v<=limits[k][key]) for key,v in c.items()} for k,c in comps.items()};passed=all(all(v.values()) for v in gates.values());status=PASS if passed else 'COMPLETE_EP08C_graded32_refinement_gate_not_passed'
    result=dict(status=status,network_sha256=src,script_sha256=b8.sha(Path(__file__)),solver_sha256=b8.sha(Path(sim.__file__)),graded_script_sha256=b8.sha(Path(graded.__file__)),reused_graded_report_sha256=prior,ifc_sha256=d['ifc_sha256'],hours=a.hours,minutes=a.minutes,tests=dict(base=bt,graded32=gt),reports=reports,comparisons=comps,limits=limits,gates=gates,scope='Heated 24h default synthetic scenario only; same assumptions as EP08C uniform and graded tests. No measurement validation, wall flux or forcing resolution qualification.')
    p=out/f'EP08C_FZK_refined_{a.minutes}min_report.json';b8.publish(p,result);print(json.dumps(comps,indent=2));print(status);print('Saved:',p);check(passed,'Refined mesh gate not passed; report preserved')
if __name__=='__main__':main()
