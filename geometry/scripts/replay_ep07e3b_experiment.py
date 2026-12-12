#!/usr/bin/env python3
"""EP07-E3B experimental replay pilot; no observation input or empirical scoring."""
import argparse,csv,datetime as dt,json,math
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from benchmark_ep07e3a_network import Network, ROOMS, IDX, DIR, SIGMA, read, sha, require
from benchmark_ep07e2_airflow import mechanical,exchange_edges,energy
HEAT={'kitchen':'kitchen','lobby':'lobby','living':'living','bedroom':'bedroom','bath':'bathroom','child':'child'}
HEATED=np.array([r in HEAT for r in ROOMS]); META=('interval_start','interval_end','dt_s','phase')
STATUS='PASS_experimental_replay_pilot_not_empirical_validation'
def csv_rows(path,expected):
    require(sha(path)==expected,f'Checksum mismatch: {path}')
    with path.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def num(row,key):
    x=float(row[key]);require(math.isfinite(x),f'Nonfinite {key}');return x
def heater(T,b):
    if b['setpoint'] is None:return b['power'],np.zeros(7)
    raw=b['kp']*(b['setpoint']-T[:7]);return np.where(HEATED,np.clip(raw,0.,b['cap']),0.),np.where(HEATED & (raw>0) & (raw<b['cap']),-b['kp'],0.)
class Replay(Network):
    def air(self,T,b):
        if b['duct']=='physical':return super().air(T,b)
        tc=T[:7]-273.15;ed=mechanical(b['supply'],b['exhaust']);q,ex=energy(tc,ed+exchange_edges(tc,self.dim,.65),b['corrected']-273.15,b['outside']-273.15);q[IDX['kitchen']]+=b['kitchen_duct'];return q,ex+b['kitchen_duct']
    def measured_forcing(self,b,windows):
        S=len(self.s);te=np.zeros(S);lw=np.zeros(S);sw=np.zeros(S);trans=np.zeros(7);incident=reflected=residual=0.
        for i in self.ext_idx:
            s=self.s[i];f=s['boundary'];te[i]=b['outside'] if f in DIR else b[f];lw[i]=b['lw_face'].get(f,0.);sw[i]=s['alpha']*s['A']*b['sun'].get(f,0.)
        require(len(windows)==len(self.window_records)==7,'Window inventory')
        for k,((r,f,a,i,j,shut),w) in enumerate(zip(self.window_records,windows),1):
            require(int(w['window_id'])==k and w['room']==r and w['facade']==f and abs(num(w,'glass_area_m2')-a)<1e-8 and bool(int(w['closed_blind']))==shut,'Window mapping/blind mismatch')
            sw[i]+=num(w,'outer_absorbed_W')+num(w,'blind_absorbed_W');sw[j]+=num(w,'inner_absorbed_W');trans[IDX[r]]+=num(w,'transmitted_W');incident+=num(w,'incident_W');reflected+=num(w,'glass_reflected_W')+num(w,'blind_reflected_W');residual+=num(w,'table_residual_W')
            require(abs(num(w,'incident_W')-sum(num(w,x+'_W') for x in ('transmitted','glass_reflected','outer_absorbed','inner_absorbed','blind_absorbed','blind_reflected','table_residual')))<1e-7,'Optical closure')
        return te,lw,sw,trans,np.zeros(7),incident,reflected,residual
    def with_heat(self,T,b,f):
        p,d=heater(T,b);return (*f[:4],p,*f[5:]),d
    def replay_rhs(self,t,y,b,f):
        N=len(self.C);ff,_=self.with_heat(y,b,f);r=super().rhs(t,y[:N+5],b,ff)
        return np.r_[r,(y[:7]-273.15)/3600,ff[4]/3.6e6]
    def replay_jac(self,t,y,b,f):
        N=len(self.C);ff,d=self.with_heat(y,b,f);J=super().jac(t,y[:N+5],b,ff).tolil()
        if np.any(d):
            s=self.surf(y[:N],ff);ds=np.linalg.solve(-(self.D+self.L*(4*s**3)[None,:]),.3*self.weights*d[None,:]);corr=self.Hsp.T@ds;corr[:7,:]+=.7*np.diag(d);J[:N,:7]=J[:N,:7]+corr/self.C[:,None];J[N,:7]=J[N,:7]+d[None,:]/3.6e6;J[N+2,:7]=J[N+2,:7]-(self.hext@ds)[None,:]/3.6e6;J[N+3,:7]=J[N+3,:7]-((4*SIGMA*self.ext_eps*s**3)@ds)[None,:]/3.6e6
        aux=sparse.lil_matrix((14,N+5));aux[:7,:7]=np.eye(7)/3600;aux[7:,:7]=np.diag(d)/3.6e6
        return sparse.bmat([[J.tocsr(),sparse.csr_matrix((N+5,14))],[aux.tocsr(),sparse.csr_matrix((14,14))]],format='csc')
def load_inputs(a):
    g,c,l,p,so,gl,af,e3=map(read,(a.geometry,a.construction,a.longwave/'manifest.json',a.prepared/'manifest.json',a.solar/'manifest.json',a.glazing/'manifest.json',a.airflow/'manifest.json',a.network))
    paths={'geometry':a.geometry,'construction':a.construction,'longwave':a.longwave/'manifest.json','airflow':a.airflow/'manifest.json'}
    require(e3['status']=='PASS_controlled_seven_zone_network_not_building_validation' and all(e3['source_sha256'][k]==sha(v) for k,v in paths.items()),'E3A provenance mismatch')
    require(c['source']['geometry_file_sha256']==l['geometry_sha256']==af['source']['geometry_sha256']==sha(a.geometry),'Geometry provenance')
    require(l['prepared_manifest_sha256']==af['source']['prepared_manifest_sha256']==so['EP07C_manifest_sha256']==sha(a.prepared/'manifest.json'),'Prepared provenance')
    require(gl['construction_sha256']==sha(a.construction) and gl['solar_manifest_sha256']==sha(a.solar/'manifest.json'),'Glazing provenance')
    require(p['status']=='PASS_interval_inputs_and_targets_not_solver_ready' and gl['status']=='PASS_glazing_optics_and_controlled_blind_thermal_diagnostics_not_building_validation','Upstream status')
    m=a.minutes;key=str(m);name=f'weather_{m}min.csv';w=csv_rows(a.prepared/name,p['files'][name]['sha256']);lw=csv_rows(a.longwave/f'exterior_longwave_{m}min.csv',l['resolutions'][key]['sha256']);grows=csv_rows(a.glazing/f'glazing_{m}min.csv',gl['resolutions'][key]['file_sha256'])
    require(len(w)==len(lw)==984*60//m and len(grows)==14*len(w),'Full time-grid count')
    grouped={}
    for r in grows:grouped.setdefault((r['house'],r['interval_end']),[]).append(r)
    houses={}
    for house in a.houses:
        name=f'{house}_inputs_{m}min.csv';inputs=csv_rows(a.prepared/name,p['files'][name]['sha256']);require(len(inputs)==len(w),'House grid count');data=[]
        for i,(r,z,v) in enumerate(zip(inputs,w,lw)):
            start=dt.datetime.fromisoformat('2013-08-21T00:00:00+01:00')+dt.timedelta(minutes=i*m);end=start+dt.timedelta(minutes=m)
            require(all(r[k]==z[k]==v[k] for k in META) and dt.datetime.fromisoformat(r['interval_start'])==start and dt.datetime.fromisoformat(r['interval_end'])==end and int(r['dt_s'])==60*m,'Time alignment')
            windows=grouped[(house,r['interval_end'])];require(all(all(q[k]==r[k] for k in META) for q in windows),'Glazing timestamp mismatch')
            if r['south_blind']=='unknown':break
            sp=r['heated_zone_setpoint_C'];powers=np.zeros(7)
            if sp:require(r['heating_mode']=='heating_only_setpoint' and all(not r['heater_'+x+'_W'] for x in HEAT.values()),'Heating target leaked into input')
            else:
                require(r['heating_mode']=='measured_power','Unexpected heater mode')
                for rr,x in HEAT.items():powers[IDX[rr]]=num(r,'heater_'+x+'_W')
            b=dict(outside=num(z,'ambient_C')+273.15,raw=num(r,'supply_raw_C')+273.15,corrected=num(r,'supply_corrected_C')+273.15,kitchen_duct=num(r,'duct_kitchen_signed_W'),cellar=num(r,'cellar_C')+273.15,attic=(num(r,'attic_east_C')+num(r,'attic_west_C'))/2+273.15,supply=num(r,'supply_m3_h'),exhaust=num(r,'exhaust_m3_h'),sun={f:max(0.,num(z,f'vertical_{f.lower()}_W_m2')) for f in DIR},lw_face={f:num(v,'west_measured_W_m2' if f=='W' else 'vertical_ambient_proxy_W_m2') for f in DIR},setpoint=float(sp)+273.15 if sp else None,power=powers,kp=a.kp,cap=a.cap,duct=a.duct)
            data.append((r,b,windows))
        houses[house]=data
    return g,c,l,houses

def simulate(g,c,l,data,a,house):
    models={v:Replay(g,c,l,a.cells,v) for v in (False,True)};m=models[True];N=len(m.C);require(np.array_equal(models[False].C,m.C) and [(s['room'],s['face'],s['A']) for s in models[False].s]==[(s['room'],s['face'],s['A']) for s in m.s],'Blind switching changes state topology')
    # Verify an active, nonsaturated controller Jacobian using directional finite differences.
    _,bb,ww=data[a.start_hour*60//a.minutes]; testb=dict(bb,setpoint=303.15,kp=a.kp,cap=a.cap); testm=models[data[a.start_hour*60//a.minutes][0]['south_blind']=='down']; testf=testm.measured_forcing(testb,ww); testy=np.r_[testm.initial(),np.zeros(14)]; testy[:7]=303.15-np.linspace(.2,.6,7)*a.cap/a.kp; direction=np.zeros_like(testy); direction[:7]=np.linspace(-.8,.8,7); eps=1e-5; exact=testm.replay_jac(0,testy,testb,testf)@direction; fd=(testm.replay_rhs(0,testy+eps*direction,testb,testf)-testm.replay_rhs(0,testy-eps*direction,testb,testf))/(2*eps); jacerr=float(np.max(abs(exact-fd)));require(jacerr<1e-5,'Controller Jacobian check')
    y=np.r_[m.initial(),np.zeros(14)];T0=y[:N].copy();rows=[];maxerr=0.;switches=0;last=None;t=0.;maxheat=0.;phase_energy={}
    nstart=a.start_hour*60//a.minutes;nend=(a.start_hour+a.hours)*60//a.minutes;require(nend<=len(data),'Requested window exceeds qualified period')
    for r,b,windows in data[nstart:nend]:
        shut=r['south_blind']=='down';require(r['south_blind'] in ('up','down'),'Unqualified blind');switches+=int(last is not None and last!=shut);last=shut;m=models[shut];f=m.measured_forcing(b,windows);step=int(r['dt_s']);old=y.copy();stop=t+step
        sol=solve_ivp(lambda t,y:m.replay_rhs(t,y,b,f),(t,stop),y,method='BDF',jac=lambda t,y:m.replay_jac(t,y,b,f),rtol=a.rtol,atol=1e-8,max_step=min(600.,step));require(sol.success,sol.message);y=sol.y[:,-1];s=m.surf(y[:N],m.with_heat(y,b,f)[0]);err=m.C@(sol.y[:N]-T0[:,None])-3.6e6*sol.y[N:N+5].sum(axis=0);maxerr=max(maxerr,float(np.max(abs(err))))
        require(np.all(np.isfinite(y)) and np.min(y[:N])>200 and np.max(y[:N])<400,'Nonphysical temperature');temp=(y[N+5:N+12]-old[N+5:N+12])*3600/step;heat=(y[N+12:N+19]-old[N+12:N+19])*3.6e6/step;maxheat=max(maxheat,abs(float(heat.sum()-(y[N]-old[N])*3.6e6/step)))
        if b['setpoint'] is not None:require(np.min(heat)>-1e-5 and np.max(heat)<a.cap+1e-5,'Heater bound')
        else:require(np.max(abs(heat-b['power']))<1e-5,'Measured heater replay mismatch')
        require(abs(heat[IDX['corridor']])<1e-8,'Corridor heater')
        row={k:r[k] for k in META};row.update(house=house,blind=r['south_blind'],heating_mode=r['heating_mode'],outage_review=r['outage_review'],**{f'{rr}_mean_C':float(temp[i]) for i,rr in enumerate(ROOMS)},**{f'{rr}_end_C':float(y[i]-273.15) for i,rr in enumerate(ROOMS)},**{f'{rr}_heater_mean_W':float(heat[i]) for i,rr in enumerate(ROOMS)},**{f'surface_{i:03d}_end_C':float(v-273.15) for i,v in enumerate(s)},heater_kWh=float(y[N]-old[N]),storage_change_kWh=float(m.C@(y[:N]-old[:N])/3.6e6),energy_residual_J=float(err[-1]),**{k+'_kWh':float(v) for k,v in zip(('airflow_and_cellar_duct','boundary_convection','exterior_longwave','absorbed_and_transmitted_solar'),y[N+1:N+5]-old[N+1:N+5])});rows.append(row);phase_energy[r['phase']]=phase_energy.get(r['phase'],0.)+row['heater_kWh'];t=stop
        if len(rows)%24==0:print(f'{house}: {len(rows)} intervals; living {y[IDX["living"]]-273.15:.3f} C; heater {y[N]:.3f} kWh',flush=True)
    require(maxerr<.2 and maxheat<1e-5 and max(q.max_instant for q in models.values())<1e-5 and max(q.max_surface for q in models.values())<1e-6,'Replay conservation gate')
    out=a.output_dir/f'{house}_replay_{a.minutes}min.csv'
    with out.open('w',encoding='utf-8',newline='') as file:
        wr=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n');wr.writeheader();wr.writerows(rows)
    report=dict(intervals=len(rows),blind_switches=switches,heater_kWh=float(y[N]),phase_heater_kWh=phase_energy,final_air_C=(y[:7]-273.15).tolist(),max_integrated_energy_J=maxerr,controller_directional_jacobian_max_abs_delta=jacerr,max_heater_ledger_W=maxheat,max_surface_W=max(q.max_surface for q in models.values()),max_instant_energy_W=max(q.max_instant for q in models.values()),file=out.name,sha256=sha(out));print(house,report,flush=True);return report

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('geometry','construction','longwave','prepared','solar','glazing','airflow','network','output-dir'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--minutes',type=int,choices=(10,60),default=60);p.add_argument('--cells',type=int,choices=(1,2,4,8,16),default=2);p.add_argument('--hours',type=int,default=50);p.add_argument('--start-hour',type=int,default=0);p.add_argument('--houses',nargs='+',choices=('N2','O5'),default=['N2','O5']);p.add_argument('--kp',type=float,default=1000.);p.add_argument('--cap',type=float,default=2000.);p.add_argument('--rtol',type=float,default=2e-7);p.add_argument('--duct',choices=('physical','corrected'),default='physical');a=p.parse_args();require(a.hours>0 and a.start_hour>=0 and a.start_hour+a.hours<=888 and a.kp>0 and a.cap>0 and 0<a.rtol<.001,'Invalid replay settings')
    a.output_dir.mkdir(parents=True,exist_ok=True);g,c,l,h=load_inputs(a);report=dict(status=STATUS,room_order=ROOMS,minutes=a.minutes,cells=a.cells,hours=a.hours,start_hour=a.start_hour,kp_W_K=a.kp,cap_W=a.cap,duct=a.duct,initialization='Uniform 20 C at selected window start; no observed room temperatures used.',assumptions=['E3A candidate geometry and physical assumptions retained.','Heating-only proportional control; 2000 W default nameplate upper bound Figure 7a, not established selected setting; gain hypothetical.','Measured powers in dynamic phases; no corridor heater.','Measured facade shortwave, D2 NFRC opaque blind optical partition; measured west LW and ambient-ground proxy elsewhere; attic mean; no fitting.','Physical duct baseline: raw supply, E3A hypothetical UA 1/6 W/K; corrected option conditional on derived kitchen measurements.','Hourly inputs original averages held constant, not 10min aggregates.','Pilot mesh not qualified for empirical scoring; no observation file opened; final 96h excluded.','Surface output IDs follow E3A inventory; closed/open model massless surfaces change resistance but state topology stays fixed.'],input_sha256={k:sha(v) for k,v in {'geometry':a.geometry,'construction':a.construction,'E3A_network':a.network,**{k:getattr(a,k)/'manifest.json' for k in ('prepared','solar','glazing','longwave','airflow')}}.items()},houses={})
    report['surface_mapping']=[dict(id=i,**v) for i,v in enumerate(Replay(g,c,l,a.cells,False).s)]
    for house,data in h.items():report['houses'][house]=simulate(g,c,l,data,a,house)
    (a.output_dir/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(STATUS)
if __name__=='__main__':main()
