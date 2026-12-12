#!/usr/bin/env python3
"""EP07-D3: rectangular enclosure radiosity and exterior longwave diagnostics."""
import argparse, csv, hashlib, json, math, pathlib, datetime
import numpy as np
from numpy.polynomial.legendre import leggauss
from functools import lru_cache
SIGMA=5.670374419e-8
FACES=('west','east','north','south','floor','ceiling')
ARCHIVE='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
@lru_cache(None)
def rule(n):
    x,w=leggauss(n);return (x+1)/2,w/2

def parallel_exchange(a,b,h,n):
    # Integrate the difference-coordinate convolution of equal parallel rectangles.
    x,w=rule(n);u=a*x[:,None];v=b*x[None,:]
    return float(4*a*b*np.sum(w[:,None]*w[None,:]*(a-u)*(b-v)*h*h/(math.pi*(h*h+u*u+v*v)**2)))

def adjacent_exchange(a,b,L,n):
    # Integrate along shared edge analytically, then polar radius analytically.
    # Remaining angle integral is split where the ray intersects the two far edges.
    x,w=rule(n); split=math.atan2(b,a); out=0.
    for lo,hi in ((0,split),(split,math.pi/2)):
        t=lo+(hi-lo)*x;c=np.cos(t);s=np.sin(t)
        r=np.minimum(a/c,b/s)
        radial=r*np.arctan2(L,r)+L/2*np.log1p((r/L)**2)
        out+=float((hi-lo)*np.dot(w,L/math.pi*c*s*radial))
    return out

def enclosure(dim,n=64):
    d=np.asarray(dim,dtype=float);require(d.shape==(3,) and np.all(np.isfinite(d)) and np.all(d>0),'Invalid dimensions')
    axes=[0,0,1,1,2,2]; A=np.array([np.prod(np.delete(d,k)) for k in axes]); G=np.zeros((6,6))
    for i in range(6):
        for j in range(i+1,6):
            k,l=axes[i],axes[j]
            if k==l:
                a,b=np.delete(d,k);g=parallel_exchange(a,b,d[k],n)
            else:
                g=adjacent_exchange(d[l],d[k],d[3-k-l],n)
            G[i,j]=G[j,i]=g
    F=G/A[:,None]
    return A,F

def radiosity(A,F,T,eps):
    A,F,T,eps=map(lambda x:np.asarray(x,dtype=float),(A,F,T,eps)); n=len(A)
    require(A.shape==T.shape==eps.shape==(n,) and F.shape==(n,n),'Shape mismatch')
    require(np.all(np.isfinite(T)) and np.all(T>0) and np.all((eps>0)&(eps<=1)) and np.all(A>0),'Invalid thermal state')
    require(np.all(F>=0) and np.max(np.abs(F.sum(axis=1)-1))<1e-8 and np.max(np.abs(A[:,None]*F-(A[:,None]*F).T))<1e-7,'Invalid view factors')
    M=np.eye(n)-(1-eps)[:,None]*F
    J=np.linalg.solve(M,eps*SIGMA*T**4); H=F@J
    q=A*(H-J) # positive absorbed/net inward into the surface
    D=np.linalg.solve(M,np.diag(eps*4*SIGMA*T**3))
    jac=A[:,None]*((F-np.eye(n))@D)
    return J,H,q,jac

def closed_parallel(a,b,h):
    x,y=a/h,b/h
    return 2/(math.pi*x*y)*(0.5*math.log((1+x*x)*(1+y*y)/(1+x*x+y*y))+x*math.sqrt(1+y*y)*math.atan(x/math.sqrt(1+y*y))+y*math.sqrt(1+x*x)*math.atan(y/math.sqrt(1+x*x))-x*math.atan(x)-y*math.atan(y))

def tests():
    A,F=enclosure([1,1,1]); opposite=closed_parallel(1,1,1)
    require(abs(F[0,1]-opposite)<1e-12 and abs(F[0,2]-(1-opposite)/4)<1e-12,'Cube analytic reference')
    require(abs(opposite-.199824895698387)<1e-12,'Cube reference fixture')
    J,H,q,D=radiosity(A,F,np.full(6,293.15),np.full(6,.9));require(max(abs(q))<1e-10,'Isothermal equilibrium')
    T=np.array([285,290,295,300,305,310.]);J,H,q,D=radiosity(A,F,T,np.ones(6));require(np.max(abs(J-SIGMA*T**4))<1e-10,'Black surface limit')
    a=np.ones(2);f=np.array([[0.,1.],[1.,0.]]);t=np.array([310.,280.]);e=np.array([.3,.8]);_,_,q,_=radiosity(a,f,t,e)
    ref=SIGMA*(t[0]**4-t[1]**4)/(1/e[0]+1/e[1]-1);require(max(abs(q-np.array([-ref,ref])))<1e-10,'Two-plate analytical reference')
    _,_,q,D=radiosity(A,F,T,np.array([.9,.85,.9,.9,.8,.95]));require(abs(q.sum())<1e-9,'Conservation')
    step=1e-3; fd=np.column_stack([(radiosity(A,F,T+step*np.eye(6)[i],np.array([.9,.85,.9,.9,.8,.95]))[2]-radiosity(A,F,T-step*np.eye(6)[i],np.array([.9,.85,.9,.9,.8,.95]))[2])/(2*step) for i in range(6)])
    err=float(np.max(abs(fd-D)));require(err<1e-7,'Jacobian finite difference')
    require(np.max(abs(D.sum(axis=0)))<1e-9,'Jacobian conservation')
    for bad in ([0,1,1],[-1,1,1]):
        try: enclosure(bad)
        except ValueError: pass
        else: raise ValueError('Invalid geometry accepted')
    return {'cube_opposite':opposite,'cube_adjacent':float(F[0,2]),'jacobian_max_error_W_K':err,'groups':8}

def run(geometry,prepared,out):
    g=json.loads(geometry.read_text(encoding='utf-8')); p=json.loads((prepared/'manifest.json').read_text(encoding='utf-8'))
    require(g['source']['archive_sha256']==p['archive_sha256']==ARCHIVE,'Source mismatch')
    require(g['status']=='PASS_drawing_geometry_consistency_not_solver_ready' and p['status']=='PASS_interval_inputs_and_targets_not_solver_ready','Upstream status mismatch')
    checks=tests();out.mkdir(parents=True,exist_ok=True)
    report={'status':'PASS_longwave_enclosure_and_exterior_diagnostics_not_building_validation','source_doi':'10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228','source_license':'CC BY 4.0 as declared by publisher','geometry_sha256':sha(geometry),'prepared_manifest_sha256':sha(prepared/'manifest.json'),'assumptions':['Six gross rectangular faces per room; no openings, columns, furniture or inter-room radiation.','N2 height provisional as in B1.','Interior emissivity 0.9 illustrative; floor 30 C and remaining faces 20 C for controlled case.','Unobstructed isotropic sky and blackbody ground proxy at ambient or covered ground sensor temperature.','Measured west incident longwave kept independent; no calibration.','Exterior flux example uses fixed 20 C surface and emissivity 0.9, not predicted temperature.'],'tests':checks,'rooms':{},'resolutions':{}}
    maxrow=maxrec=maxref=maxenergy=maxparallel=0.
    require(len(g['rooms'])==7,'Expected seven rooms')
    for name,r in g['rooms'].items():
        dim=[r['width_m'],r['length_m'],g['height']['O5_measured_m']]; A,F=enclosure(dim,64);_,F2=enclosure(dim,128)
        row=float(np.max(abs(F.sum(axis=1)-1)));rec=float(np.max(abs(A[:,None]*F-(A[:,None]*F).T)));ref=float(np.max(abs(F-F2)))
        independent=max(abs(F[2*k,2*k+1]-closed_parallel(*np.delete(dim,k),dim[k])) for k in range(3))
        T=np.full(6,293.15);T[4]=303.15;J,H,q,D=radiosity(A,F,T,np.full(6,.9));energy=float(abs(q.sum()))
        require(row<1e-10 and rec<1e-10 and ref<1e-10 and independent<1e-10 and energy<1e-7,'Enclosure gate failed: '+name)
        maxrow=max(maxrow,row);maxrec=max(maxrec,rec);maxref=max(maxref,ref);maxenergy=max(maxenergy,energy);maxparallel=max(maxparallel,independent)
        report['rooms'][name]={'dimensions_m':dim,'faces':FACES,'areas_m2':A.tolist(),'view_factors':F.tolist(),'controlled_net_inward_W':q.tolist(),'controlled_floor_outward_W':float(-q[4]),'controlled_J_W_m2':J.tolist(),'controlled_H_W_m2':H.tolist()}
        print(f'{name}: row closure {row:.3e}, reciprocity {rec:.3e} m2, refinement {ref:.3e}; floor radiation {-q[4]:.3f} W')
    report['tests'].update(max_row_closure=maxrow,max_reciprocity_m2=maxrec,max_quadrature_difference=maxref,max_room_energy_residual_W=maxenergy,max_parallel_analytical_difference=maxparallel)
    for m in (10,60):
        fn=f'weather_{m}min.csv'; src=prepared/fn; require(sha(src)==p['files'][fn]['sha256'],'Weather checksum mismatch')
        with src.open(newline='',encoding='utf-8') as f: rows=list(csv.DictReader(f))
        require(len(rows)==984*60//m==p['files'][fn]['rows'],'Unexpected count')
        start=datetime.datetime.fromisoformat('2013-08-21T00:00:00+01:00'); step=datetime.timedelta(minutes=m); values=[]
        dest=out/f'exterior_longwave_{m}min.csv'
        fields=['interval_start','interval_end','dt_s','phase','sky_measured_W_m2','west_measured_W_m2','sky_effective_C','west_effective_C','ground_ambient_proxy_W_m2','ground_covered_sensor_proxy_W_m2','vertical_ambient_proxy_W_m2','vertical_covered_sensor_proxy_W_m2','ground_inferred_from_west_W_m2','q_in_at_20C_west_measured_W_m2','q_in_at_20C_vertical_ambient_proxy_W_m2','q_in_at_20C_vertical_covered_proxy_W_m2']
        with dest.open('w',newline='',encoding='utf-8') as f:
            writer=csv.writer(f,lineterminator='\n');writer.writerow(fields)
            for i,r in enumerate(rows):
                require(datetime.datetime.fromisoformat(r['interval_start'])==start+i*step and datetime.datetime.fromisoformat(r['interval_end'])==start+(i+1)*step and int(r['dt_s'])==60*m,'Timestamp mismatch')
                sky,west,air,ground=[float(r[k]) for k in ('lw_horizontal_W_m2','lw_west_W_m2','ambient_C','ground_0cm_C')];require(all(math.isfinite(x) for x in (sky,west,air,ground)) and min(sky,west,air+273.15,ground+273.15)>0,'Invalid weather')
                ga=SIGMA*(air+273.15)**4;gg=SIGMA*(ground+273.15)**4;va=(sky+ga)/2;vg=(sky+gg)/2; inferred=2*west-sky; emission=SIGMA*293.15**4
                v=[sky,west,(sky/SIGMA)**.25-273.15,(west/SIGMA)**.25-273.15,ga,gg,va,vg,inferred,.9*(west-emission),.9*(va-emission),.9*(vg-emission)];values.append(v);writer.writerow([r[k] for k in fields[:4]]+[format(x,'.12g') for x in v])
        a=np.array(values); stats={}
        for idx,key in enumerate(fields[4:]):
            x=a[:,idx];stats[key]={'min':float(x.min()),'max':float(x.max()),'mean':float(x.mean())}
            if key.endswith('W_m2'): stats[key]['integral_kWh_m2']=float(x.sum()*m/60/1000)
        for idx,name in ((6,'ambient_proxy'),(7,'covered_sensor_proxy')):
            e=a[:,idx]-a[:,1];stats[name+'_vs_west']={'bias_W_m2':float(e.mean()),'RMSE_W_m2':float(np.sqrt(np.mean(e**2))),'MAE_W_m2':float(np.mean(abs(e)))}
        report['resolutions'][str(m)]={'intervals':len(rows),'file':dest.name,'sha256':sha(dest),'statistics':stats}
        print(f'{m} min: sky mean {a[:,0].mean():.3f}, west mean {a[:,1].mean():.3f} W/m2; ambient/covered RMSE {stats["ambient_proxy_vs_west"]["RMSE_W_m2"]:.3f}/{stats["covered_sensor_proxy_vs_west"]["RMSE_W_m2"]:.3f} W/m2')
    (out/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(report['status'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--geometry',type=pathlib.Path,required=True);p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--output-dir',type=pathlib.Path,required=True);a=p.parse_args();run(a.geometry,a.prepared,a.output_dir)
