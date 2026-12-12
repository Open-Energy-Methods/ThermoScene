"""Standalone cell-centred finite-volume verification for building wall conduction.

Usage: python benchmark_building_slab_fvm.py output.json
SI units, unit face area. Constant properties, no sources, fixed reservoir
 temperatures, optional positive surface-film resistances. Not a calibrated BIM model.
"""
import argparse
import json
from pathlib import Path
import numpy as np


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def slab(dx, k, rho, cp, films=(0.0, 0.0)):
    """Return cell capacities, internal/boundary conductances per m2 and K matrix."""
    dx, k, rho, cp = (np.asarray(v, dtype=float) for v in (dx, k, rho, cp))
    n = len(dx)
    require(n >= 1 and all(v.shape == (n,) and np.all(np.isfinite(v)) and np.all(v > 0)
                           for v in (dx, k, rho, cp)), 'Invalid cell properties')
    require(len(films) == 2 and np.all(np.isfinite(films)) and min(films) >= 0,
            'Invalid film resistances')
    half = dx / (2 * k)
    g = 1 / np.r_[half[0] + films[0], half[:-1] + half[1:], half[-1] + films[1]]
    c = dx * rho * cp
    K = np.diag(g[:-1] + g[1:])
    if n > 1:
        K += np.diag(-g[1:-1], 1) + np.diag(-g[1:-1], -1)
    return c, g, K


def forcing(g, left, right):
    b = np.zeros(len(g) - 1)
    b[0] += g[0] * left
    b[-1] += g[-1] * right
    return b


def steady(g, K, left, right):
    return np.linalg.solve(K, forcing(g, left, right))


def exact_discrete(c, g, K, left, right, initial, duration):
    # Similarity transform to a symmetric negative-definite evolution operator.
    eq = steady(g, K, left, right)
    root = np.sqrt(c)
    lam, V = np.linalg.eigh(-K / np.outer(root, root))
    return eq + (V @ (np.exp(lam * duration) * (V.T @ (root * (initial - eq))))) / root


def backward_euler(c, g, K, left, right, initial, duration, dt):
    steps = int(round(duration / dt))
    require(steps > 0 and np.isclose(steps * dt, duration, rtol=0, atol=1e-8),
            'Duration must be a positive integer multiple of dt')
    # Factor the constant tridiagonal matrix once, then apply Thomas sweeps.
    diag = c / dt + np.diag(K)
    off = np.diag(K, 1).copy()
    piv = diag.copy()
    for i in range(1, len(c)):
        piv[i] -= off[i-1] ** 2 / piv[i-1]
    b = forcing(g, left, right)
    T = np.asarray(initial, dtype=float).copy()
    integrated = 0.0
    max_step_residual = 0.0
    abs_exchange = 0.0
    for _ in range(steps):
        rhs = c / dt * T + b
        for i in range(1, len(c)):
            rhs[i] -= off[i-1] / piv[i-1] * rhs[i-1]
        new = rhs.copy()
        new[-1] /= piv[-1]
        for i in range(len(c)-2, -1, -1):
            new[i] = (new[i] - off[i] * new[i+1]) / piv[i]
        qleft = g[0] * (left - new[0])
        qright = g[-1] * (right - new[-1])
        transfer = dt * (qleft + qright)
        max_step_residual = max(max_step_residual, abs(c @ (new - T) - transfer))
        integrated += transfer
        abs_exchange += dt * (abs(qleft) + abs(qright))
        T = new
    change = float(c @ (T - initial))
    residual = float(change - integrated)
    return T, {'stored_energy_change_J_m2': change, 'boundary_energy_into_slab_J_m2': integrated,
               'energy_residual_J_m2': residual, 'max_step_residual_J_m2': max_step_residual,
               'relative_energy_residual': abs(residual) / max(1.0, abs_exchange)}


def uniform(n, length, k, rho, cp, films=(0., 0.)):
    dx = np.full(n, length/n)
    return slab(dx, np.full(n,k), np.full(n,rho), np.full(n,cp), films)


def run():
    # Illustrative cast-lightweight-concrete scenario used in prior building work;
    # not independently identified physical properties of the FZK-Haus wall.
    L, k, rho, cp = .3, .38, 1200., 1000.
    alpha = k / (rho * cp)
    tests = {}
    def check(name, cond):
        require(cond, name + ' failed')
        tests[name] = 'PASS'
    left, right = 20., 0.
    films = (.13,.04)
    c,g,K = uniform(20,L,k,rho,cp,films)
    T = steady(g,K,left,right)
    q = (left-right)/(sum(films)+L/k)
    x = (np.arange(20)+.5)*L/20
    analytic = left - q*(films[0]+x/k)
    flux = g * (np.r_[left,T]-np.r_[T,right])
    check('homogeneous_steady_temperature_and_flux', np.max(np.abs(T-analytic))<1e-10 and np.max(np.abs(flux-q))<1e-10)
    # Two distinct illustrative layers, interfaces exactly aligned with cell faces.
    dx = np.r_[np.full(8,.2/8),np.full(4,.1/4)]
    ks = np.r_[np.full(8,.38),np.full(4,.04)]
    c2,g2,K2=slab(dx,ks,np.full(12,1200.),np.full(12,1000.),films)
    T2=steady(g2,K2,left,right)
    q2=(left-right)/(sum(films)+sum(dx/ks))
    flux2=g2*(np.r_[left,T2]-np.r_[T2,right])
    check('two_layer_series_resistance',np.max(np.abs(flux2-q2))<1e-10)
    # One cell exercises both boundary contributions to the same equation.
    c1,g1,K1=uniform(1,L,k,rho,cp)
    check('single_cell_boundary_forcing',abs(steady(g1,K1,20.,0.)[0]-10)<1e-12)
    hold,hold_balance=backward_euler(c,g,K,left,right,T,3600.,60.)
    check('steady_state_preservation',np.max(np.abs(hold-T))<1e-10)
    duration=0.1*L**2/alpha
    spatial=[]
    for n in (10,20,40,80):
        cn,gn,Kn=uniform(n,L,k,rho,cp)
        xn=(np.arange(n)+.5)*L/n
        # Exact continuum cell averages for a sine perturbation with fixed ends.
        initial=20.+10.*np.sin(np.pi*xn/L)*np.sinc(1/(2*n))
        ref=20.+(initial-20.)*np.exp(-alpha*np.pi**2*duration/L**2)
        final=exact_discrete(cn,gn,Kn,20.,20.,initial,duration)
        spatial.append({'cells':n,'dx_m':L/n,'max_error_K':float(np.max(np.abs(final-ref)))})
    for prev,cur in zip(spatial,spatial[1:]):
        cur['observed_order']=float(np.log2(prev['max_error_K']/cur['max_error_K']))
    check('second_order_spatial_convergence',all(1.9<r['observed_order']<2.1 for r in spatial[1:]))
    n=40
    cn,gn,Kn=uniform(n,L,k,rho,cp)
    xn=(np.arange(n)+.5)*L/n
    initial=20.+10.*np.sin(np.pi*xn/L)*np.sinc(1/(2*n))
    reference=exact_discrete(cn,gn,Kn,20.,20.,initial,duration)
    temporal=[]
    for steps in (20,40,80,160):
        final,balance=backward_euler(cn,gn,Kn,20.,20.,initial,duration,duration/steps)
        temporal.append({'steps':steps,'dt_s':duration/steps,'max_error_K':float(np.max(np.abs(final-reference))),**balance})
    for prev,cur in zip(temporal,temporal[1:]):
        cur['observed_order']=float(np.log2(prev['max_error_K']/cur['max_error_K']))
    check('first_order_temporal_convergence',all(.9<r['observed_order']<1.1 for r in temporal[1:]))
    check('transient_energy_conservation',all(r['relative_energy_residual']<1e-10 for r in temporal))
    check('passive_temperature_bounds',np.all(final>=20.-1e-10) and np.all(final<=initial.max()+1e-10))
    return {'scope':'Standalone one-dimensional building-construction numerical verification; not FZK-Haus validation.',
            'numpy_version':np.__version__,'illustrative_properties':{'length_m':L,'conductivity_W_mK':k,'density_kg_m3':rho,'specific_heat_J_kgK':cp,'diffusivity_m2_s':alpha},
            'steady':{'surface_film_resistances_m2K_W':list(films),'reservoir_temperatures_C':[left,right],'U_W_m2K':q/(left-right),'flux_W_m2':q,'two_layer_flux_W_m2':q2,'max_temperature_error_K':float(np.max(np.abs(T-analytic)))},
            'transient_duration_s':duration,'spatial_convergence':spatial,'temporal_convergence':temporal,'tests':tests,
            'limitations':['Constant properties; planar one-dimensional conduction only.','No material identification, calibration, whole-building integration, or experimental validation.','Exact discrete reference isolates time error; analytical continuum cell averages isolate spatial error.']}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    result=run()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('Verification tests:',len(result['tests']))
    print(f"Steady U: {result['steady']['U_W_m2K']:.9f} W/m2K | heat flux: {result['steady']['flux_W_m2']:.9f} W/m2")
    for r in result['spatial_convergence']:
        print(f"Spatial: N={r['cells']} | error={r['max_error_K']:.9g} K | order={r.get('observed_order',float('nan')):.4f}")
    for r in result['temporal_convergence']:
        print(f"Temporal: dt={r['dt_s']:.6f} s | error={r['max_error_K']:.9g} K | order={r.get('observed_order',float('nan')):.4f} | energy residual={r['energy_residual_J_m2']:.3e} J/m2")
    print('Saved:',args.output)

if __name__=='__main__':
    main()
