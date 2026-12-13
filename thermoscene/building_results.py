"""Versioned exports for civilian building sensible-energy simulations.

The archive contains interval means for power, endpoint temperatures, signed
energy integrals, and provenance. Calendar labels are nominal local standard
 time (2001), not actual observation timestamps. No simulation physics changes.
"""
import argparse
import csv
from dataclasses import asdict
from datetime import datetime, timedelta
import hashlib
import io
import json
from pathlib import Path
import platform
import tempfile
import zipfile

import numpy as np
import scipy
from . import building_simulation as sim
from .building_weather import load_weather

SCHEMA_VERSION = 1
MODULES = ('building_network', 'building_transient', 'building_weather',
           'building_control', 'building_air_exchange', 'building_simulation', 'building_results')
PAYLOAD = {'summary.json', 'intervals.csv', 'zones.csv', 'monthly.csv'}


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _json(obj):
    return (json.dumps(obj, indent=2, allow_nan=False, sort_keys=True)+'\n').encode('utf-8')


def _csv(header, rows):
    stream = io.StringIO(newline='')
    writer = csv.writer(stream, lineterminator='\n')
    writer.writerow(header)
    writer.writerows(rows)
    return stream.getvalue().encode('utf-8')


def _validate(r):
    if not isinstance(r, sim.SimulationResult):
        raise ValueError('Expected SimulationResult')
    n = len(r.zone_ids); k = len(r.outdoor_C); dt = r.config.dt_s
    if not n or not k or len(set(r.zone_ids)) != n or k % (3600//dt):
        raise ValueError('Invalid zone IDs or interval count')
    for arr, shape in ((r.air_end_C,(k,n)), (r.heating_W,(k,n)),
        (r.target_C,(k,n)), (r.endpoint_deficit_K,(k,n)),
        (r.energy_J,(k,len(sim.ENERGY_FIELDS))), (r.outdoor_C,(k,)),
        (r.ventilation_outdoor_C,(k,)), (r.volume_m3,(n,)),
        (r.initial_C,r.final_C.shape), (r.final_C,r.initial_C.shape)):
        if arr.shape != shape or not np.isfinite(arr).all():
            raise ValueError('Invalid result array shape or nonfinite value')
    if (r.heating_W < -1e-8).any() or (r.volume_m3 <= 0).any():
        raise ValueError('Invalid heating or volume')
    if not np.allclose(r.energy_J[:,0],r.heating_W.sum(1)*dt,rtol=1e-10,atol=.01):
        raise ValueError('Interval heating ledger mismatch')
    if not np.allclose(r.endpoint_deficit_K,np.maximum(r.target_C-r.air_end_C,0),rtol=0,atol=1e-8):
        raise ValueError('Endpoint deficit mismatch')
    residual = r.energy_J[:,2:].sum(1)-r.energy_J[:,:2].sum(1)
    if np.any(np.abs(residual)>np.maximum(.01,1e-9*np.abs(r.energy_J).sum(1))):
        raise ValueError('Interval energy ledger does not close')
    return k,n


def export_results(r, output, *, provenance=None):
    """Write new ZIP only; never overwrite. Verify before publishing to path."""
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    k,n = _validate(r); dt = r.config.dt_s
    summary = r.summary()
    monthly = summary.get('monthly', [])
    fields = [f[:-2]+'_kWh' for f in sim.ENERGY_FIELDS]
    if monthly:
        for key in fields:
            if not np.isclose(sum(m[key] for m in monthly),summary[key],rtol=1e-10,atol=1e-7):
                raise ValueError('Monthly energy ledger mismatch')
    meta = dict(schema_version=SCHEMA_VERSION,
        scope='Equivalent civilian building sensible energy; not measured demand or equipment sizing',
        time_basis='Nominal local standard calendar 2001; interval start inclusive, end exclusive; endpoint temperatures at end',
        conventions={'temperature':'endpoint_C (not interval average)', 'heating':'interval mean W',
            'energy':'signed interval integral J; losses positive out of building; storage positive increase',
            'monthly':'only emitted for 8760-hour periods starting January 1'},
        config=asdict(r.config), zone_ids=list(r.zone_ids), zone_volume_m3=r.volume_m3.tolist(),
        interval_count=k, initial_state_C=r.initial_C.tolist(),final_state_C=r.final_C.tolist(),
        provenance=provenance or {}, summary=summary)
    t0=datetime(2001,1,1)
    def interval_rows():
        for i in range(k):
            yield (i, (t0+timedelta(seconds=i*dt)).isoformat(), (t0+timedelta(seconds=(i+1)*dt)).isoformat(),
                   dt, r.outdoor_C[i],r.ventilation_outdoor_C[i],r.heating_W[i].sum(),*r.energy_J[i])
    def zone_rows():
        for i in range(k):
            for j,z in enumerate(r.zone_ids):
                yield (i,z,r.air_end_C[i,j],r.target_C[i,j],r.endpoint_deficit_K[i,j],r.heating_W[i,j],r.heating_W[i,j]*dt)
    payload = {'summary.json':_json(meta),
        'intervals.csv':_csv(('interval_index','start_local_standard','end_local_standard','duration_s','envelope_outdoor_C','ventilation_outdoor_C','heating_mean_W',*sim.ENERGY_FIELDS),interval_rows()),
        'zones.csv':_csv(('interval_index','zone_id','air_endpoint_C','target_endpoint_C','endpoint_deficit_K','heating_mean_W','heating_J'),zone_rows()),
        'monthly.csv':_csv(('month',*fields),([m['month'],*(m[f] for f in fields)] for m in monthly))}
    manifest={'schema_version':SCHEMA_VERSION,'files':{name:{'sha256':_sha(data),'bytes':len(data)} for name,data in payload.items()}}
    output.parent.mkdir(parents=True,exist_ok=True)
    # Assemble and check in a temporary location; exclusive-create destination.
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        staged=Path(tmp)/'result.zip'
        with zipfile.ZipFile(staged,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for name,data in payload.items(): z.writestr(name,data)
            z.writestr('manifest.json',_json(manifest))
        verify_archive(staged)
        with output.open('xb') as f: f.write(staged.read_bytes())
    return meta


def verify_archive(path):
    """Verify expected members, CRC and recorded byte hashes; not authenticity."""
    with zipfile.ZipFile(path) as z:
        names=z.namelist()
        if len(names)!=len(set(names)) or set(names)!=PAYLOAD|{'manifest.json'} or z.testzip() is not None:
            raise ValueError('Unexpected, duplicate or corrupted archive member')
        m=json.loads(z.read('manifest.json'))
        if m['schema_version']!=SCHEMA_VERSION or set(m['files'])!=PAYLOAD:
            raise ValueError('Invalid manifest')
        for name,expected in m['files'].items():
            data=z.read(name)
            if expected != {'sha256':_sha(data),'bytes':len(data)}:
                raise ValueError(f'Checksum mismatch: {name}')
        return json.loads(z.read('summary.json'))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('contract','weather','config','output'):
        p.add_argument('--'+name,required=True,type=Path)
    p.add_argument('--bim',type=Path)
    p.add_argument('--expected-station')
    p.add_argument('--expected-epw-sha256')
    p.add_argument('--previous-ventilation-C',type=float)
    a=p.parse_args(argv)
    if a.output.exists(): p.error('Output exists; choose a new path')
    raw=a.config.read_bytes(); cfg=sim.SimulationConfig.from_dict(json.loads(raw.decode('utf-8-sig')))
    net,vol,area,bim_sha=sim.load_inputs(a.contract,a.bim)
    w=load_weather(a.weather,expected_station=a.expected_station,expected_epw_sha256=a.expected_epw_sha256)
    r=sim.simulate(net,vol,w.dry_bulb_C,cfg,area_m2_by_zone=area,previous_ventilation_C=a.previous_ventilation_C)
    previous=a.previous_ventilation_C
    if cfg.ventilation_forcing=='minute_endpoint_mean' and cfg.initialization=='periodic': previous=float(w.dry_bulb_C[-1])
    provenance=dict(config_sha256=_sha(raw),contract_sha256=net.source_sha256,bim_sha256=bim_sha,
        weather={k:v for k,v in vars(w).items() if k!='dry_bulb_C'},effective_previous_ventilation_C=previous,
        software={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
        'module_sha256':{m:_sha(Path(__file__).with_name(m+'.py').read_bytes()) for m in MODULES}})
    meta=export_results(r,a.output,provenance=provenance)
    print(json.dumps({k:v for k,v in meta['summary'].items() if k!='monthly'},indent=2,allow_nan=False))
    print('Verified archive:',a.output)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
