"""Synthetic audit fixtures and optional original EP06 evidence integration test."""
import json
from pathlib import Path
from zipfile import ZipFile

import pytest
from thermoscene import building_verification as v


def encoded(value):
    return json.dumps(value, allow_nan=False).encode()


def synthetic_archive(path, mutate=None):
    """Schema fixture only: these are not physical benchmark results."""
    contract = encoded({'status':'PASS_equivalent_network_contract_not_EnergyPlus_validation'})
    payload = {v.CONTRACT: contract}
    for suffix in v.RUNNERS:
        payload[f'validation/energyplus/run_ep06{suffix}.py'] = b'# synthetic test fixture\n'
    manifest = {'contract_sha256': v.digest(contract), 'status': {}}
    reports = {}
    for stage, filename in v.REPORTS.items():
        report = {'contract_sha256': v.digest(contract), 'version':'synthetic version'}
        if stage.startswith('D'):
            report['weather'] = {'epw_sha256':'a'*64}
        if stage in v.NUMERIC_COUNTS:
            keys = sorted(v.ANNUAL_ENERGY_KEYS) if stage == 'D3B' else []
            keys += [f'm{i}' for i in range(v.NUMERIC_COUNTS[stage]-len(keys))]
            report['limits'] = dict.fromkeys(keys, 1.)
        units = {}
        for name in sorted(v.CASE_NAMES.get(stage, {'annual'})):
            case = {}
            if stage in v.NUMERIC_COUNTS:
                case['metrics'] = dict.fromkeys(keys, 0.)
                if (stage=='C2' and name=='night_setback_17') or stage=='C2-diagnostics' or stage=='D3B':
                    case['metrics']['m0'] = 2.
                case['checks'] = {k:val <= 1. for k,val in case['metrics'].items()}
                if stage in ('B','C1','C2','C2-diagnostics'):
                    case['checks']['nonnegative_heating' if stage=='B' else 'nonnegative_heat'] = True
                case['passed'] = all(case['checks'].values())
            units[name] = case
        if stage in v.CASE_NAMES:
            report['cases'] = units
            if stage not in v.DIAGNOSTICS:
                report['passed'] = all(c['passed'] for c in units.values())
        else:
            report.update(units['annual'])
        if stage=='D3B':
            report.update(annual_energy_checks={k:True for k in v.ANNUAL_ENERGY_KEYS}, annual_energy_passed=True,
                          annual_metrics_passed=False, transient_limits=dict.fromkeys(('air_hourly_K','zone_hourly_heat_W','building_hourly_heat_W'),1.),
                          transient_metrics=dict.fromkeys(('air_hourly_K','zone_hourly_heat_W','building_hourly_heat_W'),2.),
                          transient_checks=dict.fromkeys(('air_hourly_K','zone_hourly_heat_W','building_hourly_heat_W'),False),
                          transient_passed=False, comparison_passed=False, reference_refinement={'passed':True})
        reports[stage] = report
    if mutate:
        mutate(reports)
    for stage, report in reports.items():
        p = 'validation/energyplus/synthetic/'+v.REPORTS[stage]
        payload[p] = encoded(report)
        manifest['status'][stage] = dict(report=p, passed=report.get('passed'), checks=report.get('checks'),
                                         transient_checks=report.get('transient_checks'),
                                         case_status={k:c.get('passed') for k,c in report.get('cases',{}).items()})
    manifest['sha256'] = {k:v.digest(data) for k,data in payload.items()}
    with ZipFile(path,'w') as z:
        for k,data in payload.items():
            z.writestr(k,data)
        z.writestr('manifest.json',encoded(manifest))
    return path


def test_valid_fixture(tmp_path):
    r=v.audit_archive(synthetic_archive(tmp_path/'e.zip'))
    assert r['scalar_checks_recomputed']==164
    assert r['recorded_only_boolean_checks']==10
    assert r['payload_count']==26 and r['report_count']==12
    assert r['reports']['C2']['status']=='FAIL'
    assert r['reports']['D3B']['status']=='FAIL'
    assert r['reports']['D3B']['cases'][0]['annual_energy_passed'] is True
    assert r['reports']['C2-diagnostics']['status']=='DIAGNOSTIC'


@pytest.mark.parametrize('bad', [True, -1, float('inf'), float('nan'), '0'])
def test_invalid_scalar(bad):
    with pytest.raises(ValueError):
        v.evaluate_checks({'x':bad},{'x':1},{'x':True},'test')


def test_inclusive_threshold():
    assert v.evaluate_checks({'x':1},{'x':1},{'x':True},'test')[0]['passed']


@pytest.mark.parametrize('mutate', [
    lambda r:r['D1']['checks'].update(m0=False),
    lambda r:r['D1'].update(passed=False),
    lambda r:r['D2A'].update(contract_sha256='0'*64),
    lambda r:r['D2B']['weather'].update(epw_sha256='b'*64),
    lambda r:r['D3B'].update(annual_energy_passed=False),
    lambda r:r['D3B'].update(transient_passed=True),
    lambda r:r['C2']['cases'].pop('night_setback_17'),
    lambda r:r['D1']['limits'].pop('m0'),
])
def test_rehashed_inconsistency(tmp_path, mutate):
    with pytest.raises(ValueError):
        v.audit_archive(synthetic_archive(tmp_path/'e.zip',mutate))


def test_wrong_archive_hash(tmp_path):
    with pytest.raises(ValueError,match='Archive SHA-256 mismatch'):
        v.audit_archive(synthetic_archive(tmp_path/'e.zip'),'0'*64)


def test_changed_payload(tmp_path):
    p=synthetic_archive(tmp_path/'e.zip')
    q=tmp_path/'altered.zip'
    with ZipFile(p) as original, ZipFile(q,'w') as altered:
        for n in original.namelist():
            altered.writestr(n,b'changed' if n==v.CONTRACT else original.read(n))
    with pytest.raises(ValueError,match='Payload SHA-256 mismatch'):
        v.audit_archive(q)


def test_duplicate_members(tmp_path):
    p=synthetic_archive(tmp_path/'e.zip')
    with pytest.warns(UserWarning,match='Duplicate name'):
        with ZipFile(p,'a') as z:
            z.writestr('manifest.json','{}')
    with pytest.raises(ValueError,match='duplicate'):
        v.audit_archive(p)


@pytest.mark.parametrize('value', [b'{"a":1,"a":2}',b'{"a":NaN}',b'{"a":Infinity}'])
def test_strict_json(value):
    with pytest.raises(ValueError):
        v.decode(value)


def test_cli_and_no_overwrite(tmp_path):
    p=synthetic_archive(tmp_path/'e.zip')
    out=tmp_path/'result.json'
    args=['--evidence',str(p),'--output',str(out)]
    v.main(args)
    before=out.read_bytes()
    assert json.loads(before)['audit_status']=='PASS'
    with pytest.raises(SystemExit) as exc:
        v.main(args)
    assert exc.value.code==2 and out.read_bytes()==before


def test_original_archive_if_available():
    path=Path(__file__).resolve().parents[1]/'EP06_evidence.zip'
    if not path.exists():
        pytest.skip('Original evidence archive is optional and not tracked')
    r=v.audit_archive(path,v.ARCHIVE_SHA256)
    assert r['external_hash_checked']
    assert r['scalar_checks_recomputed']==164
    assert r['reports']['D3B']['cases'][0]['annual_energy_passed']
    assert not r['reports']['D3B']['cases'][0]['transient_passed']
    assert r['reports']['D3B']['cases'][0]['reference_refinement_recorded']
    assert sum(x['status']=='PASS' for x in r['reports'].values())==6
