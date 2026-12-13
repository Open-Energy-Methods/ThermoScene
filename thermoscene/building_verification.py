"""Read-only EP06 archived comparison audit; never executes EnergyPlus or archived code."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
from zipfile import BadZipFile, ZipFile

CONTRACT = 'validation/energyplus/EP06_network_contract.json'
ARCHIVE_SHA256 = '05830a60b5a090ad1654df2a10851b04e82d2134196b4876de48a684a85f7375'
REPORTS = {
    'B': 'ep06b_report.json', 'C1': 'ep06c_periodic_report.json',
    'C2': 'ep06c_setback_report.json', 'C2-diagnostics': 'diagnostics_report.json',
    'C2-replay': 'surface_replay_report.json', 'C2-lag': 'surface_lag_report.json',
    'C2-closeout': 'lag_closeout_report.json', 'D1': 'ep06d1_report.json',
    'D2A': 'ep06d2a_report.json', 'D2B': 'ep06d2b_report.json',
    'D3A': 'ep06d3a_report.json', 'D3B': 'ep06d3b_report.json',
}
RUNNERS = ('a_network', 'b_steady', 'c_periodic', 'c_setback',
           'c_setback_diagnostics', 'c_surface_replay', 'c_surface_lag',
           'c_lag_closeout', 'd1_annual_fixed', 'd2a_annual_heating',
           'd2b_annual_ventilation', 'd3a_annual_internal_gains', 'd3b_annual_setback')
CASE_NAMES = {
    'B': {'reference_20_0_10', 'colder_20_minus10_5', 'mixed_zone_setpoints'},
    'C1': {'reference_20_0_10', 'mixed_zone_setpoints'},
    'C2': {'constant_20', 'night_setback_17'},
    **{k: {'baseline', 'analytical_air', 'fine_condfd'} for k in
       ('C2-diagnostics', 'C2-replay', 'C2-lag', 'C2-closeout')},
}
NUMERIC_COUNTS = {'B': 12, 'C1': 11, 'C2': 9, 'C2-diagnostics': 9,
                  'D1': 7, 'D2A': 9, 'D2B': 13, 'D3A': 14, 'D3B': 15}
DIAGNOSTICS = {'C2-diagnostics', 'C2-replay', 'C2-lag', 'C2-closeout'}
ANNUAL_ENERGY_KEYS = {'annual_heat_relative', 'monthly_heat_relative_with_10kWh_floor',
                      'zone_annual_heat_relative', 'annual_boundary_balance_relative',
                      'ventilation_net_relative'}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f'Duplicate JSON key: {key}')
        result[key] = value
    return result


def _bad_constant(value):
    raise ValueError(f'Non-finite JSON constant: {value}')


def decode(data):
    return json.loads(data, object_pairs_hook=_pairs, parse_constant=_bad_constant)


def nonnegative_number(value):
    return type(value) in (float, int) and math.isfinite(value) and value >= 0


def _bool_map(value, label):
    require(isinstance(value, dict) and value and all(type(v) is bool for v in value.values()),
            f'{label}: expected nonempty Boolean map')
    return value


def evaluate_checks(metrics, limits, checks, label, allowed_extra=()):
    """Re-evaluate stored scalar errors against stored upper limits, not raw outputs."""
    _bool_map(checks, label)
    require(isinstance(metrics, dict) and isinstance(limits, dict) and limits,
            f'{label}: missing metrics or limits')
    require(set(metrics) == set(limits), f'{label}: metric/limit keys differ')
    require(set(checks) == set(limits) | set(allowed_extra), f'{label}: check keys differ')
    rows = []
    for key in sorted(limits):
        value, limit = metrics[key], limits[key]
        require(nonnegative_number(value) and nonnegative_number(limit),
                f'{label}/{key}: invalid scalar error or limit')
        passed = value <= limit
        require(checks[key] is passed, f'{label}/{key}: recorded acceptance disagrees')
        rows.append(dict(metric=key, value=value, upper_limit=limit, passed=passed))
    return rows


def audit_archive(path, expected_sha256=None):
    """Validate the EP06 evidence schema, hashes, numeric decisions and aggregate flags."""
    path = Path(path)
    require(path.stat().st_size <= 64 * 1024**2, 'Archive exceeds size bound')
    archive_sha = digest(path.read_bytes())
    if expected_sha256 is not None:
        require(archive_sha == expected_sha256.lower(), 'Archive SHA-256 mismatch')
    with ZipFile(path) as z:
        infos = z.infolist()
        names = [i.filename for i in infos]
        require(len(names) == len(set(names)) == 27, 'Unexpected or duplicate archive members')
        require(sum(i.file_size for i in infos) <= 64 * 1024**2, 'Expanded archive exceeds size bound')
        for i in infos:
            p = PurePosixPath(i.filename)
            require(not i.is_dir() and not p.is_absolute() and '..' not in p.parts
                    and '\\' not in i.filename and ':' not in i.filename
                    and str(p) == i.filename, 'Unsafe archive member')
        manifest = decode(z.read('manifest.json'))
        hashes, entries = manifest['sha256'], manifest['status']
        require(set(entries) == set(REPORTS), 'Missing or unexpected report identifier')
        require(set(hashes) == set(names) - {'manifest.json'}, 'Manifest inventory mismatch')
        report_paths = {k: entries[k]['report'] for k in REPORTS}
        require(len(set(report_paths.values())) == 12, 'Repeated report path')
        for k, p in report_paths.items():
            require(p.startswith('validation/energyplus/') and PurePosixPath(p).name == REPORTS[k],
                    f'{k}: unexpected report path')
        expected = {CONTRACT, *report_paths.values(),
                    *(f'validation/energyplus/run_ep06{s}.py' for s in RUNNERS)}
        require(set(hashes) == expected, 'Unexpected evidence payloads')
        for p, sha in hashes.items():
            require(digest(z.read(p)) == sha, f'Payload SHA-256 mismatch: {p}')
        contract_sha = hashes[CONTRACT]
        require(manifest['contract_sha256'] == contract_sha, 'Manifest contract mismatch')
        contract = decode(z.read(CONTRACT))
        require(contract['status'] == 'PASS_equivalent_network_contract_not_EnergyPlus_validation',
                'Unexpected contract status')
        results = {}
        numeric_count = recorded_only = 0
        weather_hashes, versions = set(), set()
        for stage, report_path in report_paths.items():
            report = decode(z.read(report_path))
            entry = entries[stage]
            require(report['contract_sha256'] == contract_sha, f'{stage}: report contract mismatch')
            if 'weather' in report:
                weather_hashes.add(report['weather']['epw_sha256'])
            if 'version' in report:
                versions.add(report['version'])
            cases = report.get('cases', {})
            require(set(cases) == CASE_NAMES.get(stage, set()), f'{stage}: case inventory mismatch')
            require(entry['case_status'] == {k: v.get('passed') for k,v in cases.items()},
                    f'{stage}: manifest case flags disagree')
            require(entry['passed'] is report.get('passed') and entry['checks'] == report.get('checks')
                    and entry['transient_checks'] == report.get('transient_checks'),
                    f'{stage}: manifest flags disagree')
            stage_rows = []
            units = cases.items() if cases else [('annual', report)]
            for name, case in units:
                if stage not in NUMERIC_COUNTS:
                    continue
                limits = report['limits']
                require(len(limits) == NUMERIC_COUNTS[stage], f'{stage}: unexpected limit count')
                extra = ('nonnegative_heating',) if stage == 'B' else (
                    ('nonnegative_heat',) if stage in ('C1','C2','C2-diagnostics') else ())
                rows = evaluate_checks(case['metrics'], limits, case['checks'], f'{stage}/{name}', extra)
                numeric_count += len(rows)
                recorded_only += len(extra)
                passed = all(case['checks'].values())
                result = dict(case=name, numeric_checks=rows,
                              recorded_only_checks={k:case['checks'][k] for k in extra})
                if stage == 'D3B':
                    require(set(report['transient_limits']) == {'air_hourly_K','zone_hourly_heat_W','building_hourly_heat_W'},
                            'D3B: transient limits missing')
                    transient = evaluate_checks(report['transient_metrics'], report['transient_limits'],
                                                report['transient_checks'], stage+'/transient')
                    numeric_count += len(transient)
                    energy = {k:case['checks'][k] for k in ANNUAL_ENERGY_KEYS}
                    require(report['annual_energy_checks'] == energy and report['annual_energy_passed'] is all(energy.values()),
                            'D3B: annual energy status disagrees')
                    require(report['annual_metrics_passed'] is passed, 'D3B: annual metrics status disagrees')
                    transient_pass = all(r['passed'] for r in transient)
                    require(report['transient_passed'] is transient_pass, 'D3B: transient status disagrees')
                    comparison = passed and transient_pass
                    require(report['comparison_passed'] is comparison, 'D3B: comparison status disagrees')
                    refinement = report['reference_refinement']['passed']
                    require(type(refinement) is bool, 'D3B: invalid refinement flag')
                    passed = comparison and refinement
                    result.update(transient_checks=transient, annual_energy_passed=all(energy.values()),
                                  annual_metrics_passed=report['annual_metrics_passed'],
                                  transient_passed=transient_pass, reference_refinement_recorded=refinement)
                require(case['passed'] is passed, f'{stage}/{name}: aggregate status disagrees')
                result['passed'] = passed
                stage_rows.append(result)
            if cases and stage not in DIAGNOSTICS:
                require(report['passed'] is all(c['passed'] for c in cases.values()), f'{stage}: aggregate case status disagrees')
            status = 'DIAGNOSTIC' if stage in DIAGNOSTICS else ('PASS' if report['passed'] else 'FAIL')
            results[stage] = dict(status=status, report=report_path, cases=stage_rows)
        require(numeric_count == 164 and recorded_only == 10, 'Unexpected acceptance-check count')
        require(len(weather_hashes) == 1 and len(versions) == 1, 'Weather or EnergyPlus version mismatch')
        require(results['C2']['status'] == 'FAIL' and results['D3B']['status'] == 'FAIL',
                'Historical setback failures must be preserved in this evidence schema')
        return dict(audit_status='PASS', scope='Archived EP06 report consistency; no simulation rerun',
                    archive_sha256=archive_sha, external_hash_checked=expected_sha256 is not None,
                    contract_sha256=contract_sha, weather_epw_sha256=next(iter(weather_hashes)),
                    energyplus_version=next(iter(versions)), payload_count=len(hashes),
                    report_count=len(results), scalar_checks_recomputed=numeric_count,
                    recorded_only_boolean_checks=recorded_only, reports=results,
                    limitations=['Stored metrics and thresholds, not recomputation from raw simulation outputs.',
                                 'Nonnegative heating flags and D3B refinement flag are recorded only.',
                                 'Diagnostics do not qualify failed comparisons.',
                                 'Equivalent-network comparison is not measured building validation.'])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--evidence', required=True, type=Path)
    p.add_argument('--expected-sha256')
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args(argv)
    try:
        result = audit_archive(args.evidence, args.expected_sha256)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open('x', encoding='utf-8') as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write('\n')
    except (ValueError, KeyError, TypeError, OSError, RuntimeError, BadZipFile) as exc:
        p.error(str(exc))
    print('Evidence audit:', result['audit_status'])
    print('Payloads:', result['payload_count'], 'Reports:', result['report_count'],
          'Scalar checks:', result['scalar_checks_recomputed'])
    for stage, report in result['reports'].items():
        print(stage, report['status'])
    print('Saved:', args.output)


if __name__ == '__main__':
    main()
