#!/usr/bin/env python3
"""Read-only EP07 freeze verification and local FZK-Haus source handoff. No solver runs."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile

PASS = 'PASS_G4_same_input_numerical_screen_accuracy_not_qualified'
PHASES = {'all':888, 'initialization':48, 'constant_30':168, 'ROLBS':360,
          'reinitialization':144, 'free_float_to_logged_end':168}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def filehash(path):
    with path.open('rb') as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def verify_comparison(report, house, kind, minutes, comparison, limits):
    require(set(comparison) == set(PHASES), 'Incomplete phase comparison')
    for phase, hours in PHASES.items():
        c = comparison[phase]
        require(c['intervals'] == hours*60//minutes and c['hours'] == hours,
                'Wrong comparison duration: '+phase)
        for key, limit in limits[kind].items():
            v = c[key]
            require(math.isfinite(v) and 0 <= v <= limit,
                    f'{house} {minutes} {kind} {phase} {key} exceeds gate')
            require(report['gates'][house][kind][phase][key] is True, 'Stored gate not true')
    require(report['comparisons'][house][kind] == comparison, 'Recomputed metrics differ')


def verify_ep07(repo, validation, archive):
    import qualify_ep07g4 as g4
    import qualify_ep07e3c_full as legacy
    import assess_ep07f_empirical as f1
    require(filehash(archive) == f1.ARCHIVE, 'Annex 58 source checksum mismatch')
    o = g4.inputs(validation)
    ident = legacy.identities(o)
    g3 = g4.load_g3(validation, ident)
    audit = validation/'audit'
    consolidated = read(audit/'Annex58_EP07G4A_consolidated.json')
    sh = filehash(Path(g4.__file__))
    require(consolidated['status'] == 'PASS_G4A_consolidation_accuracy_not_qualified'
            and consolidated['hours'] == 888 and consolidated['identity'] == g3[60]['identity']
            and consolidated['scoring_script_sha256'] == sh, 'Consolidated report lineage mismatch')
    result = {}
    for minutes in (60, 10):
        p = audit/f'Annex58_EP07G4_{minutes}min_numerical.json'
        d = read(p)
        require(d['status'] == PASS and d['hours'] == 888 and d['minutes'] == minutes,
                'Incomplete numerical qualification: '+str(p))
        source = g3[minutes]
        require(d['reference_identity'] == source['identity'] and d['qualification_script_sha256'] == sh
                and d['limits'] == g4.LIMITS, 'Numerical report lineage mismatch')
        refname = ('hourly' if minutes==60 else 'native10')+'_n16_transient'
        scorekey = 'G3B_hourly' if minutes==60 else 'G3B_native'
        refid = source['identity']
        refiner = {**refid, 'scripts': {**refid['scripts'], Path(g4.__file__).name: sh},
                   'integration':'G4_G3B_interval_checkpoint_v1', 'parent_integration':refid['integration']}
        result[str(minutes)] = {'report_sha256':filehash(p), 'houses':{}}
        for house in g4.HOUSES:
            cm, baseline = g4.case(validation, 'windows_g3b/'+refname, source, house, minutes)
            g4.g3check(cm, baseline)
            br = cm['report']
            require(br == d['reports'][house]['reference'] and br['sha256'] == d['prediction_sha256'][house]['reference']
                    and br['sha256'] == consolidated['prediction_sha256'][scorekey][house], 'Baseline lineage mismatch')
            require(set(d['gates'][house]) == {'mesh','tight'}, 'Missing qualification cases')
            result[str(minutes)]['houses'][house] = {'reference_sha256':br['sha256']}
            for kind in ('mesh','tight'):
                cfg = legacy.settings(32 if kind=='mesh' else 16, minutes,
                                      rtol=2e-8 if kind=='tight' else 2e-7)
                folder = validation/'qualification_g4'/f'{minutes}min_{kind}'/house
                rm, rows = legacy.read_case(folder, refiner, cfg, house, 888)
                g4.g3check(rm, rows)
                require(rm['report'] == d['reports'][house][kind] and rm['report']['sha256'] == d['prediction_sha256'][house][kind], 'Refinement lineage mismatch')
                comparison = g4.same_input_compare(baseline, rows, minutes)
                verify_comparison(d, house, kind, minutes, comparison, g4.LIMITS)
                result[str(minutes)]['houses'][house][kind] = {
                    'prediction_sha256':rm['report']['sha256'],
                    'max_over_phases':{key:max(v[key] for v in comparison.values()) for key in g4.LIMITS[kind]}}
                print(f'PASS verified cached {house} {minutes}min {kind}', flush=True)
    return {'status':'PASS_EP07_freeze_numerical_screen_only', 'hours_per_house':888,
            'reference_identity':g3[60]['identity'], 'source_archive_sha256':f1.ARCHIVE,
            'consolidated_sha256':filehash(audit/'Annex58_EP07G4A_consolidated.json'),
            'qualification':result, 'transfer_config':{'cells_per_layer':16,'rtol':2e-7,'preferred_forcing_minutes':10},
            'limitations':['No independent empirical accuracy gate; heating demand biased low.',
                           'Both experimental houses inspected during development.',
                           'No independent window or infrared measurements.',
                           'Frame and blind capacities and leakage allocation uncertain.',
                           'Native N2 mesh wall-flux screen has narrow margin.',
                           'Nonfatal SciPy BDF RuntimeWarning observed during N2 mesh runs; cause unresolved.',
                           'Qualification is specific to Annex 58; not transferable automatically to FZK-Haus.']}


def git(repo, *args):
    return subprocess.check_output(['git','-C',str(repo),*args], stderr=subprocess.STDOUT)


def collect(repo, ifc, validation, extra_audit):
    # Worktree bytes, including nonignored untracked geometry files. No raw benchmark archive or caches.
    candidates = git(repo, 'ls-files','-z','--cached','--others','--exclude-standard','--','geometry','unreal').decode('utf-8').split('\0')
    paths = {ifc.relative_to(repo).as_posix():ifc}
    for name in candidates:
        if not name:
            continue
        p = repo/name
        if p.suffix.lower() not in {'.py','.json','.csv','.md','.toml','.ifc','.cpp','.h','.cs','.uplugin','.uproject'}:
            continue
        if any(s.lower() in {'saved','intermediate','binaries','deriveddatacache','__pycache__','.venv'} for s in p.relative_to(repo).parts[:-1]):
            continue
        if p.suffix.lower()=='.ifc' and p.resolve()!=ifc:
            continue
        if p.is_file() and not p.is_symlink() and p.stat().st_size <= 10*1024*1024 and p.resolve().is_relative_to(repo):
            paths[name]=p
    for name in ('Annex58_EP07G4A_consolidated.json','Annex58_EP07G4_60min_numerical.json','Annex58_EP07G4_10min_numerical.json','Annex58_EP07G3B_60min.json','Annex58_EP07G3B_10min.json'):
        p=validation/'audit'/name
        paths[p.relative_to(repo).as_posix()]=p
    if extra_audit is not None:
        require(extra_audit.is_dir(), 'Unreal audit folder not found')
        for p in sorted(extra_audit.iterdir()):
            if p.is_file() and not p.is_symlink() and p.suffix.lower() in {'.csv','.json'} and p.stat().st_size <= 10*1024*1024:
                paths['unreal_audit/'+p.name]=p
    return paths


def pack(repo, paths, freeze, output):
    require(not output.exists(), 'Output already exists; choose a different --output')
    output.parent.mkdir(parents=True, exist_ok=True)
    # Read each file once; hash the actual archived bytes, not a separate read.
    files = {}
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        archive = Path(tmp)/'handoff.zip'
        with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for name,p in sorted(paths.items()):
                data=p.read_bytes();files[name]={'sha256':digest(data),'bytes':len(data)};z.writestr(name,data)
            manifest={'schema':'thermoscene.ep08a.handoff.v1', 'status':'EP08A_source_handoff_not_thermal_integration',
                      'git_head':git(repo,'rev-parse','HEAD').decode().strip(),
                      'git_branch':git(repo,'rev-parse','--abbrev-ref','HEAD').decode().strip(),
                      'freeze':freeze, 'files':files}
            z.writestr('EP08A_manifest.json',json.dumps(manifest,indent=2,allow_nan=False)+'\n')
        with zipfile.ZipFile(archive) as z:
            require(z.testzip() is None,'Archive CRC failure')
            require(all(digest(z.read(n))==m['sha256'] for n,m in files.items()), 'Archive digest mismatch')
        # Exclusive destination creation avoids replacing an existing handoff.
        with output.open('xb') as dest:
            try:
                import shutil
                with archive.open('rb') as src:
                    shutil.copyfileobj(src,dest)
            except BaseException:
                dest.close()
                output.unlink()
                raise
    print(f'PASS_EP08A_handoff_created: {len(files)} source/report files',flush=True)
    print('Saved:',output)


def self_test():
    limits={'mesh':{'metric':.05}}
    comp={k:{'intervals':v*6,'hours':v,'metric':.01} for k,v in PHASES.items()}
    report={'comparisons':{'N2':{'mesh':comp}},'gates':{'N2':{'mesh':{k:{'metric':True} for k in PHASES}}}}
    verify_comparison(report,'N2','mesh',10,comp,limits)
    comp['ROLBS']['metric']=.051
    try:verify_comparison(report,'N2','mesh',10,comp,limits)
    except ValueError:pass
    else:raise AssertionError('Failed phase gate accepted')
    with tempfile.TemporaryDirectory() as td:
        repo=Path(td);git(repo,'init','-q');git(repo,'-c','user.name=Fixture','-c','user.email=fixture@example.invalid','commit','--allow-empty','-qm','fixture')
        p=repo/'geometry/source/fixture.ifc';p.parent.mkdir(parents=True);p.write_text('fixture only')
        v=repo/'validation';(v/'audit').mkdir(parents=True)
        for name in ('Annex58_EP07G4A_consolidated.json','Annex58_EP07G4_60min_numerical.json','Annex58_EP07G4_10min_numerical.json','Annex58_EP07G3B_60min.json','Annex58_EP07G3B_10min.json'):(v/'audit'/name).write_text('{}')
        (repo/'geometry/script.py').write_text('# test')
        paths=collect(repo,p,v,None);out=repo/'handoff.zip';pack(repo,paths,{'fixture':True},out)
        with zipfile.ZipFile(out) as z:
            require('geometry/source/fixture.ifc' in z.namelist() and 'geometry/script.py' in z.namelist(),'Source omitted')
    print('PASS_EP08A_gate_and_archive_self_tests')


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--repo',type=Path,default=Path.cwd())
    a.add_argument('--ifc',type=Path,default=Path('geometry/source/AC20-FZK-Haus.ifc'))
    a.add_argument('--output',type=Path)
    a.add_argument('--unreal-audit',type=Path)
    a.add_argument('--self-test',action='store_true')
    args=a.parse_args()
    if args.self_test:self_test();return
    repo=args.repo.resolve();validation=repo/'validation/annex58/experiment1';archive=validation/'source/Supplementary_files.zip'
    ifc=(repo/args.ifc).resolve();require(ifc.is_file() and ifc.is_relative_to(repo),'Explicit local IFC file required inside repository')
    out=args.output.resolve() if args.output else repo.parent/'ThermoScene_EP08A_handoff.zip'
    require(not out.exists(),'Output already exists; choose a different --output')
    freeze=verify_ep07(repo,validation,archive)
    paths=collect(repo,ifc,validation,args.unreal_audit)
    pack(repo,paths,freeze,out)

if __name__=='__main__':main()
