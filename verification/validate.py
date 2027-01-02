"""Validate the recorded run inventory, checked sources and standalone package.

Use CPython 3.12. This checks scope and file consistency. To repeat the
numerical tests run python -B replay/verify.py from the repository root.
"""
import csv
from hashlib import sha256
import json
from pathlib import Path
import runpy
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EXTRA = [
    'coverage/test_inventory.py', 'coverage/gallery.py', 'coverage/findings.py',
    'coverage/rebuilds.py', 'coverage/test_graphics.py', 'coverage/proof_geometry.py',
    'test_redraw_inputs.py', 'compare_versions.py', 'value_table.py',
]


def need(ok, label):
    if not ok:
        raise ValueError(label)


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def package(replay, root, info):
    quick = root/'quickstart'
    path = quick/'six-examples.zip'
    need(info['sha256'] == digest(path), 'ZIP digest')
    spec = json.loads((replay/'example-files.json').read_bytes())
    geometry = runpy.run_path(str(replay/'example_geometry.py'))
    entries = set()
    for paper, rec in spec.items():
        for cat in ['python_sources','numerical_inputs']:
            for original, want in rec[cat].items():
                key = geometry['EXAMPLE'] if original == geometry['SOURCE'] else original
                need(digest(replay/key) == want, f'{paper} {original}')
                entries.add('replay/'+key)
    need(len(entries) == 68, 'example files')
    entries.update('replay/'+k for k in ['independent_examples.py','example-files.json',
                                        'requirements.txt','example_geometry.py'])
    docs = {'README.md':quick/'INSTRUCTIONS.md','report.py':quick/'report.py','LICENSE':root/'LICENSE'}
    entries.update(docs)
    with zipfile.ZipFile(path) as z:
        need(z.namelist() == ['six-examples/'+k for k in sorted(entries)], 'package inventory')
        need(len(entries) == info['members'] and z.testzip() is None, 'package CRC')
        for k in entries:
            if k in docs:
                data = docs[k].read_bytes().replace(b'\r\n',b'\n')
            else:
                data = (replay/k[7:]).read_bytes()
            need(data == z.read('six-examples/'+k), 'archived file '+k)
    need(set(info['solves']) == set(spec), 'six fresh solves')
    actual = json.loads((replay/'example-results.json').read_bytes())['examples']
    for paper, v in info['solves'].items():
        need(v['sources']==len(spec[paper]['python_sources']) and
             v['data']==len(spec[paper]['numerical_inputs']), 'solver inputs')
        need(v['equal'] and v['sources']==actual[paper]['sources'] and v['data']==actual[paper]['data'],
             'solver example '+paper)


def validate(replay=ROOT/'replay', root=ROOT, record=HERE/'checks.json'):
    info = json.loads(record.read_bytes())
    need(info['schema']=='six-study-run-index-1','schema')
    need(info['manifest_sha256']==digest(replay/'MANIFEST.json'), 'manifest version')
    verify = runpy.run_path(str(replay/'verify.py'))
    verify['inspect_files']()
    groups = {k:[p.relative_to(replay).as_posix()for p in dict.fromkeys(files)]
              for k,files in verify['CHECKS'].items()}
    need(len(groups)==6 and set(groups)==set(info['draw']['updates']), 'six studies')
    groups['shared'] = EXTRA
    records = info['groups']
    need(set(groups)==set(records),'verification sets')
    unique = {}
    for name, paths in groups.items():
        result = records[name]
        runs = result['isolated']
        need(len(paths) == len(set(paths)) == len(runs) and set(runs)==set(paths), 'program list '+name)
        for f, entry in runs.items():
            need(entry['code']==0 and entry['seconds']>=0 and entry['unittests']>=0,
                 'recorded status '+f)
            need(entry['sha256']==digest(replay/f), 'script digest '+f)
            need(unique.setdefault(f,entry['unittests'])==entry['unittests'], 'repeated test '+f)
        total = sum(v['unittests'] for v in runs.values())
        need(total==result['unittests'] and result['code']==0, 'isolated run '+name)
        regular = result['regular']
        expected = total + (0 if name=='shared' else records['shared']['isolated']['coverage/test_inventory.py']['unittests'])
        need(regular['code']==0 and regular['seconds']>=0 and regular['unittests']==expected,
             'standard run '+name)
    need(len(unique) == info['distinct_scripts'] and sum(unique.values())==info['unittests'],
         'distinct checks')
    with (replay/'coverage/geometry.csv').open(encoding='utf8',newline='')as f:
        rows = list(csv.DictReader(f))
    for k in ['charts','coordinate_checks','field_samples']:
        need(sum(int(v[k])for v in rows) == info['geometry'][k], k)
    redraw = info['draw']
    for k in ('figures','written','input','exact'):
        need(sum(v[k]for v in redraw['updates'].values())==redraw['totals'][k],'redraw '+k)
    need(redraw['totals']['figures']==75 and all(
         v['written']+v['input']==v['exact']for v in redraw['updates'].values()),'redraw totals')
    need(redraw['regular']['count']==6 and redraw['regular']['images']==82 and
         redraw['regular']['tables']==69, 'default figures')
    matlab = json.loads((replay/'matlab-record.json').read_bytes())
    need(matlab['checked']==6 and matlab['matlab']==info['matlab']['version'], 'MATLAB record')
    need(not redraw['later_file_changes'], 'redraw version')
    final = info['matlab']['final_checks']
    need(set(final) == set(verify['CHECKS']), 'final native scope')
    for name, result in final.items():
        need(result['checked'] == 1 and result['seconds'] > 0 and result['numbers'] > 0, name)
        need(result['max_absolute'] >= 0 and (not result['equal'] or result['max_absolute'] == 0), name)
    risks = info['matlab']['assigned_risk_check']
    witness = json.loads((replay/'origins/hotspot/risk-target/native.json').read_bytes())
    need(risks['counts'] == witness['count_evaluations'] == 6750, 'risk controls')
    need(len(risks['sha256']) == 87, 'risk source count')
    for name, h in risks['sha256'].items():
        need(name.startswith('origins/hotspot/') and '..' not in name and digest(replay/name) == h, name)
    package(replay, root, info['examples'])
    print(len(unique),'distinct scripts,',sum(unique.values()),'unittest cases,',
          len(rows),'groups of plot checks. Source ZIP agrees with the release.')
    print('Inventory verified. This command does not rerun experiments.')


if __name__=='__main__':
    validate()
