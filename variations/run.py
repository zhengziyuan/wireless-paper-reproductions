"""Fresh parameter trials in the six wireless studies. Run with --list to start."""
import argparse
import csv
import io
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import audit_run as ar

BOOT = """
import json,sys
from pathlib import Path
third,base,study,xs,starts=sys.argv[1:]
assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
sys.path[:0]=[third,base]
import numpy,scipy
assert Path(scipy.__file__).resolve().is_relative_to(third)
assert Path(numpy.__file__).resolve().is_relative_to(base)
sys.path[:2]=[str(Path.cwd())]
import audit_run
audit_run.solve(study,json.loads(xs),starts=int(starts))
"""


def write(path,data):
    with path.open('xb') as stream:
        stream.write(data)


def run_one(study,values,out,*,starts=3):
    import numpy
    import scipy
    work = out/'inputs'/study
    work.mkdir(parents=True)
    allowed = {}
    for name,content in ar.files(study):
        path = work/name
        path.parent.mkdir(parents=True,exist_ok=True)
        write(path,content)
        allowed[name] = ar.digest(content)

    def confirm():
        names = {p.relative_to(work).as_posix() for p in work.rglob('*') if p.is_file()}
        ar.require(names==set(allowed),'unexpected input')
        ar.require(all(ar.digest(ar.read_bytes(work/p))==h for p,h in allowed.items()),
                   'working copy changed')
    confirm()
    roots = [str(Path(m.__file__).resolve().parents[1]) for m in (scipy,numpy)]
    command = [sys.executable,'-I','-S','-B','-X','utf8','-c',BOOT,*roots,study,json.dumps(values),str(starts)]
    p = subprocess.run(command,cwd=work,check=True,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE)
    confirm()
    data = ar.load(p.stdout)
    ar.validate(study,data,values)
    if study=='coop':
        ar.require(data['payload']['evidence']['starts']==starts,'requested AP-AO budget')
    return data


def table(data):
    dest = io.StringIO(newline='')
    w = csv.writer(dest,lineterminator='\n')
    w.writerow(['study','parameter','x','unit','method','metric','score_unit',
                'direct','best','difference','trained_at'])
    for study,d in data.items():
        for r in d['payload']['rows']:
            w.writerow([study,d['parameter'],r['x'],d['unit'],r['method'],d['metric'],
                        d['score_unit'],r['direct'],r['best'],r['best']-r['direct'],
                        ' '.join(map(str,r['origins']))])
    return dest.getvalue().encode('utf8')


def encode(q):
    return (json.dumps(q,separators=(',',':'),allow_nan=False)+'\n').encode('ascii')


def finish(out,data):
    hashes = {}
    for study,d in data.items():
        blob = encode(d)
        write(out/(study+'.json'),blob)
        hashes[study] = ar.digest(blob)
    b = table(data)
    write(out/'scores.csv',b)
    write(out/'index.json',encode(dict(studies=hashes,table=ar.digest(b))))


def check(folder):
    result = {}
    index = ar.load(ar.read_bytes(folder/'index.json'))
    keys = list(index['studies'])
    ar.require(set(index)=={'studies','table'} and keys and set(keys)<=set(ar.PAPERS),
               'result index')
    ar.require({f.name for f in folder.glob('*.json')}=={'index.json',*(k+'.json' for k in keys)},
               'result files')
    for study in keys:
        for _ in ar.files(study):
            pass
        b = ar.read_bytes(folder/(study+'.json'))
        ar.require(index['studies'][study]==ar.digest(b),'result hash '+study)
        data = ar.load(b)
        ar.validate(study,data)
        result[study] = data
    b = ar.read_bytes(folder/'scores.csv')
    ar.require(index['table']==ar.digest(b) and b==table(result),'score table')
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('study',nargs='?',choices=ar.PAPERS)
    actions = p.add_mutually_exclusive_group(required=True)
    actions.add_argument('--output',type=Path,help='new folder outside replay/ and variations/')
    actions.add_argument('--check',type=Path,help='verify an existing result using the standard library')
    actions.add_argument('--list',action='store_true')
    p.add_argument('--values',type=float,nargs='+',help='one to five increasing values for one study')
    args = p.parse_args()
    if not __debug__:
        p.error('enable Python assertions')
    if (args.study or args.values) and not args.output:
        p.error('choose a study or values only with --output')
    if args.values and not args.study:
        p.error('specify one study for --values')
    if args.list:
        for key in ar.PAPERS:
            m = ar.metadata(key)
            print(key,m.PARAMETER,m.UNIT,m.BOUNDS,'defaults',*m.DEFAULTS)
        return
    if args.check:
        data = check(args.check.resolve())
        n = sum(len(d['payload']['rows']) for d in data.values())
        print('Verified',len(data),'studies and',n,'score rows without running a solver.')
        return
    studies = [args.study] if args.study else list(ar.PAPERS)
    try:
        grids = {k:ar.grid(ar.metadata(k),args.values) for k in studies}
    except ValueError as exc:
        p.error(str(exc))
    out = args.output.resolve()
    if args.output.is_symlink() or out.exists() or out.is_relative_to(ar.ROOT) or out.is_relative_to(HERE):
        p.error('use an unused output directory outside replay/ and variations/')
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS',
                 'BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[name] = '1'
    for k in studies:
        for _ in ar.files(k):
            pass
    out.mkdir(parents=True)
    results = {}
    for key,values in grids.items():
        print('Solving',key,*values,flush=True)
        d = run_one(key,values,out)
        results[key] = d
        for row in d['payload']['rows']:
            print(' ',row['x'],row['method'],'direct %.10g  best %.10g'%
                  (row['direct'],row['best']),d['score_unit'])
    finish(out,results)
    print('Wrote scores.csv, checked returns and source-only working directories.')


if __name__=='__main__':
    main()
