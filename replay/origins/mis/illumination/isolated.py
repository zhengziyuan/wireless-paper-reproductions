"""Launch the optimizer from a fresh, source-only directory.

In-process audit events catch accidental reads of old study data. This
is a reproducibility check for trusted code, not a security sandbox.
"""
import argparse
from pathlib import Path
import sys
import json
import hashlib
import os

HERE=Path(__file__).resolve().parent
TOP=HERE.parent
MODELS='aperture communication curved independent_ris maximin sensing'
SOLVERS='alphabet check_words final_lists mobile_finish offset_search projected rebuild signed_paths sphere_lists two_legs'
FILES=tuple([stem+'.py' for stem in MODELS.split()]+
            ['illumination/'+stem+'.py'for stem in SOLVERS.split()])
FORMATS={'.json','.csv','.tsv','.txt','.mat','.npz','.npy','.svg','.pdf','.eps',
         '.fig','.jpg','.png','.dat','.xls','.xlsx','.bin','.pkl','.pickle','.log'}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fingerprint(index):
    return sha(json.dumps(index,sort_keys=True,separators=(',',':')).encode())


def index(folder):
    return {v.relative_to(folder).as_posix():sha(v.read_bytes())
            for v in sorted(folder.rglob('*'))if v.is_file()}


def execute(target):
    target=Path(target).resolve()
    target.mkdir(parents=True)
    source=target/'src'/'mis'
    tree=target/'result'
    for name in FILES:
        file=source/name
        file.parent.mkdir(parents=True,exist_ok=True)
        with file.open('xb') as f:f.write((TOP/name).read_bytes())
    scripts=index(source)
    if set(scripts)!=set(FILES):
        raise RuntimeError('source-only copy')
    seen={}
    other=[]
    watching=True
    def watch(event,args):
        if not watching or event!='open' or not isinstance(args[0],(str,bytes)):
            return
        file=Path(os.fsdecode(args[0]))
        if file.suffix.lower()not in FORMATS:
            return
        p=file.resolve()
        if p.is_relative_to(tree):
            name=p.relative_to(tree).as_posix()
            seen[name]=seen.get(name,0)+1
            return
        if p.name in ('entry_points.txt','top_level.txt','namespace_packages.txt') and (
           p.parent.name.endswith(('.dist-info','.egg-info')) and args[1] in ('r','rb')):
            return
        if p.name=='direct_url.json' and p.parent.name.endswith('.dist-info') and (
           p.parent.parent.name in ('site-packages','dist-packages')and args[1] in ('r','rb')):
            return
        other.append(p.name)
        raise PermissionError('unexpected data file '+p.name)
    sys.addaudithook(watch)
    sys.path.insert(0,str(source/'illumination'))
    try:
        import rebuild
        rebuild.optimize(tree)
    finally:
        watching=False
    for name in FILES:
        origin=Path(sys.modules[Path(name).stem].__file__).resolve()
        if origin!=source/name:raise RuntimeError('module shadowed '+name)
    results=index(tree)
    if other or set(seen)!=set(results) or len(results)!=155:
        raise RuntimeError(('unaccounted data access',other,sorted(set(seen)^set(results))))
    if index(source)!=scripts:
        raise RuntimeError('source copy changed. Run with python -B')
    record=dict(solver_files=len(scripts),result_files=len(results),external_study_files=0,
                solver_sha256=fingerprint(scripts),result_sha256=fingerprint(results))
    with (target/'run.json').open('x',encoding='utf8',newline='\n')as f:
        json.dump(record,f,indent=2)
        f.write('\n')
    return record


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    a=cli.parse_args()
    if not sys.dont_write_bytecode:cli.error('use python -B to keep the source copy unchanged')
    print(execute(a.folder))
