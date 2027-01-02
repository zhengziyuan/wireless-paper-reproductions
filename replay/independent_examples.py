"""Build each example in a new directory with just its scripts and initial data.

Use an offline CPython environment with NumPy and SciPy. Every solver is
launched separately. The package list contains relative paths and file
digests, no previously computed curves, best controls or example scores.
"""
from hashlib import sha256
from pathlib import Path
import subprocess
import argparse
import os
import sys
import json
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'coverage'))
from scope import PAPERS,need
from example_inputs import MEASUREMENTS
from example_geometry import SOURCE,EXAMPLE


def verify_path(name,root):
    src=root/name
    need(src.relative_to(root).as_posix()==name and '..'not in src.parts and
         src.resolve()==src and src.is_file(),'source identity '+name)
    return src


def source_file(name,root=HERE):
    # The mixed historical file has a separate geometry-only replacement.
    return verify_path(EXAMPLE if name==SOURCE else name,root)


def files(root=HERE):
    spec=json.loads((root/'example-files.json').read_bytes())
    need(set(spec)==set(PAPERS),'six published examples')
    for name,record in spec.items():
        srcs,inputs=record['python_sources'],record['numerical_inputs']
        need(set(record)=={'python_sources','numerical_inputs'} and 'solve_one.py' in srcs and
             'example_inputs.py' in srcs and set(inputs)<=MEASUREMENTS[name],'dependencies for '+name)
        for d in srcs:
            need(d.endswith('.py'),'source file only')
        for d in inputs:
            need(d.endswith(('.json','.csv')),'numerical input')
        for f,expected in {**srcs,**inputs}.items():
            path=source_file(f,root)
            need(sha256(path.read_bytes()).hexdigest()==expected,'input differs from the release '+f)
    return spec


# Resolve only the installed wheels outside the new workspace. Do not put
# their parent directories on the module path while running the example.
BOOT="""
from pathlib import Path
import sys,runpy
third,base,name=sys.argv[1:]
sys.path[:0]=[third,base]
import numpy,scipy
assert Path(numpy.__file__).resolve().is_relative_to(base)
assert Path(scipy.__file__).resolve().is_relative_to(third)
work=Path.cwd()
assert sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
sys.path[:2]=[str(work)]
entry=work/'solve_one.py'
sys.argv=[str(entry),name]
runpy.run_path(str(entry),run_name='__main__')
"""


def write(p,b):
    with p.open('xb') as output:
        output.write(b)


def example(name,recipe,output):
    import numpy
    import scipy
    work=output/name
    work.mkdir()
    allowed={**recipe['python_sources'],**recipe['numerical_inputs']}
    for rel,expected in allowed.items():
        b=source_file(rel).read_bytes()
        need(sha256(b).hexdigest()==expected,rel)
        dest=work/rel
        dest.parent.mkdir(exist_ok=True,parents=True)
        write(dest,b)
    def confirm():
        need({f.relative_to(work).as_posix()for f in work.rglob('*')if f.is_file()}==set(allowed),
             'unexpected working file')
        for rel,expected in allowed.items():
            need(sha256(verify_path(rel,work).read_bytes()).hexdigest()==expected,rel)
    confirm()
    roots=[str(Path(m.__file__).resolve().parents[1]) for m in (scipy,numpy)]
    cmd=[sys.executable,'-B','-I','-S','-X','utf8','-c',BOOT,*roots,name]
    start=time.monotonic()
    p=subprocess.run(cmd,cwd=work,check=True,stdin=subprocess.DEVNULL,
                     stdout=subprocess.PIPE,encoding='utf8')
    seconds=time.monotonic()-start
    confirm()
    result=json.loads(p.stdout)
    need(result['paper']==name and result['example'],'example result')
    seen=result['dependencies']
    need(seen['python_graphics_opens']==seen['unlisted_release_inputs']==0,'input boundary')
    for k in ('python_sources','numerical_inputs'):
        need(seen[k]==recipe[k],'observed dependency change '+k+' for '+name)
    write(work/'result.json',p.stdout.encode('utf8'))
    return dict(paper=name,sources=len(recipe['python_sources']),data=len(recipe['numerical_inputs']),
                seconds=seconds,python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__)


def main():
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('--paper',choices=PAPERS)
    mode=cmd.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check-files',action='store_true',help='only verify the six source and input lists')
    mode.add_argument('--output',type=Path,help='a new directory outside replay/')
    opt=cmd.parse_args()
    if not __debug__:
        cmd.error('use CPython with assertions enabled')
    spec=files()
    if opt.check_files:
        print('Checked scripts and numerical inputs for six examples')
        return
    out=opt.output.resolve()
    if opt.output.exists()or opt.output.is_symlink()or out.is_relative_to(HERE):
        cmd.error('choose a new folder outside replay/')
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
                'VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[key]='1'
    out.mkdir(parents=True)
    summary=[]
    for name in ([opt.paper]if opt.paper else PAPERS):
        entry=example(name,spec[name],out)
        summary.append(entry)
        print(name,entry['sources'],'scripts,',entry['data'],'initial data files,',
              round(entry['seconds'],2),'s. Wrote',name+'/result.json',flush=True)
    write(out/'summary.json',(json.dumps(summary,allow_nan=False,indent=2)+'\n').encode('ascii'))


if __name__=='__main__':
    main()
