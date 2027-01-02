"""Shared input declarations and checks on numerical return values."""
from hashlib import sha256
from importlib import import_module
from pathlib import Path
import json
import math
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent / 'replay'
PAPERS = {'hotspot':'hotspot-satcom','coop':'cooperative-satcom',
          'ma':'two-timescale-ma','isac':'rotatable-isac',
          'comm':'mis-communications','sense':'mis-sensing'}
BASE_VERSION = '348bf572fa31214f598a78eb52a5963dff88cd02'
LIST_HASH = '9cb1a0eb911dd6227f5961b184fb668a7bbcec5dde673801366877016449fd41'
EXTRA = {'origins/ma/coordinate_exact.py':
         '98fe06678972be3d13ee7c71a971829e76dcbe0349760f8732994df6459b4754'}
GEOMETRY = {'origins/hotspot/instant-inputs.json':'example-data/instant-inputs.json'}
FORMAT = 'wireless-parameter-trial-v1'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(b):
    return sha256(b).hexdigest()


def read_bytes(p):
    require(p.resolve()==p and p.is_file(), 'expected a regular file '+p.name)
    return p.read_bytes()


def metadata(study):
    require(study in PAPERS, 'unknown study')
    m = import_module(study)
    require(Path(m.__file__).resolve()==HERE/(study+'.py'), 'wrong study module')
    return m


def grid(m,values):
    xs = m.DEFAULTS if values is None else values
    require(1<=len(xs)<=5 and all(type(x) in (float,int) and math.isfinite(x)
                                 and m.BOUNDS[0]<=x<=m.BOUNDS[1] for x in xs),
            f'choose one to five finite numbers in {m.BOUNDS} {m.UNIT}')
    require(all(a<b for a,b in zip(xs,xs[1:])), 'use strictly increasing values')
    return tuple(map(float,xs))


def _drivers(study):
    return ['audit_run.py',study+'.py']+(['robust_echo.py','echo_step.py'] if study=='sense' else [])


def recipe(study):
    raw = read_bytes(ROOT/'example-files.json')
    require(digest(raw)==LIST_HASH, 'wrong example manifest')
    r = json.loads(raw)[PAPERS[study]]
    src = r['python_sources']
    if study=='ma':
        src.update(EXTRA)
    for name in _drivers(study):
        src[name] = digest(read_bytes(HERE/name))
    return src,r['numerical_inputs']


def files(study):
    src,data = recipe(study)
    for name,target in {**src,**data}.items():
        if name in _drivers(study):
            path = HERE/name
        else:
            path = ROOT/GEOMETRY.get(name,name)
        raw = read_bytes(path)
        require(digest(raw)==target,'input differs from recorded model '+name)
        yield name,raw


def duplicate_safe(items):
    result = dict(items)
    require(len(result)==len(items),'duplicate key')
    return result


def _visit(x):
    if type(x)==dict:
        for v in x.values():
            _visit(v)
    elif type(x)==list:
        for v in x:
            _visit(v)
    elif type(x)==float:
        require(math.isfinite(x),'nonfinite record')


def load(raw):
    v = json.loads(raw,object_pairs_hook=duplicate_safe)
    _visit(v)
    return v


def settings(study,m,values):
    return dict(format=FORMAT,study=study,paper=PAPERS[study],base=BASE_VERSION,
                values=list(values),methods=list(m.METHODS),parameter=m.PARAMETER,
                unit=m.UNIT,metric=m.METRIC,score_unit=m.SCORE_UNIT)


def validate(study,data,expected=None):
    """Check the reported candidates, constraints and selection with the standard library."""
    m = metadata(study)
    xs = grid(m,data['values'])
    require(expected is None or tuple(expected)==xs,'requested values')
    meta = settings(study,m,xs)
    require(set(data)==set(meta)|{'runtime','dependencies','payload'} and
            all(data[k]==v for k,v in meta.items()),'identity or units')
    require(set(data['runtime'])=={'python','numpy','scipy'} and
            all(isinstance(s,str) and 0<len(s)<60 for s in data['runtime'].values()),'runtime')
    observed = data['dependencies']
    src,inputs = recipe(study)
    opened = observed['python_sources']
    require(set(observed)=={'python_graphics_opens','unlisted_release_inputs',
            'python_sources','numerical_inputs'} and observed['python_graphics_opens']==0 and
            observed['unlisted_release_inputs']==0 and
            {'solve_one.py',*_drivers(study),'example_inputs.py','graphics_guard.py'}
            <=set(opened)<=set(src) and all(src[k]==v for k,v in opened.items()) and
            inputs==observed['numerical_inputs'],'dependencies changed')
    out = data['payload']
    require(set(out)=={'rows','evidence'} and isinstance(out['evidence'],dict),'payload')
    keys = {(x,k) for x in xs for k in m.METHODS}
    rows = out['rows']
    require(len(rows)==len(keys) and {(r['x'],r['method']) for r in rows}==keys,
            'missing parameter or method')
    for r in rows:
        require(set(r)=={'x','method','direct','best','origins','details'} and
                type(r['details'])==dict and all(type(r[k]) in (int,float) and math.isfinite(r[k])
                for k in ('x','direct','best')),'objective values')
        require(type(r['origins'])==list and len(r['origins']) in (1,2) and
                all(type(v) in (int,float) and v in xs for v in r['origins']),'source controls')
        require(r['best']+1.e-8>=r['direct'],'lost a direct solution')
    m.validate(xs,out)


def solve(study,values,*,starts=3):
    """Only used in the clean per-paper process. No figure or reference result is staged."""
    import numpy
    import scipy
    from example_inputs import inputs,record
    m = metadata(study)
    xs = grid(m,values)
    result = settings(study,m,xs)
    with inputs(PAPERS[study]) as opened:
        if study=='coop':
            result['payload'] = m.compute(xs,starts=starts)
        else:
            require(starts==3,'start budget override applies only to cooperative downlink')
            result['payload'] = m.compute(xs)
    result.update(dependencies=record(opened),runtime=dict(
        python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__))

    def scalar(v):
        if isinstance(v,numpy.generic):
            return v.item()
        raise TypeError(type(v).__name__)
    print(json.dumps(result,allow_nan=False,separators=(',',':'),default=scalar))
