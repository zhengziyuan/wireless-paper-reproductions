"""One explicitly requested part of the cooperative finite-distance experiment.

Nothing runs on import. Each part uses an empty directory, a Python-only source
list and a declared subset of sealed upstream products. No automatic next step.
"""
import argparse
from contextlib import contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
import sys
import time

HERE = Path(__file__).resolve().parent
CO = HERE.parents[1]
S = 'spherical'
P = S+'/pool'
F = P+'/finish'
M = P+'/matched'
T = M+'/finish'
G = F+'/global'
B = F+'/matching-bound'
W = 'propagation'
R = S+'/regenerate'
SCHEMA = 'finite-distance-chain-v1'
MODEL = {
    '': 'geometry moments power angles experiment replay joint sweep grouped_time',
    'updated': 'clean_model clean_table clean_timing panels',
    W: 'propagate wave_paths wave_solve wave_prices wave_report wave_compare wave_transfer orbit_power impact',
    'guarded': 'price_path',
    'mount': 'pointing solve_mounts stage_prices',
    'polish': 'search face block_finish',
    'elevated': 'price_balance',
    S: 'dense_links solve_exact verify_exact exact_tables differences',
    P: 'transfer checkpoint audit score matched matched_report certificates',
    F: 'close_angles harmonics audit_finish curves_finish supply',
    T: 'terminal_angles pair_audit pair_report',
    G: 'envelope resource assess price_chart',
    G+'/interval': 'dyadic physical grid propose certify',
    B: ('quadratic mr_models gain_box hull_price price_search sign_search cell_prices refine '
        'verify_bound verify_refined chart gain_figure compare'),
    B+'/interval': 'exact_mr matrix_bound relax_mr suggest verify_mr',
    R: 'chain stages final_angles bounds',
}
CODE = tuple((PurePosixPath(d)/(m+'.py')).as_posix()
             for d, files in MODEL.items() for m in files.split())
# All index ranges are half-open. Each independent part writes a disjoint key range.
RANGES = {
    'joint-a': (0, 38), 'joint-b': (38, 216),
    'pool-a': (0, 38), 'pool-b': (38, 216),
    'prices-a': (0, 35), 'prices-b': (35, 120), 'prices-c': (120, 216),
    'matched-a': (0, 6), 'matched-b': (6, 10),
    'mr-a': (0, 120), 'mr-b': (120, 336),
}
BANKS = {'wave': (W+'/sphere/states/*.json',),
         'finite': (S+'/states/*.json', P+'/first/states/*.json')}
JOINT = {k: (P+'/joint/states/*.json',) for k in ['joint-a', 'joint-b']}
POOL = {k: (P+'/states/*.json',) for k in ['pool-a', 'pool-b']}
MATCHED = {k: (M+'/family-*.json',) for k in ['matched-a', 'matched-b']}
END = {'finish': (F+'/states/angles-*.json',)}
COSTS = {k: (P+'/prices/settings-*.csv',) for k in ['prices-a', 'prices-b', 'prices-c']}
FAST = {'mr-extra': (B+'/refinements/proof-*.json',)}
NEEDS = {
    'smoke': {},
    'wave': {},
    'finite': {},
    'contrast': {'wave': (W+'/sphere/states/*.json', W+'/curves.csv'),
                 'finite': (S+'/curves.csv',)},
    **{k: BANKS for k in JOINT},
    **{k: {**BANKS, **JOINT} for k in POOL},
    'menus': {**BANKS, **JOINT, **POOL},
    'finish': POOL,
    **{k: BANKS for k in MATCHED},
    'pairs': {**BANKS, **MATCHED, **POOL},
    'ap': {**POOL, **END, 'pairs': (T+'/comparisons.csv',)},
    **{k: {**BANKS, **JOINT, **POOL} for k in COSTS},
    'prices': {**COSTS, **POOL},
    'mr-a': {}, 'mr-b': {}, 'mr-extra': {},
    'mr': {**POOL, **END, **MATCHED, **FAST, 'pairs': (T+'/updates.json',),
           'mr-a': (B+'/certificates/price-*.json',),
           'mr-b': (B+'/certificates/price-*.json',)},
    'mr-integer': FAST,
}


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def encode(data):
    return (json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+'\n').encode()


def digest(data):
    return sha256(data).hexdigest()


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('xb') as f:
        f.write(data if isinstance(data, bytes) else data.encode() if isinstance(data, str)
                else encode(data))


def distinct(pairs):
    obj = dict(pairs)
    need(len(obj) == len(pairs), 'duplicate JSON key')
    return obj


def safe(root, name):
    p = root/name
    need(p.is_file() and p.resolve() == p and p.is_relative_to(root)
         and p.relative_to(root).as_posix() == name, ('unexpected input path', name))
    return p


def scan(root):
    files = {}
    for file in sorted(root.rglob('*')):
        need(not file.is_symlink() and file.resolve() == file, ('link', file))
        if file.is_file():
            files[file.relative_to(root).as_posix()] = digest(file.read_bytes())
    return files


def code():
    need(len({Path(r).stem for r in CODE}) == len(CODE), 'ambiguous module names')
    return {k: digest(safe(CO, k).read_bytes()) for k in CODE}


def identify(names):
    return digest(encode(dict(sorted(names.items()))))


def ancestors(stage):
    names = set(NEEDS[stage])
    for key in NEEDS[stage]:
        names.update(ancestors(key))
    return names


def validated(folder, stage, signature):
    path = safe(folder, 'record.json')
    data = path.read_bytes()
    obj = json.loads(data, object_pairs_hook=distinct)
    need(obj['schema'] == SCHEMA and obj['stage'] == stage, ('upstream stage mismatch', stage))
    if obj['code'] != signature:
        # Only the 19 individually sealed records predating the mr-extra wrapper fix.
        from stage_revision import unchanged_stage
        need(unchanged_stage(obj['code'], signature, stage, digest(data)),
             ('upstream code mismatch', stage))
    need(obj['interval'] == list(RANGES.get(stage, ())) and obj['products']
         and isinstance(obj['products'], dict), ('incomplete record', stage))
    need(set(obj['parents']) == set(NEEDS[stage]) and set(obj['lineage']) == ancestors(stage)
         and all(obj['lineage'][k] == v for k, v in obj['parents'].items()),
         ('dependency set', stage))
    return obj, digest(data)


def merge(mapping, name, value):
    need(mapping.setdefault(name, value) == value, ('inconsistent branch', name))


def inputs(stage, parents, signature):
    """Preflight data and lineage before opening a new calculation directory."""
    need(set(parents) == set(NEEDS[stage]), ('required parents', stage, list(NEEDS[stage])))
    used, direct, lineage = {}, {}, {}
    for label, patterns in NEEDS[stage].items():
        folder = parents[label]
        obj, seal = validated(folder, label, signature)
        direct[label] = seal
        for k, h in [*obj['lineage'].items(), (label, seal)]:
            merge(lineage, k, h)
        for pattern in patterns:
            want = PurePosixPath(pattern)
            keys = [p for p in obj['products'] if PurePosixPath(p).parent == want.parent
                    and PurePosixPath(p).match(pattern)]
            need(keys, ('missing input family', label, pattern))
            for name in keys:
                path = safe(folder/'coop', name)
                expected = obj['products'][name]
                need(name not in used and digest(path.read_bytes()) == expected,
                     ('repeated or changed upstream input', name))
                used[name] = path, expected
    return used, direct, lineage


@contextmanager
def confined(root):
    """Catch accidental reads of outside experimental data by these local solvers."""
    active = True
    attempted = []
    allowed = {}
    data = {'.csv', '.json', '.svg', '.npz', '.npy', '.mat', '.fig', '.pdf',
            '.jsonl', '.eps', '.png', '.jpg', '.pkl'}

    def watch(event, args):
        if not active or event != 'open' or not isinstance(args[0], (str, bytes)):
            return
        p = Path(os.fsdecode(args[0]))
        if p.suffix.lower() not in data:
            return
        resolved = p.resolve()
        if not resolved.is_relative_to(root):
            # importlib.metadata may probe a package's installation provenance
            # while importing SciPy. No contents enter the numerical pipeline.
            if (args[1] in ('r', 'rb') and resolved.name == 'direct_url.json'
                    and resolved.parent.name.endswith('.dist-info')
                    and resolved.parent.parent.name in ('site-packages', 'dist-packages')):
                key = 'library-metadata:direct_url.json'
                allowed[key] = allowed.get(key, 0)+1
                return
            frame = sys._getframe(1)
            attempted.append((p.name, frame.f_globals.get('__name__'),
                              frame.f_back.f_globals.get('__name__') if frame.f_back else None))
            raise PermissionError('Outside data access during computation')
        name = resolved.relative_to(root).as_posix()
        allowed[name] = allowed.get(name, 0)+1

    sys.addaudithook(watch)
    try:
        yield allowed
        need(not attempted, ('outside data access', attempted))
    finally:
        active = False


def activate(tree, stage):
    """No packages from a different experimental tree may supply model code."""
    for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
              'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[k] = '1'
    sys.dont_write_bytecode = True
    import numpy
    import scipy
    # Avoid exposing a local module named resource to unrelated numerical passes.
    extras = {G, G+'/interval'} if stage == 'ap' else set()
    if stage.startswith('mr'):
        extras.update((B, B+'/interval', G+'/interval'))
    sys.path[:0] = [str(tree/d) for d in MODEL
                    if d != R and (not d.startswith((G, B)) or d in extras)]
    return {'python': sys.version.split()[0], 'numpy': numpy.__version__,
            'scipy': scipy.__version__}


def loaded(tree):
    modules = []
    for rel in CODE:
        if rel.startswith(R+'/'):
            continue
        module = sys.modules.get(Path(rel).stem)
        if module is None:
            continue
        # A Unix extension called resource is unrelated to global/resource.py.
        if rel == G+'/resource.py' and 'envelope' not in sys.modules:
            continue
        need(Path(module.__file__).resolve() == tree/rel, ('wrong module', rel))
        modules.append(rel)
    return modules


def compute(stage, target, parents):
    need(stage in NEEDS and __debug__, 'use standard Python and a listed stage')
    target = target.resolve()
    need(not target.exists(), ('new output directory required', target))
    start = time.perf_counter()
    hashes = code()
    signature = identify(hashes)
    previous, direct, lineage = inputs(stage, parents, signature)
    copied = {k: h for k, (_, h) in previous.items()}
    need(not (copied.keys() & hashes.keys()), 'unexpected source input')
    target.mkdir(parents=True, exist_ok=False)
    tree = target/'coop'
    for name in CODE:
        save(tree/name, (CO/name).read_bytes())
    for name, (p, _) in previous.items():
        save(tree/name, p.read_bytes())
    before = scan(tree)
    need(before == {**hashes, **copied}, 'unexpected source or stale data')
    with confined(tree) as accesses:
        versions = activate(tree, stage)
        from stages import execute
        need(Path(sys.modules['stages'].__file__).resolve() == HERE/'stages.py',
             'wrong stage implementation')
        result = execute(stage, tree)
        imports = loaded(tree)
    after = scan(tree)
    need(all(after.get(k) == v for k, v in before.items()), 'input changed')
    products = {k: h for k, h in after.items() if k not in before}
    need(products and all(Path(k).suffix in ('.csv', '.svg', '.json') for k in products),
         'no result or wrong file type')
    need(hashes == code(), 'source changed while solving')
    record = dict(schema=SCHEMA, stage=stage, interval=list(RANGES.get(stage, ())),
                  code=signature, versions=versions, imports=imports,
                  parents=direct, lineage=lineage, inputs=copied, products=products,
                  data_opens=dict(sorted(accesses.items())), result=result,
                  seconds=time.perf_counter()-start)
    save(target/'record.json', record)
    return record


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage', choices=['plan', *NEEDS])
    cli.add_argument('workspace', type=Path, nargs='?')
    args = cli.parse_args()
    if args.stage == 'plan':
        print(f'{len(CODE)} Python sources, fingerprint {identify(code())}')
        for tag, paths in NEEDS.items():
            print(f"{tag:14} {str(RANGES.get(tag, '')):14} {' '.join(paths) or '(sources only)'}")
        return
    if args.workspace is None:
        cli.error('provide a separate output workspace')
    root = args.workspace.resolve()
    tag = args.stage
    result = compute(tag, root/tag, {k: root/k for k in NEEDS[tag]})
    print(json.dumps(result['result'], indent=2, ensure_ascii=False, allow_nan=False))
    print(f"{tag}: {len(result['products'])} products in {result['seconds']:.2f} s")


if __name__ == '__main__':
    main()
