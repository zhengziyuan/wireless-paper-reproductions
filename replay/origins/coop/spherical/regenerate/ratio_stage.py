"""Complete both endpoints of the MR-TTS architecture ratios from fresh controls."""
import argparse
import json
from pathlib import Path
import sys
import time

import chain
from chain import B, CO, R, digest, distinct, identify, need, safe, save, scan

TAG = 'mr-ratios'
PARENTS = ('mr-extra', 'mr-integer')
I = B+'/interval'
EXTRA = (I+'/complement.py', I+'/ratios.py', R+'/ratio_stage.py')
SEPARATION = I+'/separation.csv'


def sources():
    return {k: digest(safe(CO, k).read_bytes()) for k in EXTRA}


def inputs(parents, signature):
    """Only the two fresh packets and the source tree enter interval evaluation."""
    need(set(parents) == set(PARENTS), 'requires both MR control and price records')
    files, direct, lineage = chain.inputs('mr-integer', {'mr-extra': parents['mr-extra']}, signature)
    folder = parents['mr-integer']
    meta, seal = chain.validated(folder, 'mr-integer', signature)
    need(meta['parents'] == direct == lineage == meta['lineage']
         and meta['inputs'] == {k: h for k, (_, h) in files.items()}, 'same MR candidates')
    for name, h in meta['products'].items():
        if name == SEPARATION:
            continue
        need(name.startswith(I+'/witnesses/') and name.endswith('.json') and name not in files,
             'unexpected integer input')
        file = safe(folder/'coop', name)
        need(digest(file.read_bytes()) == h, 'changed price or command')
        files[name] = (file, h)
    need(len(meta['products']) == 10 and SEPARATION in meta['products'], 'all primary witnesses')
    return files, {**direct, 'mr-integer': seal}, meta['products'][SEPARATION]


def validated(folder, signature):
    data = safe(folder, 'record.json').read_bytes()
    obj = json.loads(data, object_pairs_hook=distinct)
    need(obj['schema'] == chain.SCHEMA and obj['stage'] == TAG and obj['code'] == signature
         and obj['additional_sources'] == sources() and obj['interval'] == []
         and obj['parents'] == obj['lineage'] and set(obj['parents']) == set(PARENTS),
         'two-sided interval record')
    return obj, digest(data)


def compute(target, parents):
    start = time.perf_counter()
    need(__debug__ and not target.exists(), 'use a new stage folder and standard Python')
    base, extra = chain.code(), sources()
    signature = identify(base)
    files, links, separation_hash = inputs(parents, signature)
    copied = {k: h for k, (_, h) in files.items()}
    tree = target/'coop'
    target.mkdir(parents=True, exist_ok=False)
    for name in (*base, *extra):
        save(tree/name, (CO/name).read_bytes())
    for name, (path, _) in files.items():
        save(tree/name, path.read_bytes())
    before = scan(tree)
    need(before == {**base, **extra, **copied}, 'isolated input tree')
    with chain.confined(tree) as accesses:
        versions = chain.activate(tree, TAG)
        import complement
        import ratios
        modules = chain.loaded(tree)
        for rel in EXTRA[:2]:
            need(Path(sys.modules[Path(rel).stem].__file__).resolve() == tree/rel,
                 'unexpected interval module')
            modules.append(rel)
        path = tree/I
        complement.complete(path/'extra', tree/B/'refinements')
        tables, result, ordering = ratios.solve(path/'witnesses', path/'extra')
        need(set(tables) == {'roles.csv', 'ratios.csv'}, 'two-sided outputs')
        # Order is now deduced from both full intervals. Only now compare
        # against the result of the previous one-sided test in this run.
        need(digest(ordering.encode()) == separation_hash, 'different resolved ordering')
        for name, text in {**tables, 'separation.csv': ordering}.items():
            save(path/name, text)
    after = scan(tree)
    need(all(after.get(k) == h for k, h in before.items()) and base == chain.code()
         and extra == sources(), 'inputs changed')
    products = {k: h for k, h in after.items() if k not in before}
    need(len(products) == 8 and products[SEPARATION] == separation_hash, 'reverse witness set')
    record = dict(schema=chain.SCHEMA, stage=TAG, interval=[], code=signature,
                  additional_sources=extra, versions=versions, imports=modules,
                  parents=links, lineage=links, inputs=copied, products=products,
                  data_opens=dict(sorted(accesses.items())), result=result,
                  seconds=time.perf_counter()-start)
    save(target/'record.json', record)
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('workspace', type=Path)
    root = parser.parse_args().workspace.resolve()
    info = compute(root/TAG, {k: root/k for k in PARENTS})
    print(json.dumps(info['result'], indent=2))
