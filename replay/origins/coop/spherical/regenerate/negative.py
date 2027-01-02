"""Offline negative tests for chain preflight. Use a new scratch directory."""
from pathlib import Path
import argparse

from chain import (P, S, W, SCHEMA, ancestors, code, digest, identify, inputs, merge,
                   need, safe, save, validated)


def self_test(root):
    root = root.resolve()
    root.mkdir(parents=True, exist_ok=False)
    signature = identify(code())
    errors = []

    def reject(case, job):
        try:
            job()
        except (ValueError, FileNotFoundError):
            errors.append(case)
        else:
            raise AssertionError(('wrongly accepted', case))

    # Tiny local fixtures exercise the handoff before any physical solver
    # is imported. They never enter the numerical stages.
    def example(path, kind, names, *, stamp=signature):
        products = {}
        for rel in names:
            blob = b'[]'
            save(path/'coop'/rel, blob)
            products[rel] = digest(blob)
        save(path/'record.json', dict(schema=SCHEMA, stage=kind, code=stamp, interval=[],
                                     products=products, parents={}, lineage={}))

    one = root/'wave'
    two = root/'finite'
    w = W+'/sphere/states/multi-000-000.json'
    finite = S+'/states/multi-000-000.json'
    first = P+'/first/states/multi-000-000.json'
    example(one, 'wave', [w])
    example(two, 'finite', [finite, first])
    sources = {'wave': one, 'finite': two}
    mapped, seals, tree = inputs('joint-a', sources, signature)
    need(set(mapped) == {w, finite, first} and tree == seals, 'positive fixture')
    reject('missing parent', lambda: inputs('joint-a', {'wave': one}, signature))
    reject('wrong stage', lambda: validated(one, 'finite', signature))
    reject('changed code', lambda: validated(one, 'wave', 'old build'))
    # A matching old source fingerprint alone must never import an altered record.
    import stage_revision as versions
    other = root/'other-wave'
    example(other, 'wave', [w], stamp=versions.EARLIER)
    reject('unsealed earlier run', lambda: validated(other, 'wave', versions.CURRENT))
    reject('wrong earlier stage', lambda: need(versions.unchanged_stage(
        versions.EARLIER, versions.CURRENT, 'finite', versions.SEALED['wave']), 'swapped label'))
    reject('changed MR branch', lambda: need(versions.unchanged_stage(
        versions.EARLIER, versions.CURRENT, 'mr-extra', versions.SEALED['mr-a']), 'new label'))
    reject('mixed lineage', lambda: merge(tree.copy(), 'finite', 'unrelated'))
    reject('path traversal', lambda: safe(one/'coop', '../record.json'))
    reject('incomplete record', lambda: validated(root, 'wave', signature))
    example(root/'missing', 'finite', [finite])
    reject('missing refresh', lambda: inputs('joint-a', dict(sources, finite=root/'missing'),
                                             signature))
    # An extra file in the parent's folder must never become a candidate.
    stray = W+'/sphere/states/multi-999-999.json'
    save(one/'coop'/stray, b'[]')
    need(stray not in inputs('joint-a', sources, signature)[0], 'legacy input leakage')
    with (one/'coop'/w).open('ab') as stream:
        stream.write(b'\n')
    reject('modified state', lambda: inputs('joint-a', sources, signature))
    need(ancestors('matched-a') == {'wave', 'finite'}, 'larger pool is comparison only')
    need(ancestors('mr-integer') == {'mr-extra'}, 'separate MR interval experiment')
    return dict(rejected=errors, ignored_extra_files=1, checks=len(errors)+3)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('new_directory', type=Path)
    print(self_test(cli.parse_args().new_directory))
