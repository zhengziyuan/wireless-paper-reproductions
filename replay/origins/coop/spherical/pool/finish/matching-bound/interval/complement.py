"""Optional missing witnesses for the reverse endpoints of all MR ratios."""
from pathlib import Path
import argparse
import json
from exact_mr import HERE, pairs, require
from matrix_bound import Ledger
from relax_mr import relax, scene
from verify_mr import order
from suggest import control, prices, save, suggest


def complete(target, source):
    target.mkdir(exist_ok=False, parents=True)
    candidates = {}
    for file in sorted(source.glob('proof-*.json')):
        for item in json.loads(file.read_bytes()):
            tag = item['id']
            require(tag not in candidates, 'unique candidate')
            candidates[tag] = item['search']
    models, chosen, offers = {}, {}, {}
    for multi, single in pairs():
        # The existing 24 multi-satellite settings have both witnesses.
        # Every single-satellite setting is missing exactly one witness.
        win, lose = order(multi, single)
        tag = single.name()
        if lose == single:
            chosen[tag] = control(candidates[tag])
            continue
        family = scene(single)
        if family not in models:
            book = Ledger([], suggest)
            models[family] = relax(single, book)
            save(target/(family+'.json'), book.rows)
            print(family, len(book.rows), 'diagonals', flush=True)
        offers[tag] = prices(models[family], single.cents)
    require((len(chosen), len(offers), len(models)) == (60, 36, 3), 'reverse roles')
    save(target/'commands.json', chosen)
    save(target/'prices.json', offers)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--records', type=Path, default=HERE.parent/'refinements')
    args = parser.parse_args()
    complete(args.out, args.records)
