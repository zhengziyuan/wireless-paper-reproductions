"""Additional common sign search, single-LEO reciprocal cells and the M046 cover."""
from pathlib import Path
import argparse
import json
from mr_models import FAST, Setting, source, require
from sign_search import signs
from cell_prices import search
from price_search import Hull, packed, evaluate, BUFFER


def labels():
    # 12 GT limits at each of the two K factors, plus all single comparisons.
    return (['M%03d' % i for i in range(35, 47)]+
            ['M%03d' % i for i in range(55, 67)]+
            ['S%03d' % i for i in range(96)])


def extended(state):
    box = Hull(state)
    last, _, _ = box.search(cap=1024)
    items = [packed(x['assignment'], x['user'], x['resource']) for x in last]
    top = max(evaluate(box, x['assignment'], item) for x, item in zip(last, items))
    return dict(upper=top*(1.+BUFFER), leaves=items, lps=box.solved)


def generate(cfg, tag):
    state = Setting(cfg, FAST)
    rec = dict(id=tag, search=signs(state.ch))
    if state.ch.j == 1:
        rec['cell'] = search(state)
    elif tag == 'M046':
        rec['extra'] = extended(state)
    return rec


def write(folder, rows):
    body = json.dumps(rows, separators=(',', ':'), allow_nan=False)+'\n'
    require(len(body.encode()) < 700000, 'witness group too large')
    with (folder/('proof-'+rows[0]['id']+'.json')).open('x', encoding='utf8', newline='') as f:
        f.write(body)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True, help='new directory')
    p.add_argument('--start', type=int, default=0)
    p.add_argument('--stop', type=int, default=120)
    a = p.parse_args()
    cfg, _, _ = source(False)
    keys = labels()
    require(0 <= a.start < a.stop <= len(keys), 'index range')
    a.out.mkdir(parents=True, exist_ok=False)
    rows = []
    for i in range(a.start, a.stop):
        key = keys[i]
        rec = generate(cfg[key], key)
        rows.append(rec)
        print(i, key, format(rec['search']['lower'], '.10g'), flush=True)
        if len(rows) == 8 or i+1 == a.stop:
            write(a.out, rows)
            rows = []


if __name__ == '__main__':
    main()
