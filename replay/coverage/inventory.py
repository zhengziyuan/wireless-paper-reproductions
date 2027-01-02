"""Check the release index or inspect one paper and its evidence files."""
import argparse
import csv
import io
import json
from pathlib import Path

from ledger import Evidence
from explorer import render_view
from scope import HERE, PAPERS, need

ROOT = HERE.parent
DISPLAY = ['MIS communications', 'MIS sensing', 'Rotatable ISAC', 'Two-timescale movable antennas',
           'Cooperative satellites', 'Hotspot satellites']


def tally(row):
    value, total = row['observed'], row['target']
    s = '?' if value is None else f'{value:,}'
    if total is not None:
        s += f'/{total:,}'
    return s


def as_csv(rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow(dict(r, evidence=' | '.join(r['evidence'])))
    return buf.getvalue()


def explain():
    return """# Evidence by paper and language

[重新计算的仿真图 · Figures](GALLERY.md) · [求解记录 · Reruns](RECOMPUTED.zh.md) · [Offline figure explorer](explore.html) · [All 154 records in CSV](ledger.csv) · [JSON](ledger.json) · [Figure and table identities](sources.json) · [ISAC budget](isac-plan.json) · [Verification](../README.md)

**六篇论文共 75 张数值图和 2 张参数表，分别列出 Python 与 MATLAB 的证据。** 分母是本行工作量。分子是已有记录数，含失败和警告。问号表示公开证据不足以计数。读图坐标、同状态代入和重新求解分别标明。即使分子与分母相同，也要看停止条件和原图误差。共用实验的多张图不能相加。

热点图 10 在本表中保留 +3 dB、地面 0 dB 的独立计算，另见[表 I 的 LoS 参数与三版对照](../../fig10/README.md)。

The [gallery](GALLERY.md) links each figure to a numerical recalculation. The hotspot Figure 10 counts below retain the +3 dB control. See the [correction notes](../CORRECTIONS.zh.md) for the parameter choices and [how to run](../RUN.md) for the commands. The populations below retain the original journal reconstruction. New experiments are identified separately in the evidence links and in the text of each record. A row describes the named population. Counts include failures. A question mark means that the evidence establishes no count for that population. A full count can coexist with mismatches or missing diagnostics. A same-state check does not supply an independent optimization. Shared trajectories, timings and references must not be summed as separate experiments.

The original catalogue has 150 language entries. Journal Figures 12 and 13 of the cooperative-satellite paper add four entries. Twelve additional illustrations and experimental figures are listed individually in the source index, including the unrecovered hardware measurements. The hardware data cannot be replaced by a numerical model.

The tables show the reported population, stopping evidence and comparison to the original. Read two different labels in Python / MATLAB order. A difference can be an unmet test, a numerical mismatch or an unconfirmed requirement in retained data. The CSV and JSON records additionally cover the model, numerical tests, physical feasibility and cross-language checks. Each record states the remaining work.

Open `replay/coverage/explore.html` in a local checkout to search by paper, figure, finding or test. The self-contained page compares both languages side by side. Its evidence links use the local checkout. No server is needed.

Run from the repository root.

```sh
python -B replay/coverage/inventory.py --paper hotspot-satcom --figure 10
python -B replay/coverage/inventory.py --paper two-timescale-ma
python -B replay/coverage/test_inventory.py
```

"""


def render(rows):
    text = explain()
    for p, header in zip(PAPERS, DISPLAY, strict=True):
        subset = [r for r in rows if r['paper'] == p]
        text += (f'## {header}\n\n'
                 '| Item | Population | Python | MATLAB | Stopping | Reference | Files |\n'
                 '|---|---|---|---|---|---|---|\n')
        for a,b in zip(subset[::2], subset[1::2], strict=True):
            need(a['unit'] == b['unit'] and a['title'] == b['title'], 'pair')
            caption = 'Table I' if a['kind'] == 'table' else f"Fig. {a['number']}"
            def cell(r):
                return f"{tally(r)} · {r['evidence_type']}"
            def state(field):
                left, right = a[field], b[field]
                return left if left == right else f'{left} / {right}'
            docs = list(dict.fromkeys(a['evidence']+b['evidence']))
            def link(path):
                name = Path(path).stem
                text = 'guide' if name == 'README' else name.replace('-', ' ')
                return f'[{text}](../{path})'
            links = ' · '.join(map(link, docs))
            text += (f"| {caption} · {a['title']} | {a['unit']} | {cell(a)} | {cell(b)} "
                     f"| {state('stopping')} | {state('reference')} | {links} |\n")
        text += '\n'
    return text


def products(rows):
    from gallery import generate
    return {'GALLERY.md':generate(records=rows),'ledger.json':json.dumps(rows, ensure_ascii=False, allow_nan=False, indent=2)+'\n',
            'ledger.csv':as_csv(rows), 'README.md':render(rows),
            'explore.html':render_view(rows, DISPLAY)}


def verify(root=ROOT):
    rows = Evidence(root).rows()
    for name, value in products(rows).items():
        need((HERE/name).read_text('utf8') == value, f'Outdated table in {name}')
    return rows


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--paper', choices=PAPERS)
    p.add_argument('--figure', type=int)
    p.add_argument('--language', choices=['python','matlab'])
    args = p.parse_args()
    rows = verify()
    print(f'Checked {len(rows)} language records and six source catalogues.')
    if any(v is not None for v in vars(args).values()):
        if args.figure is not None and not args.paper:
            p.error('--figure also requires --paper')
        chosen = [r for r in rows if (args.paper is None or r['paper'] == args.paper)
                  and (args.language is None or r['language'] == args.language)
                  and (args.figure is None or (r['kind'] == 'figure' and r['number'] == args.figure))]
        if not chosen:
            p.error('No matching numbered figure')
        for row in chosen:
            print(row['id'], tally(row), row['unit'], row['evidence_type'])
            print(row['finding'], row['remaining'])
            print('  '.join('replay/'+path for path in row['evidence']))
