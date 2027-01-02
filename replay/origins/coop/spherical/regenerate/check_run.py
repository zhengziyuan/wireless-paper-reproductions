"""Check an existing chain. Only --reference opens published comparison files."""
import argparse
import csv
import io
import json
import math
import re
from pathlib import Path
from xml.etree import ElementTree

from chain import (B, F, G, M, NEEDS, P, S, T, W, ancestors, code, digest, identify,
                   inputs, need, safe, save, validated, distinct, RANGES)

# The list is a comparison contract, never an optimizer input.
CORE = ('contrast', 'menus', 'finish', 'pairs')
OPTIONAL = {'ap': ('ap',), 'prices': ('prices',), 'mr': ('mr', 'mr-integer')}
LAYERS = [('wave', W), ('finite', S), ('menus', P), ('finish', F),
          ('pairs', M), ('pairs', T)]
COUNTS = (128, 152, 96, 96, 72, 72, 120, 120, 120, 240, 144)

PRICE_CUTS = (0, 16, 35, 72, 120, 168, 216)
PRICE_SUMMARY = P+'/prices/summary.json'


def price_name(first, stop):
    return P+f'/prices/settings-{first:03d}-{stop-1:03d}.csv'


def price_pages(folders, records):
    """Match release file boundaries without rounding or rewriting any score."""
    pages, native, lines = {}, {}, {}
    header = None
    for tag in ('prices-a', 'prices-b', 'prices-c'):
        first, stop = RANGES[tag]
        key = price_name(first, stop)
        need(set(records[tag]['products']) == {key}, 'price page inventory')
        native[key] = records[tag]['products'][key]
        raw = safe(folders[tag]/'coop', key).read_text(encoding='utf8').splitlines(keepends=True)
        if header is None:
            header = raw[0]
        need(header == raw[0] and header.startswith('case,method,') and header.endswith('\n'),
             'price header')
        width = len(next(csv.reader([header])))
        cursor = 1
        for i in range(first, stop):
            multi = i < 120
            case = ('M' if multi else 'S')+f'{i if multi else i-120:03d}'
            methods = ('AP-AO', 'MR-S-TS', 'MR-TTS-TS') if multi else ('AP-AO', 'MR-TTS-TS')
            batch = []
            for m in methods:
                need(cursor < len(raw), 'missing price row')
                line = raw[cursor]
                cursor += 1
                values = next(csv.reader([line]))
                need(values[:2] == [case, m] and len(values) == width and line.endswith('\n')
                     and all(math.isfinite(float(v)) for v in values[2:]), 'price coordinates')
                batch.append(line)
            need(i not in lines, 'duplicate price setting')
            lines[i] = batch
        need(len(raw) == cursor, 'unexpected price row')
    need(len(lines) == 216 and sum(map(len, lines.values())) == 552, 'price coverage')
    for first, stop in zip(PRICE_CUTS, PRICE_CUTS[1:]):
        pages[price_name(first, stop)] = header+''.join(
            line for i in range(first, stop) for line in lines[i])
    # The solver uses indent=2, while the release summary is compact.
    # Delete only whitespace outside strings. Preserve every digit and key.
    need(set(records['prices']['products']) == {PRICE_SUMMARY}, 'price summary')
    native[PRICE_SUMMARY] = records['prices']['products'][PRICE_SUMMARY]
    raw = safe(folders['prices']/'coop', PRICE_SUMMARY).read_text(encoding='utf8')
    compact = re.sub(r'("(?:\\.|[^"\\])*")|\s+', lambda m: m[1] or '', raw)+'\n'
    need(json.loads(raw, object_pairs_hook=distinct) == json.loads(compact, object_pairs_hook=distinct)
         == records['prices']['result'], 'price summary content')
    pages[PRICE_SUMMARY] = compact
    return pages, native


def stages(include=()):
    targets = [*CORE, *(name for tag in include for name in OPTIONAL[tag])]
    needed = set(targets)
    for label in targets:
        needed.update(ancestors(label))
    selected = [s for s in NEEDS if s in needed]
    if 'mr' in include:
        selected.append('mr-ratios')
    return selected


def references(include=()):
    files = {}
    for stage, sub in LAYERS:
        start = 11 if sub in (M, T) else 2
        for rel in ['curves.csv', *(f'figure-{i:02d}.svg' for i in range(start, 13))]:
            files[sub+'/'+rel] = stage
    groups = [
        ('finite', S, 'checks.csv starts.csv'),
        ('contrast', W, 'long-links.csv orbit.csv orbit-weights.csv'),
        ('contrast', S, 'paired.csv architecture.csv'),
        ('menus', P, 'candidates.csv refinement.csv refresh.csv architecture.csv'),
        ('finish', F, 'architecture.csv finish.csv pa.csv supply.csv phase_bounds.csv'),
        ('pairs', M, 'comparisons.csv effort.csv'),
        ('pairs', T, 'comparisons.csv effort.csv thresholds.csv ratio_steps.csv'),
        ('ap', G, 'bounds.csv pairs.csv price-ratio.svg interval/separation.csv'),
        ('prices', P, 'prices/summary.json'),
        ('mr', B, 'bounds.csv architectures.csv rules.csv signs.csv third.csv refined.csv '
                  'architecture-bounds.svg sign-gains.svg'),
        ('mr-integer', B, 'interval/separation.csv'),
        ('mr-ratios', B, 'interval/roles.csv interval/ratios.csv'),
    ]
    for tag, sub, filenames in groups:
        if tag in stages(include):
            for name in filenames.split():
                files[sub+'/'+name] = tag
    if 'prices' in include:
        for first, stop in zip(PRICE_CUTS, PRICE_CUTS[1:]):
            files[price_name(first, stop)] = 'prices'
    return files


def integrity(folders, include=()):
    signature = identify(code())
    records = {}
    need(set(folders) == set(stages(include)), 'requested stage set')
    for stage, dest in folders.items():
        if stage == 'mr-ratios':
            import ratio_stage as pair
            record, seal = pair.validated(dest, signature)
            prior, direct, expected = pair.inputs({k: folders[k] for k in pair.PARENTS}, signature)
            lineage = direct
            need(record['products'][pair.SEPARATION] == expected, 'two-sided ordering disagrees')
        else:
            record, seal = validated(dest, stage, signature)
            prior, direct, lineage = inputs(stage, {k: folders[k] for k in NEEDS[stage]}, signature)
        need(record['inputs'] == {k: v for k, (_, v) in prior.items()}
             and record['parents'] == direct and record['lineage'] == lineage,
             ('wrong input lineage', stage))
        for rel, expected in record['products'].items():
            need(digest(safe(dest/'coop', rel).read_bytes()) == expected,
                 ('changed result', stage, rel))
        records[stage] = record
    return records


def table(text):
    raw = list(csv.reader(io.StringIO(text)))
    need(len(raw) > 1 and len(raw[0]) == len(set(raw[0])), 'CSV header')
    head = raw[0]
    return [dict(zip(head, row, strict=True)) for row in raw[1:]]


def validate_layer(text, paired):
    seen = {}
    keyset = set()
    for r in table(text):
        f = int(r['figure'])
        x = float(r['x'])
        key = (f, x, r['case'], r['scheme'])
        need(key not in keyset and math.isfinite(x), ('duplicate or invalid coordinate', key))
        keyset.add(key)
        if f >= 11:
            need(x == float(r['limit']), 'protected-terminal axis')
        six = [float(r['sinr_'+str(i+1)]) for i in range(6)]
        need(all(v > 0 and math.isfinite(v) for v in six), ('physical score', key))
        low = min(six)
        total = math.fsum(math.log2(1.+v) for v in six)
        for name, value in [('minimum', low), ('sum_rate', total),
                            ('value', total if f == 12 else low)]:
            need(math.isclose(float(r[name]), value, rel_tol=1.e-10, abs_tol=1.e-10),
                 ('plotted quantity', key, name))
        need(float(r['max_power']) <= float(r['watts'])+1.e-7
             and float(r['gt']) <= float(r['limit'])+1.e-8
             and float(r['fixed_upper']) >= low-1.e-8, ('operating constraints', key))
        if f in (11, 12):
            identity = (x, r['case'], r['scheme'])
            if f == 11:
                seen[identity] = six
            else:
                need(seen[identity] == six, 'Figures 11 and 12 must share controls')
    counts = tuple(sum(f == i for f, *_ in keyset) for i in range(2, 13))
    need(counts == ((0,)*9+COUNTS[-2:] if paired else COUNTS), 'each figure population')
    return len(keyset)


def discrepancy(name, fresh, old):
    if fresh == old:
        return None
    if not name.endswith('.csv'):
        return dict(changed=True)
    a, b = list(csv.reader(io.StringIO(fresh))), list(csv.reader(io.StringIO(old)))
    if not a or not b or a[0] != b[0] or len(a) != len(b):
        return dict(schema_or_length=True, fresh=len(a), old=len(b))
    changed, outside, labels = 0, 0, 0
    max_abs, peak, first = 0., None, None
    for number, (x, y) in enumerate(zip(a[1:], b[1:], strict=True), 2):
        need(len(x) == len(y) == len(a[0]), ('CSV width', name, number))
        for col, u, v in zip(a[0], x, y, strict=True):
            if u == v:
                continue
            changed += 1
            if first is None:
                first = [number, col, u, v]
            try:
                left, right = float(u), float(v)
            except ValueError:
                labels += 1
                continue
            need(math.isfinite(left) and math.isfinite(right), ('non-finite value', name))
            delta = abs(left-right)
            if delta > max_abs:
                max_abs, peak = delta, [number, col, u, v]
            if not math.isclose(left, right, abs_tol=1.e-8, rel_tol=1.e-9):
                outside += 1
    return dict(fields=changed, outside=outside, changed_labels=labels, maximum=max_abs,
                at=peak, first=first)


def review(folders, include=(), reference=None):
    records = integrity(folders, include)
    counts, hashes, diffs = {}, {}, {}
    total_plots = 0
    pages, native = price_pages(folders, records) if 'prices' in include else ({}, {})
    for name, tag in references(include).items():
        if name in pages:
            text = pages[name]
        elif name not in records[tag]['products']:
            need(tag == 'finish' and not records[tag]['result']['release_counts'],
                 ('missing product', name))
            diffs[name] = dict(different_active_set=True)
            continue
        else:
            text = safe(folders[tag]/'coop', name).read_text(encoding='utf8')
        hashes[name] = digest(text.encode())
        if name.endswith('/curves.csv'):
            counts[name] = validate_layer(text, name in (M+'/curves.csv', T+'/curves.csv'))
        elif name.endswith('.svg'):
            need(ElementTree.fromstring(text).tag.endswith('}svg'), name)
            total_plots += 1
        if reference is not None:
            ref = safe(reference, name).read_text(encoding='utf8')
            d = discrepancy(name, text, ref)
            if d:
                diffs[name] = d
    need(len(counts) == 6 and sum(counts.values()) == 6208, 'six chart series')
    return dict(protocol='fresh-geometry-review-v1', source_id=identify(code()),
                ratio_sources=records.get('mr-ratios', {}).get('additional_sources', {}),
                stage_sources={tag: q['code'] for tag, q in records.items()},
                versions={tag: q['versions'] for tag, q in records.items()},
                stages={tag: q['result'] for tag, q in records.items()},
                rows=counts, plotted_rows=sum(counts.values()), plots=total_plots,
                native_price_hashes=native, hashes=hashes, compared=(len(hashes) if reference else 0), differences=diffs)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('workspace', type=Path)
    cli.add_argument('--include', nargs='+', choices=list(OPTIONAL), default=[])
    cli.add_argument('--reference', type=Path, help='optional published coop directory')
    cli.add_argument('--out', type=Path, help='new JSON file')
    cli.add_argument('--exact', action='store_true', help='also require identical normalized text')
    args = cli.parse_args()
    if args.exact and not args.reference:
        cli.error('--exact needs --reference')
    folders = {k: args.workspace.resolve()/k for k in stages(args.include)}
    summary = review(folders, args.include, args.reference.resolve() if args.reference else None)
    if args.out:
        save(args.out, summary)
    print(json.dumps({k: summary[k] for k in ('rows', 'plots', 'compared', 'differences')}, indent=2))
    if args.exact and summary['differences']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
