"""Rebuild the six parameter indexes from public records and check the 75 destinations."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import re
import runpy
from urllib.parse import unquote

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / 'replay'
PAPERS = {
    'hotspot': ('hotspot-satcom', 2, 10, 418),
    'coop': ('cooperative-satcom', 2, 13, 1408),
    'ma': ('two-timescale-ma', 3, 20, 346),
    'isac': ('rotatable-isac', 2, 17, 780),
    'communication': ('mis-communications', 7, 11, 759),
    'sensing': ('mis-sensing', 2, 16, 449),
}


def need(ok, *detail):
    if not ok:
        raise ValueError(detail)


def slug(title):
    title = re.sub(r'!?\[([^\]]+)\]\([^)]+\)', r'\1', title)
    return ''.join(c for c in title.lower() if c.isalnum() or c in ' -_').replace(' ', '-')


def references(doc, replay):
    body = doc.read_text(encoding='utf8')
    count = 0
    for link in re.findall(r'\]\(([^)\s]+)\)', body):
        if link.startswith('https://'):
            continue
        name, _, tag = unquote(link).partition('#')
        if not name:
            target = doc
        elif name.startswith(('../replay/', '../../replay/')):
            target = (replay / name.split('replay/', 1)[1]).resolve()
        else:
            target = (doc.parent / name).resolve()
        need((replay in target.parents or HERE in target.parents) and target.exists(), doc.name, link)
        if tag:
            if target.is_dir():
                target = target / 'README.md'
            if re.fullmatch(r'L\d+(?:-L\d+)?', tag):
                lo, hi = re.findall(r'\d+', tag)[0], re.findall(r'\d+', tag)[-1]
                need(1 <= int(lo) <= int(hi) <= len(target.read_bytes().splitlines()), 'source lines', link)
            else:
                data = target.read_text(encoding='utf8')
                anchors = {slug(t) for t in re.findall(r'^#+ (.*)$', data, flags=re.M)}
                need(tag in anchors, 'heading', link)
        count += 1
    return count


def gallery(replay):
    """Use only the first figure and data link per line. Other links are controls."""
    path = replay / 'coverage/GALLERY.md'
    lines = path.read_text(encoding='utf8').splitlines()
    for line in lines:
        if re.match(r'^\| \[\d+\]', line):
            links = re.findall(r'\]\(\.\./([^)]+)\)', line)
            need(links[0].endswith('.svg') and links[1].endswith('.csv'), line[:60])
            yield int(line.split(']')[0][3:]), line.split(' | ')[1], links[0], links[1]


def check(replay=DEFAULT):
    replay = Path(replay).resolve()
    main = HERE / 'README.md'
    live = main.read_text(encoding='utf8').splitlines()
    links = references(main, replay)
    panels = iter(gallery(replay))
    entries = pictures = 0
    for key, (code, first, last, expected) in PAPERS.items():
        folder = HERE / key
        # Run each regular checker, including the independent dimension and unit checks.
        validate = runpy.run_path(str(folder / 'index.py'))['check']
        validate(replay)
        with (folder / 'settings.csv').open(encoding='utf8', newline='') as stream:
            data = list(csv.DictReader(stream))
        totals = Counter(int(r['figure']) for r in data)
        need(len(data) == expected and {r['paper'] for r in data} == {code}, key, 'identity')
        need(set(totals) == set(range(first, last+1)), key, 'figure coverage')
        chapter = folder / 'README.md'
        source = chapter.read_text(encoding='utf8')
        links += references(chapter, replay)
        for f in range(first, last+1):
            n, label, picture, values = next(panels)
            need(n == f and source.splitlines().count(f'## 图 {f}') == 1, key, f, 'heading')
            line = (f'| [图 {f}]({key}/README.md#图-{f}) | {label} | {totals[f]} | '
                    f'[图](../replay/{picture}) · [数据](../replay/{values}) |')
            need(live.count(line) == 1, key, f, 'index')
        entries += len(data)
        pictures += len(totals)
        print(code, len(totals), 'figures,', len(data), 'rows')
    need(next(panels, None) is None and pictures == 75 and entries == 4160, 'scope')
    need(sum(s.startswith('| [图 ') for s in live) == 75, 'no extra figures')
    print(entries, 'index rows,', pictures, 'simulation figures,', links, 'local links checked.')
    return entries, pictures, links


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, default=DEFAULT)
    check(parser.parse_args().replay)
