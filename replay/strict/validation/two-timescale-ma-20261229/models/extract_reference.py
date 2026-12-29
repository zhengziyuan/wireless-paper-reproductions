"""Re-read numeric chart paths from the pinned public preprint. No external calls."""
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re

DOCUMENT = '5a20dec563d50ef32b952792ec5d1984b671ee20fdeb36c61eee54ee87be1f81'
SOURCE = 'arXiv:2410.05912v2'
Y_LIMITS = {13: (9, 21), 14: (29, 35), 15: (7, 17), 16: (22, 32),
            17: (5, 37), 18: (5, 37), 19: (11, 24), 20: (9, 37)}
RGB = {'MRT': '0.859375 0.419922 0', 'ZF': '0.859375 0 0.419922',
       'MRT_corr': '0.153076 0.541016 0.26709', 'ZF_corr': '0.160889 0.450928 0.697266'}
LONG = re.compile(r'[\d.]+ [\d.]+ m\s+(?:[\d.]+ [\d.]+ l\s+){5,}S')
PAIR = re.compile(r'([\d.]+) ([\d.]+) [ml]')


def keys(fig):
    if fig < 17:
        return [f'{k}dB_{model}' for k in (15, 10, 5) for model in ('iid', 'corr')]
    if fig < 19:
        return [f'{alg}_N{n}' for alg in ('MRT', 'ZF') for n in (6, 4)]
    return ['ZF_enumeration', 'MRT_enumeration', 'ZF_SCA', 'MRT_SCA']


def chart(fig, body):
    """Use tick coordinates, including the offset of the last 5% tick in Fig. 18."""
    t = body.decode('latin1')
    low, high = Y_LIMITS[fig]
    step = 2 if fig in (17, 18, 20) else 1
    assert list(map(int, re.findall(r'\((\d+)\)Tj', t))) == list(range(low, high + 1, step))
    x = re.findall(r'\(([^()]+)\)', re.search(r'\[\(.*?\]TJ', t, re.S)[0])
    if fig < 17:
        expected = [1, *range(50, 601, 50)]
        axis = (1, 1, 600)
    elif fig == 17:
        expected, axis = [j / 10 for j in range(11)], (0, .02, 51)
    elif fig == 18:
        expected, axis = [j / 2 for j in range(11)], (0, .001, 51)
        assert all(label.endswith('%') for label in x[1:])
    else:
        expected = list(range(3, 19 if fig == 19 else 13))
        axis = (3, 1, len(expected))
    assert [float(label.strip('%')) for label in x] == expected
    y0 = 307.5 if fig == 18 else 300
    top = 2460
    x_end = {17: 3172.5, 18: 3127.48, 19: 3187.5, 20: 3187.5}.get(fig, 3157.5)
    width = 2827.5 if fig == 18 else x_end - 307.5
    assert f'307.5 {y0:g} {width:g} {top-y0:g} re' in t
    assert f'{x_end:g} {y0:g} m\n{x_end:g} 2460 l' in t
    assert f'{width+307.5:g} {y0:g} m\n307.5 {y0:g} l' in t
    assert f'{width+307.5:g} 2460 m\n307.5 2460 l' in t
    data = {}
    matches = list(LONG.finditer(t))
    if fig == 18:
        assert len(matches) == 8 and all(a.group() == b.group() for a, b in zip(matches, matches[4:]))
        matches = matches[:4]
    labels = keys(fig)
    assert len(matches) == (6 if fig < 17 else 4 if fig < 19 else 2)
    for num, (label, m) in enumerate(zip(labels, matches)):
        if fig < 17:
            mode = 'MRT' if fig in (13, 15) else 'ZF'
            color = RGB[mode + ('_corr' if num % 2 else '')]
        else:
            color = RGB[label.split('_')[0]]
        before = t[:m.start()]
        assert re.findall(r'([\d.]+ [\d.]+ [\d.]+) RG', before)[-1] == color
        if fig in (17, 18):
            assert (re.findall(r'\[([ \d.]+)\] 0 d', before) or [''])[-1].strip() == (
                '75 45' if num % 2 else '')
        pairs = PAIR.findall(m.group())
        assert len(pairs) == axis[2]
        for i, (x, y) in enumerate(pairs):
            assert abs(float(x) - (307.5 + (x_end - 307.5) * i / (len(pairs) - 1))) < .011
            assert y0 <= float(y) <= top
        data[label] = [float(y) for x, y in pairs]
    if fig >= 19:
        lines = list(re.finditer(r'307.5 ([0-9.]+) m\s+3187.5 \1 l\s+S', t))[-2:]
        assert len(lines) == 2
        for label, m in zip(labels[2:], lines):
            assert re.findall(r'([\d.]+ [\d.]+ [\d.]+) RG', t[:m.start()])[-1] == RGB[label.split('_')[0]]
            assert matches[1].end() < m.start()
            data[label] = [float(m[1])]
    return dict(form_sha256=sha256(body).hexdigest(), x_start=axis[0], x_step=axis[1],
                points=axis[2], vertical_units=[y0, top], rates=[low, high], ordinates=data)


def extract(path):
    from pypdf import PdfReader
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != DOCUMENT:
        raise ValueError('Expected the identified version of the paper')
    p = PdfReader(BytesIO(raw))
    assert len(p.pages) == 18
    charts = {}
    for f in range(13, 21):
        page = p.pages[14 if f < 19 else 15]
        body = page['/Resources']['/XObject'][f'/Fm{f-1}'].get_object().get_data()
        charts[str(f)] = chart(f, body)
    return dict(source=SOURCE, sha256=DOCUMENT, figures=charts)


def rates(charts, f):
    p = charts['figures'][str(f)]
    low, high = p['rates']
    y0, y1 = p['vertical_units']
    return {k: [low + (y-y0)*(high-low)/(y1-y0) for y in v] for k, v in p['ordinates'].items()}


if __name__ == '__main__':
    import argparse
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('pdf', type=Path)
    args = arg.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions required')
    archive = json.loads(Path(__file__).with_name('vectors.json').read_text(encoding='utf8'))
    assert extract(args.pdf) == archive
    print('Eight independent vector comparisons passed.')

