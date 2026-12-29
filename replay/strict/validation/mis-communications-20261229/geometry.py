"""Count legal offsets and evaluate the ideal dynamic benchmark before optimization."""
from collections import Counter
from math import prod
import numpy as np
from beams import HERE, read, require, positions, RHO


def designs():
    yield 7, [1, 2], [1, 1], 4, 2, 0
    yield 8, [2, 2], [1, 1], 4, 4, 0
    for n in (6, 8, 10):
        for k in (8, 16, 32):
            for r in range(1, n+1):
                for c in range(1, n+1):
                    yield 9, [n, n], [r, c], k, n*n, 0
    for n in (8, 10, 12):
        for k in (8, 16, 32):
            for j in range(n//2+1):
                yield 10, [n, n-j], [2*j, n//2], k, n*n, 1
                yield 10, [n-j, n], [n//2, 2*j], k, n*n, 2
    for k in range(2, 17, 2):
        for a in (1, 2):
            for b in (6, 4, 2):
                first, second = ([1, 64], [1, b*b]) if a == 1 else ([8, 8], [b, b])
                yield 11, first, second, k, 64, 0


def enumerate_rows():
    counts = Counter()
    for f, first, second, users, sms_size, scheme in designs():
        offsets = positions(first, second)
        m, n = prod(first), prod(second)
        require(n == offsets.shape[1], 'mobile aperture')
        if f == 10:
            require(m+n == sms_size, 'total elements')
        if n == 0:
            require(len(offsets) == 1, 'one unmodulated pattern')
        else:
            # Compare every window with an independent direct enumeration.
            count = 0
            for top in range(first[0]-second[0]+1):
                for left in range(first[1]-second[1]+1):
                    cells = [(top+i)*first[1] + left+j for i in range(second[0]) for j in range(second[1])]
                    require(offsets[count].tolist() == cells, 'row-major offset')
                    count += 1
            require(len(offsets) == count, 'inclusive endpoints')
        yield dict(figure=f, point=counts[f], first=first, second=second, K=users, scheme=scheme,
                   patterns=len(offsets), scheduling_entries=len(offsets)*users, SMS_elements=sms_size,
                   full_aperture=first == second, zero_second=n == 0, dynamic_snr=RHO*m*m if f == 11 else None)
        counts[f] += 1
    require(dict(counts) == {7:1, 8:1, 9:600, 10:108, 11:48}, 'dimensions')


def summarize(rows):
    stats = {}
    for f in range(7, 12):
        part = [r for r in rows if r['figure'] == f]
        stats[str(f)] = dict(configurations=len(part), patterns=sum(r['patterns'] for r in part),
                             starts_per_language=12000*len(part),
                             scheduling_entries=sum(r['scheduling_entries'] for r in part),
                             full_windows=sum(r['full_aperture'] for r in part),
                             zero_windows=sum(r['zero_second'] for r in part))
    return stats


if __name__ == '__main__':
    rows = list(enumerate_rows())
    require(rows == read(HERE / 'configurations.json'), 'stored geometry')
    require(summarize(rows) == read(HERE / 'dimensions.json'), 'panel counts')
    print(len(rows), 'geometry and offset checks')
