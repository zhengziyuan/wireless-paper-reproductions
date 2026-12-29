"""Standard complex draws for both languages and all three satellite factors."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
from scipy.io import savemat, loadmat


def standard(rng, u):
    # Preserve the original per-link and per-HU order, including the unused
    # trial phase draw. The satellite-to-RIS matrix is shared among HUs.
    def cn(shape):
        return (rng.standard_normal(shape) + 1j*rng.standard_normal(shape)) / np.sqrt(2)
    q = dict(direct=cn((u,16)), nhu=cn((16-u,16)), matrix=cn((25,16)),
             ground=np.stack([cn((25,)) for _ in range(u)]))
    rng.random(25)
    return q


def transfer(folder, u, start=0, stop=1000, source_state=None, check=None):
    if (u not in range(1, 7) or not 0 <= start < stop <= 1000 or start%100 or stop%100
            or (source_state is None) != (start==0)):
        raise ValueError('invalid draw range')
    rng = np.random.default_rng(np.random.SeedSequence([3309957, u, 271828]))
    if source_state is not None:
        rng.bit_generator.state = source_state
    results = []
    for offset in range(start, stop, 100):
        block = [standard(rng, u) for _ in range(100)]
        data = {k:np.stack([r[k] for r in block], axis=-1) for k in block[0]}
        last = offset+100
        if check:
            check(last, rng.bit_generator.state)
        digest = hashlib.sha256()
        for x in data.values():
            digest.update(np.asarray(x,dtype='<c16').tobytes(order='C'))
        path = Path(folder)/f'u{u}-normal-{last:04}.mat'
        with path.open('xb') as fp:
            savemat(fp, dict(data, users=u, first=offset+1, last=last), appendmat=False)
        readback = loadmat(path)
        if not all(np.array_equal(x, readback[k]) for k,x in data.items()):
            raise ValueError('MAT transport error')
        results.append(dict(last=last, array_sha256=digest.hexdigest()))
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('users', type=int, choices=range(1,7))
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=False)
    for record in transfer(args.directory, args.users):
        print(record['last'], record['array_sha256'])
