"""Export actual common channel matrices for MATLAB, 100 realizations per file."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import savemat, loadmat

HERE = Path(__file__).resolve().parent
HOT = HERE.parents[1] / 'hotspot-satcom'
sys.path.insert(0, str(HOT))
from final_ieee_scene import scene_from_config
from scenario_geometry import sample_scenario
from fig10_independent import require, check_close, complex_state


def matrices(folder, first=0, end=1000, state=None, check=None):
    """Use the solver's sampler here. verify_case13.py has an independent sampler."""
    folder = Path(folder)
    require(0 <= first < end <= 1000 and first % 100 == end % 100 == 0, 'block boundaries')
    require((state is None) == (first == 0), 'state for resumed draws')
    rng = np.random.default_rng(np.random.SeedSequence([3309957, 1, 271828]))
    if state is not None:
        rng.bit_generator.state = state
    cfg = scene_from_config(json.loads((HOT / 'statistical_final_ieee_defaults_config.json').read_text()), 1, 20)
    witness = json.loads((HERE / 'python/inputs.json').read_text())
    records = []
    for offset in range(first, end, 100):
        draws = [sample_scenario(cfg, rng) for _ in range(100)]
        for key, x in draws[0]['mean_inputs'].items():
            v = witness['mean_inputs'][key]
            check_close(x, complex_state(v) if isinstance(v, dict) else v, key, 1e-13, 1e-11)
        arrays = {k: np.stack([d[k] for d in draws], axis=-1)
                  for k in ('direct', 'nhu', 'cascade')}
        n = offset + 100
        if check is not None:
            check(n, rng.bit_generator.state)
        # Hash little-endian complex arrays instead of the dated MAT header.
        sha = hashlib.sha256()
        for x in arrays.values():
            sha.update(np.asarray(x, '<c16').tobytes(order='C'))
        path = folder / f'channels-{n:04}.mat'
        with path.open('xb') as stream:
            savemat(stream, dict(arrays, first=offset + 1, last=n), appendmat=False)
        saved = loadmat(path)
        require(all(np.array_equal(x, saved[k]) for k, x in arrays.items()), 'MAT round trip')
        records.append(dict(end=n, array_sha256=sha.hexdigest(), size=path.stat().st_size))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='new directory for ten temporary MAT files')
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=False)
    print(json.dumps(matrices(args.directory), indent=2))


if __name__ == '__main__':
    main()
