"""Paired primitive draws for the alternative array within the SST sensitivity test."""
import json
import numpy as np

from aperture import load, Wide
from replay import HERE, need
from sampling import estimate, DRAWS


def generate(root=HERE):
    return [dict(probe=z['probe'], methods=estimate(z, make=Wide)) for z in load(root)]


def verify(root=HERE):
    records = load(root)
    samples = json.loads((root/'aperture-samples.json').read_bytes())
    need(len(records) == len(samples), 'complete alternate samples')
    a, b = [], []
    for i, (r, q) in enumerate(zip(records, samples)):
        need(i == q['probe'] and r['methods'].keys() == q['methods'].keys(), 'aligned aperture')
        for k, sample in q['methods'].items():
            truth = r['methods'][k]
            error = np.abs(np.asarray(sample['sinr'])-truth['sinr'])
            a.extend(error/np.asarray(sample['se']))
            b.append(abs(sample['gt']-truth['gt'])/sample['gt_se'])
    return dict(draws=DRAWS, sinrs=len(a), sinr_q95=float(np.percentile(a, 95)),
                sinr_peak=float(max(a)), gt_q95=float(np.percentile(b, 95)), gt_peak=float(max(b)))


if __name__ == '__main__':
    print(verify())
