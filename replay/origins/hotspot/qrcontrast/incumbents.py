"""Recreate the legacy shifted path on two channels, testing all proposals.

Only these two probes require exact agreement with the old selector's local
choice indices. Different numerical libraries can resolve eigenvector phases
or nearly tied rounding candidates differently. The state-only check in
selection.replay_witness covers the archived points independently.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from selection import (qt, HERE, PREVIOUS, POWER, TARGET, K, PROPOSALS, compare,
                       proposals, field_terms, unpack, need, LN2, CYCLES)
from rounding_tables import csv_text


def probes(root=qt.STRICT):
    rows = []
    library = qt.solvers(root)
    _, lifted, _ = library
    with qt.limits(POWER,TARGET):
        arrays, _, _ = qt.inputs()
        for draw in (0,973):
            h,g,r,t = (x[draw] for x in arrays[:4])
            d = h[K:]
            cascade = r[:,:,None]*g[None]
            protected = h[:K]
            prior = json.loads((PREVIOUS/f'witness-{draw:04}.json').read_bytes())
            saved = {w['step']:w for w in prior['steps']['legacy']}
            phase = np.exp(1j*t)
            w,_ = qt.initial(h,g,r,t)
            level = qt.physical(d+phase@cascade,protected,w)[1]
            point = (phase,w,None,level)
            for cycle in range(1,CYCLES+1):
                s = qt.step(library,d,cascade,protected,point,draw,cycle,np.zeros(3))
                point = s['pair'][0]
                if cycle not in saved:
                    continue
                rec = saved[cycle]
                old = rec['rounding']
                # Verify the regenerated SDP solution and archived candidate fields.
                w = point[1]
                need(max(abs(w-unpack(rec['beam'])).ravel()) < 1.e-8, 'saved beam')
                phase = s['phase']
                phases,_ = proposals(s['V'],phase,draw,cycle)
                oldidx = (old['chosen'],old['log_only'])
                need((s['rc']['chosen'],s['rc']['log_only']) == oldidx, 'archived indices')
                for j,key in enumerate(('legacy','domain')):
                    need(max(abs(phases[oldidx[j]]-np.exp(1j*np.array(rec[key]))))<1.e-8, 'proposals')
                a = qt.physical(d+phase@cascade, protected, w)[0]
                b,signal,D = field_terms(d,cascade,w,phases,a)
                direct,score,ok,shifted,valid = compare(b)
                # Rebuild the shifted affine test separately on the same phases.
                c,B = lifted.affine(d,cascade,w,a,1.)
                p = np.column_stack((phases.conj(),np.ones(len(phases))))
                affine = c+np.column_stack([np.sum((p.conj()@M)*p,axis=1).real for M in B])
                passed = affine.min(axis=1)>1.
                need(bool(~passed[0])==old['rejected_first'] and sum(passed[1:])==old['valid'],
                     'archived shifted acceptance')
                need(np.max(abs(affine-(1.+b))) < 1.e-8, 'log identity')
                rates = np.log1p(abs(signal)**2 / D).sum(axis=1) / LN2
                # Isolate log(1+b) from log1p(b) after testing b directly.
                literal = np.zeros(PROPOSALS+1)
                literal[ok] = np.log2(1.+b[ok]).sum(axis=1)
                literal_id = int(literal.argmax())
                need(np.max(score[valid]-rates[valid])<1.e-7, 'minorant on every proposal')
                rows.append(dict(draw=draw,cycle=cycle,weak_user=int(b[0].argmin()+1),
                    min_b=float(b[0].min()),min_affine=float(affine[0].min()),before=float(rates[0]),
                    direct_strict=int(sum(ok[1:])),rounded_strict=int(sum(shifted[1:])),
                    affine_strict=int(sum(passed[1:])),direct_domain=int(sum(valid[1:])),
                    affine_index=oldidx[0],literal_index=literal_id,strict_index=direct[0],domain_index=direct[1],
                    affine_rate=float(rates[oldidx[0]]),literal_rate=float(rates[literal_id]),
                    strict_rate=float(rates[direct[0]]),domain_rate=float(rates[direct[1]]),
                    max_argument_error=float(np.max(abs(affine-(1.+b))))))
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    a = parser.parse_args()
    text = csv_text(probes())
    if a.output:
        with a.output.open('x',encoding='utf8',newline='') as out:
            out.write(text)
    else:
        print(text,end='')
