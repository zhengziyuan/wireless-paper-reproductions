"""Independent fixed-beam AP polishing after envelope ascent, without changing a score table."""
import argparse
import json
from pathlib import Path
import numpy as np

from search import (HERE, channels, grid, need, price, recover, maximum,
                    FailedStep, GRADIENT, designs)
from moments import inner, norm2

MARGIN = 1.e-10
BLOCK = 1.e-7
CYCLES = 20


def matrices(ch, beam, k):
    """Quadratic numerator, denominator and irreducible constant for one receiver."""
    a = inner(beam,ch.a[:,k,None])
    d = inner(beam,ch.d[:,k,None])
    response = np.concatenate((d[...,None], a[...,None]*ch.cascade[:,k,None,:]), axis=2)
    main = response[:,k].copy()
    response[:,k] = 0.
    other = np.vstack((response.reshape(-1,ch.m+1), np.r_[ch.gd[k],ch.g[k]]))
    constant = 1.+ch.gv[k]+np.sum(ch.white[:,k,None]*norm2(beam)+ch.rank*abs(a)**2)
    A = main.conj().T@main
    B = other.conj().T@other
    B[0,0] += constant
    return A, B, constant


def derivatives(a, b, phase):
    """Gradient and Hessian in real RIS angles. Index zero is the constant."""
    x = np.r_[1.,phase]
    v = b@x
    d = np.vdot(x,v).real
    f = np.vdot(x,a@x).real/d
    H = a-f*b
    q = x.conj()*(H@x)
    angular = 2*q.imag/d
    denom = 2*(x.conj()*v).imag
    second = 2*((x.conj()[:,None]*H*x[None,:]).real-np.diag(q.real))
    J = (second-np.outer(denom,angular)-np.outer(angular,denom))/d
    return float(f), angular[1:], .5*(J[1:,1:]+J[1:,1:].T)


def step(a, b, phase):
    """At most three local Newton moves with a shifted Hessian."""
    current = phase.copy()
    level, grad, J = derivatives(a,b,current)
    start = level
    probes = 0
    moves = 0
    for _ in range(3):
        norm = np.linalg.norm(grad)
        if norm <= 2.e-9:
            break
        shift = max(0., np.linalg.eigvalsh(J)[-1]+1.e-7*max(1., np.linalg.norm(J,np.inf)))
        delta = np.linalg.solve(shift*np.eye(len(J))-J, grad)
        delta /= max(1.,maximum(delta)/.05)
        for j in range(10):
            probes += 1
            t = .5**j
            z = current*np.exp(1j*t*delta)
            new, g, H = derivatives(a,b,z)
            if new >= level-1.e-12*max(1.,level) and np.linalg.norm(g) <= (1.-.02*t)*norm:
                level, grad, J, current = new, g, H, z
                moves += 1
                break
        else:
            break
    return current, dict(gain=level-start, moves=moves, probes=probes,
                         after=float(np.linalg.norm(grad)))


def check_curvature(p):
    """Per-receiver Hessian-vector finite differences before any polishing."""
    worst = 0.
    for k, z in enumerate(p.x.phase):
        A, B, _ = matrices(p.x.ch,p.sol['v'],k)
        f, _, J = derivatives(A,B,z)
        need(abs(f-p.sol['sinr'][k]) < 1.e-8, 'per-terminal angle ratio')
        d = np.cos(.43*(1.+np.arange(len(z)))+k)
        d /= np.linalg.norm(d)
        eps = 1.e-5
        low, high = [derivatives(A,B,z*np.exp(1j*t*d))[1] for t in (-eps,eps)]
        target = J@d
        diff = maximum((high-low)/(2*eps)-target)/max(1.,maximum(target))
        need(diff < 1.e-6, 'direct AP Hessian test')
        worst = max(worst,diff)
    return worst


def residual(p):
    return max(p.block_norm()/BLOCK,maximum(p.grad)/GRADIENT)


def solve_blocks(f, label, p):
    """A separate control. Preserve the better-scoring policy in the original table."""
    trace = []
    start = p.g
    first = p.block_norm()
    check = check_curvature(p)
    reason = 'cycles'
    for i in range(CYCLES):
        if residual(p) <= 1.:
            break
        entries = []
        new = p.x.phase.copy()
        for u, z in enumerate(p.x.phase):
            A, B, _ = matrices(p.x.ch,p.sol['v'],u)
            new[u], info = step(A,B,z)
            entries.append(info)
        trial = dict(index=i+1, local=entries)
        trace.append(trial)
        try:
            q = price(p.x.ch,'AP-AO',new,p.sol,True)
        except FailedStep as exc:
            reason = 'power'
            trial['failure'] = str(exc)
            break
        trial.update(value=q.g,upper=q.sol['upper'],gap=q.sol['gap'],active=q.mask,
                     watts=float(max(q.sol['power'])),gt=q.sol['gt'],
                     gradient_inf=maximum(q.grad),block=q.block_norm(),face=q.sol.get('face'))
        if not q.sol['certified']:
            reason = 'unclosed'
            break
        if q.g < start-MARGIN*max(1.,start):
            reason = 'lower'
            break
        if residual(q) >= residual(p):
            reason = 'residual'
            break
        trial['accepted'] = True
        p = q
    if residual(p) <= 1.:
        reason = 'gradient'
    return dict(figure=f, name=label, initial=start, first_block=first, hessian_error=check,
                trace=trace, stop=reason, final=p.record(), gradient=p.grad.tolist())


def run(folder, wide):
    case = []
    for f, tag, cfg in grid():
        primary = json.loads((folder/f'{tag}-AP-AO.json').read_bytes())
        need(primary['settings']==cfg.fields() and primary['case']==tag, 'starting design')
        case.append((f,tag,cfg,primary))
    if wide:
        [cfg] = [p for f,x,p in designs() if f==6 and x==45]
        need(wide['settings']==cfg.fields() and wide['case']=='M054', 'long-aperture control')
        case.append((6,'M054',cfg,wide))
    out = []
    for f, tag, cfg, row in case:
        p = recover(channels(cfg,'sphere')[0][0], 'AP-AO', row['paths'][row['selected']]['end'])
        out.append(solve_blocks(f,tag,p))
    return out


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--records', type=Path, default=HERE/'records')
    cli.add_argument('--wide', type=Path, help='separate Figure 6 45-subsurface JSON')
    cli.add_argument('--out', type=Path, required=True, help='new JSON file')
    args = cli.parse_args()
    result = run(args.records,json.loads(args.wide.read_bytes()) if args.wide else None)
    with args.out.open('x',encoding='utf-8',newline='\n') as fp:
        json.dump(result,fp,separators=(',',':'),allow_nan=False)
        fp.write('\n')
    print('checked',len(result),'balanced',sum(p['stop']=='gradient' for p in result))
