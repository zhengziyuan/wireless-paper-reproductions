"""Extra diagnostic for nonpassing phase gradients. Keep the original winners."""
import argparse,json
from solve import (np,Path,ROOT,channel_law,projector,need,fields,pack,verify_solution,
                   draws,score_sample,TAU,P)
from shared_study import stage,phase_step,start_state,Active,active_step,physical

def finish(fun,p,scale):
    # Solve the local angular stationarity equations near the saved iterate.
    # Retain a step only when its residual drops and the objective is nondecreasing
    # to rounding precision. A small residual is not a global certificate.
    x=np.angle(p)
    def f(a):
        y,g=fun(np.exp(1j*a))
        return y/scale,g/scale
    y,g=f(x)
    track=[float(np.linalg.norm(g))]
    for _ in range(8):
        if track[-1]<1.e-7:break
        h=2.e-5
        J=np.array([(f(x+e)[1]-f(x-e)[1])/(2*h) for e in h*np.eye(len(x))]).T
        D=.5*(J+J.T)
        step=np.linalg.lstsq(D,-g,rcond=1.e-11)[0]
        for i in range(16):
            trial=x+step*2.**(-i)
            a,b=f(trial)
            if a>=y-2.e-11*max(1.,abs(y)) and np.linalg.norm(b)<track[-1]:
                x,y,g=trial,a,b
                track.append(float(np.linalg.norm(g)))
                break
        else:break
    return np.exp(1j*x),track

def run(folder=ROOT/'results'):
    rows=[]
    for f in sorted(folder.glob('B*.json')):
        q=json.loads(f.read_bytes())
        if not q['designs']:continue
        b=q['designs']['TwoStage']
        u=q['U'];k=16-u
        for t in b['trials']:
            if t['stopped']:continue
            z=channel_law('B',u,q['db'])
            fun=stage(z,projector(z))
            p0,s=start_state(u,t['seed'])
            p,h=phase_step(fun,p0,True)
            need(abs(h['residual']-t['phase_norm'])<1.e-8,'reconstructed gradient')
            p,trace=finish(fun,p,h['scale'])
            y,log=active_step(Active(fields(z,p),k,TAU,P,q['gate']),s)
            W=y['W']
            score,r=physical(z,p,W)
            v=dict(phase=pack(p),W=pack(W),sinr=r.tolist(),score=score)
            err=verify_solution(z,u,'TwoStage',v)
            sample=score_sample(draws(z,u),'TwoStage',p,W,k,TAU)
            rows.append(dict(case=q['case'],seed=t['seed'],residuals=trace,active=log['residual'],
                       stopped=bool(trace[-1]<=1.e-6 and log['residual']<=1.e-5),
                       change=score-t['score'],vs_winner=score-b['score'],
                       mean=sample['mean'],mean_vs_winner=sample['mean']-b['mc']['mean'],
                       error=err,design=v))
    return dict(rows=rows)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--results',default=ROOT/'results',type=Path)
    cli.add_argument('--out',type=Path,required=True)
    a=cli.parse_args()
    v=run(a.results)
    with a.out.open('x',encoding='utf8')as f:json.dump(v,f,allow_nan=False,separators=(',',':'))
