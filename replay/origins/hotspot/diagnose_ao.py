"""Fresh paired starts for a one-line indexing ablation in Figure 10."""
import time
from paired_ao import *

FOLDER=ROOT/'diagonal'
VARIANTS=('scalar','column')
CASES=[(u,db)for db in (0,10,20)for u in range(1,7)]


def collect(scene,db,count=50):
    u=scene['U']
    result=dict(U=u,db=db,count=count)
    for v in VARIANTS:
        rows=[];best=None;best_score=-np.inf
        for seed in range(count):
            r=history(scene,db,seed,v=='scalar')
            trajectory=r.pop('history')
            state={k:r.pop(k)for k in ('entering','angles','beam')}
            if r['terminal']>best_score:
                best_score=r['terminal']
                best=dict(seed=seed,**state)
            quality=[s['active']for s in trajectory]
            r.update(mean_iterations=float(np.mean([s['steps']for s in quality])),
                     max_iterations=max(s['steps']for s in quality),
                     max_residual=max(float(s['residual'])for s in quality),
                     min_multiplier=min(s['multiplier']for s in quality))
            r['recorded']=[round(s['recorded'],9)for s in trajectory]
            r['unit']=[round(s['unit'],9)for s in trajectory]
            r['accept']=''.join('1'if s['accept']else '0'for s in trajectory)
            rows.append(r)
        result[v]=dict(trials=rows,best=best)
    return result


def verify(scene,q):
    u=scene['U']
    need(q['U']==u and q['count']==50 and q['db']in (0,10,20),'experiment')
    x=physical(scene,q['db'],reflected=.04)
    gaps=[]
    for v in VARIANTS:
        z=q[v]
        trial=z['trials']
        top=max(trial,key=lambda r:r['terminal'])
        state=z['best']
        need(len(trial)==50 and top['seed']==state['seed'],'winner')
        for i,t in enumerate(trial):
            need(t['seed']==i and t['scalar']==(v=='scalar'),'seed alignment')
            need(len(t['accept'])==len(t['unit'])==len(t['recorded'])==t['steps']==CAPS[u-1],'trajectory')
            need(set(t['accept'])<=set('01')and t['accepted']==t['accept'].count('1'),'phase acceptance')
            need(abs(t['recorded'][-1]-t['terminal'])<1.e-8 and
                 abs(t['unit'][-1]-t['rate'])<1.e-8,'pre-phase observation')
            need(t['synchronized']>=t['terminal']-1.e-8 and t['terminal']>t['rate'] and
                 t['synchronized']>t['noise_included'],'noise convention')
            need(t['max_residual']<2.e-8 and max(t['max_dual_gap'],t['max_violation'])<1.e-6,'dual checks')
            if v=='column':
                need(t['max_objective_error']<1.e-7,'phase and active consistency')
                need(abs(t['recorded'][0]-q['scalar']['trials'][i]['recorded'][0])<1.e-8,'same initial solve')
        W=np.array(state['beam']['real'])+1j*np.array(state['beam']['imag'])
        check(x,u,W)
        obs=[*point(x,W,u,np.array(state['entering'])),*point(x,W,u,np.array(state['angles'])),protection(x,W,u)]
        ref=[top[k]for k in ('terminal','rate','synchronized','noise_included','protected')]
        gap=max(abs(np.array(obs)-ref))
        need(gap<1.e-8,'direct field verification')
        gaps.append(gap)
    return float(max(gaps))


def run():
    scenes=json.loads((ROOT/'scenes.json').read_bytes())
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--case',type=int,choices=range(len(CASES)),default=4)
    arg.add_argument('--count',type=int,choices=range(1,51),default=50)
    arg.add_argument('--output',type=Path)
    a=arg.parse_args()
    u,db=CASES[a.case]
    scene=scenes[u-1]
    v=collect(scene,db,a.count)
    if a.count==50:verify(scene,v)
    for k in VARIANTS:
        r=v[k]['trials'][v[k]['best']['seed']]
        print(k,u,db,r['seed'],r['terminal'],r['noise_included'],r['protected'])
    if a.output:
        with a.output.open('x',encoding='utf-8')as f:
            json.dump(v,f,allow_nan=False)


if __name__=='__main__':run()
