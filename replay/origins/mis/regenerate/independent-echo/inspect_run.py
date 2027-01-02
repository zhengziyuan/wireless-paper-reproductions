"""Audit a complete nine-target run in isolation. No optimizer imports."""
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

import batch_inputs as direct
from batch_inputs import require


DB = 10./np.log(10.)
LAWS = tuple(direct.COEFFICIENT)
PLAN = dict(study='nine', scene=dict(ms1=[20,20], ms2=[16,16], Kphi=3, Ktheta=3, power_dbm=30),
            starts=6000, blocks=188, paired=direct.COEFFICIENT, inner=8, outer=30,
            extension=900, second=80)
ROOT = Path(__file__).resolve().parents[2]
SETTINGS = ROOT.parents[1]/'strict/validation/mis-sensing-closed-20261229/settings.json'
PARTS = ('screen','continued','curvature','uniform','linear')
FOOT = ('extra','champions','winners','outcome','screening')
CHARTS = sorted([f'echo-{stem}{ext}' for stem in ('02','03','03-screen','02-gain','03-gain')
                 for ext in ('.csv','.svg','-recovered.svg')] +
                [f'echo-{stem}{ext}' for stem in ('05','06','05-replayed','06-replayed')
                 for ext in ('.csv','.svg')])
KEYS = ['law','trial','before','after','early_winner','bfgs_steps','bfgs_calls','changes',
        'bfgs_pass','second_steps','second_calls','gradient','slack','passed']


def inputs():
    return dict(plan=PLAN, target_order_deg=[[a,p] for p in (30,50,70) for a in (0,45,90)],
                pitch_wavelengths=1./3., offset_order='row*5+column',
                stream=dict(seed=direct.SEED,multiplier=direct.MULTIPLIER,modulus=direct.M,
                            placement=direct.SKIP,phases=direct.SIZE,bytes='uint32 little endian'),
                blocks=dict(first=0,stop=188,usual=32,last=16),
                tolerances=dict(gradient=1.e-5,slack=1.e-6,physical=1.e-7,replay=1.e-8),
                repair_caps=[400,900,400])


def read(p):
    return json.loads(p.read_bytes())


def digest(x):
    raw = json.dumps(x,sort_keys=True,allow_nan=False,separators=(',',':')).encode('ascii')
    return hashlib.sha256(raw).hexdigest()


def records(root,group):
    out = {}
    for p in sorted((root/group).glob('ensemble-*.json')):
        for state in read(p):
            key = state['index'],state['law']
            require(key not in out,'unique leader state')
            out[key] = state
    return out


def screening(root):
    """Allow different file boundaries when the experiments share block boundaries."""
    packets = [q for p in sorted((root/'ensemble').glob('batch-*.json')) for q in read(p)]
    expected = [(j*32,law) for j in range(188) for law in LAWS]
    require([(q['first'],q['law']) for q in packets]==expected,'188 paired screening blocks')
    return packets


def block(root,j,packets):
    screened = packets[2*j:2*j+2]
    uniform = read(root/'allstarts'/'results'/f'block-{j:03d}.json')
    linear = read(root/'linear'/f'linear-block-{j:03d}.json')
    for s in screened:
        s.pop('elapsed',None)  # Timing is not trajectory data.
    return screened,uniform,linear


def paths(root=ROOT):
    """The reference files read by the compact comparison."""
    yield from sorted((root/'ensemble').glob('batch-*.json'))
    for j in range(188):
        yield root/'allstarts'/'results'/f'block-{j:03d}.json'
        yield root/'linear'/f'linear-block-{j:03d}.json'
    for group in ('continued','curvature'):
        yield from sorted((root/group).glob('ensemble-*.json'))
    yield root/'paired-paths.json'
    for tag in FOOT:
        yield root/'allstarts'/('summary.json' if tag=='screening' else tag+'.json')
    for ext in ('.svg','.csv'):
        yield root/'allstarts'/('distribution'+ext)
    for name in CHARTS:
        yield root/'figures'/name


def load_matrix(path,a,b):
    m = loadmat(path,simplify_cells=True)
    z = m['steps']
    require(list(m['keys'])==KEYS and z.shape==(2*(b-a),688) and np.isfinite(z).all(),
            'MAT phase exchange')
    return np.split(z,2)


def endpoint(a,b,n,t,s,g,v,leader,refined,mat):
    """Check block coherence, stopping flags and all available phase vectors."""
    for packet in (s,g,v):
        require((packet['law'],packet['first'],packet['stop'])==(t,a,b),'paired start IDs')
    raw = np.array(s['raw'])
    r = np.array(g['rows'])
    slots = np.array(g['slots'])
    weights = np.array(g['weights'])
    require(r.shape==(b-a,13) and np.isfinite(r).all() and
            np.array_equal(r[:,0],np.arange(a,b)),'uniform rows')
    require(max(abs(raw[:,3]-r[:,1]))<1.e-8 and min(r[:,2]-r[:,1])>=-1.e-9 and
            max(g['replay_error'],v['max_error'])<1.e-8,'same inputs and nondecreasing incumbent')
    winner = s['winner']
    require(leader['seed']==winner and np.array_equal(r[:,3],r[:,0]==winner),
            'all screened leaders')
    require((refined is None)==leader['certificate']['passed'],'second-pass eligibility')
    winner_record = refined if refined is not None else leader
    require(winner_record['seed']==winner and
            abs(winner_record['terminal']-r[winner-a,2])<1.e-8,'reused leader')
    require(np.all(r[:,3:]>=0.) and np.all(r[:,4]<=900) and np.all(r[:,8]<=80) and
            np.all(r[r[:,7]==1,8]==0),'uniform work budgets')
    passed = (r[:,10]<=1.e-5) & (r[:,11]<=1.e-6)
    require(np.array_equal(passed,r[:,12]),'stopping flags')
    top = int(np.argmax(r[:,2]))
    require(g['winner']==top+a,'uniform block winner')
    examples = {e['trial']-a:e['x'] for e in g['example']}
    require(len(examples)==len(g['example']) and set(examples)=={top,*np.flatnonzero(~passed)},
            'each winner and every miss')
    require(slots.shape==weights.shape==(b-a,9) and np.isin(slots,np.arange(25)).all()
            and weights.min()>=-1.e-11 and max(abs(weights.sum(axis=1)-1.))<1.e-9,'slots and duals')
    idx = np.array(sorted(examples))
    x = np.asarray([examples[i] for i in idx])
    if mat is not None:
        require(np.all(mat[:,0]==n) and
                np.array_equal(mat[:,1:32],np.column_stack((r,slots,weights))) and
                np.array_equal(mat[idx,32:],x),'MAT and JSON agreement')
        idx = np.arange(b-a)
        x = mat[:,32:]
    err = direct.residuals(t,x,slots[idx],weights[idx],r[idx,2],r[idx,10],r[idx,11])
    require(np.asarray(s['average']).shape==(30,8) and np.asarray(v['sums']).shape==(30,2),
            'trajectory shapes')
    return r,top,slots,weights,len(idx),err


def repairs(foot,table):
    expected = {(law,i) for law in LAWS for i in np.flatnonzero(table[law][:,12]==0)}
    score = {law:table[law][:,2].copy() for law in LAWS}
    passed = {law:table[law][:,12].copy() for law in LAWS}
    errors = np.zeros(4)
    for e in foot['extra']:
        k,i = e['law'],e['trial']
        require((k,i) in expected and abs(e['initial']-score[k][i])<1.e-9,'repair input')
        expected.remove((k,i))
        steps = e['steps']
        require(1<=len(steps)<=3,'repair attempts')
        prior = e['initial']
        for z,limit in zip(steps,(400,900,400)):
            require(z['cap']==limit and 0<=z['steps']<=limit and z['value']>=prior-1.e-9,
                    'repair budget and monotonicity')
            prior = z['value']
        require(abs(e['score']-prior)<1.e-8 and
                e['passed']==(e['gradient']<=1.e-5 and e['slack']<=1.e-6),'repair score and stop')
        vec = [np.asarray([e[key]]) for key in ('x','slots','weights','score','gradient','slack')]
        errors = np.maximum(errors,direct.residuals(k,*vec))
        score[k][i],passed[k][i] = e['score'],e['passed']
    require(not expected,'all failed uniform stops included')
    return score,passed,errors.tolist()


def read_one(root,*,reference=False,with_mat=False):
    """Validate a completed run before any paired numerical comparison."""
    if not reference:
        require(read(root/'plan.json')==PLAN,'nine-target plan')
    history = read(root/'paired-paths.json')
    require([q['law'] for q in history]==list(LAWS),'selected path order')
    packets = screening(root)
    leader = records(root,'continued')
    refined = records(root,'curvature')
    require(set(leader)=={(j,t) for j in range(188) for t in LAWS} and
            set(refined)=={k for k,v in leader.items() if not v['certificate']['passed']},
            '376 leaders and all requested second passes')
    foot = {}
    for tag in FOOT:
        file = 'summary' if reference and tag=='screening' else tag
        foot[tag] = read(root/'allstarts'/(file+'.json'))
    if reference:
        foot['screening'].pop('native',None)  # Public summaries carry the earlier cross-check.
    values = {t:[] for t in LAWS}
    seen = 0
    fingerprints = []
    screen_error = 0.
    endpoint_error = np.zeros(4)
    data = {k:dict(average=np.zeros((30,8)),linear=np.zeros((30,2)),blocks=[]) for k in LAWS}
    for j,stream in enumerate(direct.serial_digests()):
        a,b = j*32,min(6000,j*32+32)
        groups,allstarts,linear = block(root,j,packets)
        computed,err = direct.check(j,groups)
        require(stream==computed,'uninterrupted serial stream and independent block indexing')
        screen_error = max(screen_error,err)
        phases = load_matrix(root/'mat'/f'block-{j:03d}.mat',a,b) if with_mat else (None,None)
        parts = [groups,[leader[j,t] for t in LAWS],[refined.get((j,t)) for t in LAWS],allstarts,linear]
        stamps = {name:digest(item) for name,item in zip(PARTS,parts,strict=True)}
        state_hash = ''
        if with_mat:
            packed = np.vstack(phases).astype('<f8',copy=False)
            state_hash = hashlib.sha256(packed.tobytes(order='C')).hexdigest()
        fingerprints.append(dict(block=j,first=a,stop=b,stream=stream,state=state_hash,**stamps))
        for n,(t,s,g,v,m) in enumerate(zip(LAWS,groups,allstarts,linear,phases,strict=True)):
            items = endpoint(a,b,n,t,s,g,v,leader[j,t],refined.get((j,t)),m)
            r,top,slots,weights,count,err = items
            seen += count
            endpoint_error = np.maximum(endpoint_error,err)
            values[t].append(np.column_stack((r,slots,weights)))
            data[t]['average'] += (b-a)*np.asarray(s['average'])/6000.
            data[t]['linear'] += np.asarray(v['sums'])/6000.
            data[t]['blocks'].append((s['winner'],g['winner']))
            if 'short' not in data[t] or data[t]['short']['peak']<s['peak']:
                data[t]['short'] = s
    table = {k:np.vstack(v) for k,v in values.items()}
    require(all(a.shape==(6000,31) for a in table.values()),'all 12000 outcomes')
    score,passed,repair_error = repairs(foot,table)
    report = {}
    for t,h in zip(LAWS,history,strict=True):
        z = table[t]
        out = foot['outcome'][t]
        uniform = foot['winners'][t]
        champion = foot['champions'][t]
        short = data[t]['short']
        data[t]['selected'] = np.array(h['history'])
        data[t]['champion'] = champion
        require(h['trial']==short['winner']==np.argmax(z[:,1]) and h['steps']==short['raw'][h['trial']%32][4],
                'fixed-budget path ID and update')
        require(uniform['trial']==np.argmax(z[:,2]) and abs(uniform['score']-max(z[:,2]))<1.e-8,
                'uniform-budget maximum')
        require(champion['trial']==out['trial'] and abs(champion['score']-max(score[t]))<1.e-8 and
                abs(champion['score']-score[t][out['trial']])<1.e-8 and
                abs(out['best_db']-DB*champion['score'])<1.e-7,'final maximum')
        missed = int(np.sum(1.-passed[t]))
        extra = int(np.sum(1.-z[:,12]))
        require((out['tested'],out['extra'],out['unresolved'])==(6000,extra,missed),'coverage')
        best = champion['trial']
        report[t] = dict(starts=6000,screen_trial=h['trial'],screen_db=DB*short['peak'],
                         uniform_trial=uniform['trial'],uniform_db=DB*uniform['score'],
                         bfgs_passed=int(sum(z[:,7])),uniform_passed=6000-extra,
                         repairs=extra,final_passed=6000-missed,final_trial=best,final_db=out['best_db'],
                         final_winner_short_rank=1+int(np.sum(z[:,1]>z[best,1]+1.e-8/DB)),
                         block_winner_changes=sum(a!=b for a,b in data[t]['blocks']))
    totals = dict(leaders=len(leader),leader_extensions=len(refined),
                  uniform_vectors=seen,screen_physical=screen_error,
                  uniform_errors=endpoint_error.tolist(),repair_errors=repair_error,by_law=report)
    hashes = dict(paths=digest(history),**{key:digest(v) for key,v in foot.items()})
    return dict(summary=totals,blocks=fingerprints,hashes=hashes,table=table,
                final=score,passed=passed,data=data)
