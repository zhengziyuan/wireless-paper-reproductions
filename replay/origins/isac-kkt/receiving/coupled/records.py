"""The exact final draw ledger and the controls required for paired angle tests.

No trial from an independent extra-budget study is folded into this baseline.
The compact checkpoint is needed only for the original selected states with
the surface present and no subsequent change. All promoted states are public.
"""
from pathlib import Path
import argparse
import csv
import io
import json
import math
import sys
from functools import lru_cache

import numpy as np

HERE = Path(__file__).resolve().parent
REC = HERE.parent
FINAL = REC/'final'
INDEPENDENT = REC/'corners/independent'
sys.path.insert(0, str(INDEPENDENT))
from angle_inputs import read, csv_rows, draws, require, key, PHYSICAL

CONFIG = read(PHYSICAL/'run.json')['settings'][:390]
METRICS = ('utility', 'rate', 'nmse')
LIMIT = 1.e-5
SIZE = 4535
N = SIZE+255
STEPS = [(1, REC)]+[(100+j, REC/'rounds'/f'round-{j:02d}') for j in range(1,9)]+[
    (200+j, FINAL/f'round-{j:02d}') for j in range(1,5)]


def ordinary(row):
    return max(float(row[name+'_residual']) for name in ('w','phase','rotation'))


def power(c):
    return 10.**((c[4]-30)/10.)


def provenance(i, stage, row):
    src = int(row['origin' if stage else 'source'])
    a,b = CONFIG[i], CONFIG[src]
    require(0<=src<390 and a[:4]==b[:4] and a[8]==b[8]==0 and
            (a[7]<0)==(b[7]<0) and a[7]>=b[7] and a[6]>=b[6], 'compatible angles, paths and array')
    scale = power(a)/power(b)
    if stage:
        require(abs(float(row['scale'])/scale-1.)<1.e-13,'power ratio')
    return src,scale


@lru_cache(None)
def ledger():
    """Replay all 39,000 final rows in the original decision order."""
    out = {}
    for i in range(390):
        records = csv_rows(REC.parent/'selected/results'/f'draws-{i:03d}.csv')
        require([key(r) for r in records]==[(i,j) for j in range(1,101)],'original sample order')
        out.update({key(r):(0,r) for r in records})
    for code,folder in STEPS:
        files = sorted((folder/'exchange').glob('changed-*.csv')) if code==1 else [folder/'updates.csv']
        history = [r for f in files for r in csv_rows(f)]
        require(history and len(set(map(key,history)))==len(history),'unique change per round')
        for row in history:
            pair = key(row)
            old = out[pair][1]
            for s in METRICS:
                require(abs(float(old[s])+float(row['change_'+s])-float(row[s]))<1.e-8,'paired change')
            out[pair] = code,row
    summary = csv_rows(FINAL/'summary.csv')
    require(len(summary)==390 and len(out)==39000,'ledger size')
    for i,r in enumerate(summary):
        records = [out[i,j] for j in range(1,101)]
        require(int(r['id'])==i and int(r['final_clear'])==100 and
                int(r['final_ordinary'])==sum(ordinary(t)<=LIMIT for _,t in records),'final stops')
        for code,t in records:
            provenance(i,code,t)
            require(abs(float(t['utility'])-float(t['rate'])+CONFIG[i][5]*float(t['nmse']))<1.e-8,
                    'receiving utility')
        for name in METRICS:
            scores = [float(t[name]) for _,t in records]
            require(abs(math.fsum(scores)/100-float(r['final_'+name]))<1.e-11 and
                    abs(np.std(scores,ddof=1)/10-float(r['final_'+name+'_se']))<1.e-11,
                    'final scores and standard errors')
    return out


@lru_cache(None)
def population():
    """One passing control per affected setting, with no look at the new scores."""
    data = ledger()
    failures = sorted(pair for pair,(_,t) in data.items() if ordinary(t)>LIMIT)
    control = []
    for i in sorted({i for i,_ in failures}):
        order = [(i, 1+(37*i+17+j)%100) for j in range(100)]
        control.append(next(p for p in order if ordinary(data[p][1])<=LIMIT))
    require(len(failures)==SIZE and len(control)+SIZE==N,'exception and control counts')
    return tuple(failures+control)


def complex_vector(z):
    a,b = np.asarray(z,float)
    return a+1j*b


def pack(w,phase,angles):
    return np.r_[w.real.ravel(),w.imag.ravel(),phase.real,phase.imag,angles]


def unpack(i,data):
    a,b,k = CONFIG[i][:3]
    m = a*b
    n = m*(m+k)
    u = np.asarray(data,float)
    require(u.shape==(2*n+78,) and np.isfinite(u).all(),'serialized control length')
    return complex_vector(u[:2*n].reshape(2,-1)).reshape(m,m+k),complex_vector(u[-78:-6].reshape(2,36)),u[-6:]


def assembled(i,j,state):
    a,b,k = CONFIG[i][:3]
    m = a*b
    w,t,r = state
    require(w.shape==(m,m+k) and t.shape==(36,) and r.shape==(6,) and
            np.max(abs(abs(t)-1.))<1.e-9 and abs(np.vdot(w,w).real/power(CONFIG[i])-1.)<1.e-9 and
            np.all(abs(r)<=np.repeat(np.maximum(CONFIG[i][6:8],0),3)*(np.pi/180)+1.e-15),
            'power, modulus, dimensions and angle box')
    return dict(setting=i, seed=j, cfg=np.asarray(CONFIG[i],float), w=w, phase=t, angles=r,
                sample=draws(m,k)[j-1,1+2*m*k:])


def originals():
    return [pair for pair in population() if not ledger()[pair][0] and CONFIG[pair[0]][7]>=0]


def blocks(states):
    """UTF-8 CSV records. The last variable-length field is a JSON number array."""
    chunk = io.StringIO()
    header = 'id,seed,control\n'
    chunk.write(header)
    num = 0
    for i,j in sorted(states):
        z = json.dumps(pack(*states[i,j]).tolist(),allow_nan=False,separators=(',',':'))
        line = f'{i},{j},"{z}"\n'
        if chunk.tell()+len(line)>780000:
            yield f'part-{num:02d}.csv',chunk.getvalue().encode('utf8')
            num += 1
            chunk = io.StringIO()
            chunk.write(header)
        chunk.write(line)
    if states:
        yield f'part-{num:02d}.csv',chunk.getvalue().encode('utf8')


def snapshot(paths):
    """Extract only the needed rows from selected/grazing.py output."""
    from scipy.io import loadmat
    required = set(originals())
    seen = set()
    states = {}
    for file in sorted(paths):
        library = loadmat(file,simplify_cells=True)
        jobs = library['jobs']
        for entry in jobs if isinstance(jobs,list) else [jobs]:
            i = int(entry['id'])-6000
            require(0<=i<390 and i not in seen and np.array_equal(entry['config'],CONFIG[i]) and
                    np.array_equal(entry['records'][:,0],np.arange(1,101)),'selected bank identity')
            seen.add(i)
            for j in range(1,101):
                if (i,j) in required:
                    values = tuple(entry[k][j-1] for k in ('w','phase','angle'))
                    assembled(i,j,values)
                    states[i,j] = values
    require(seen==set(range(390)) and states.keys()==required,'full source coverage')
    return dict(blocks(states))


def restore(root):
    data = {}
    for f in sorted(root.glob('part-*.csv')):
        for row in csv_rows(f):
            ij = key(row)
            require(ij not in data,'duplicate public checkpoint')
            data[ij] = unpack(ij[0],json.loads(row['control']))
    return data


@lru_cache(None)
def promoted():
    result = {}
    for code,folder in STEPS:
        if code==1:
            result[code] = [('extra',r) for f in sorted((REC.parent/'extension/states').glob('after-*.json'))
                            for r in read(f)]+[('receiving',r) for f in sorted((REC/'results').glob('group-*.json'))
                                               for r in read(f)]
            require(len(result[code])==2076,'first exchange pool size')
        else:
            inputs = sorted(folder.glob('trial-*.json'))
            require(inputs==[folder/f'trial-{i:03d}.json' for i in range(len(inputs))],'trial parts')
            result[code] = [('round',r) for f in inputs for r in read(f)]
    return result


@lru_cache(None)
def direct(i):
    return np.loadtxt(REC/'active/controls'/f'bs-{i:03d}.csv',delimiter=',',skiprows=1)


@lru_cache(None)
def checkpoints():
    states = restore(HERE/'starts')
    require(states.keys()==set(originals()),'exact checkpoint keys')
    return states


def packet(index):
    i,j = population()[index]
    stage,row = ledger()[i,j]
    src,ratio = provenance(i,stage,row)
    a,b,k = CONFIG[i][:3]
    m = a*b
    if CONFIG[i][7]<0:
        z = direct(i)[j-1]
        require(list(z[:3])==[j,stage,src] and abs(z[3]/ratio-1.)<1.e-13,'direct checkpoint labels')
        state = (complex_vector(z[7:].reshape(2,m,m+k)),np.ones(36,complex),np.r_[z[4:7],0.,0.,0.])
    elif stage:
        kind,item = promoted()[stage][int(row['label'])]
        require((kind,key(item))==(row['kind'],(src,j)),'promoted trial label and channel')
        q = item['state']
        state = (complex_vector(q['w']).reshape(m,m+k)*np.sqrt(ratio),
                 complex_vector(q['phase']),np.asarray(q['angles'],float))
    else:
        state = checkpoints()[i,j]
    return dict(assembled(i,j,state),index=index,stage=stage,origin=src,ref=row)


def write_new(folder,files):
    folder.mkdir(exist_ok=False,parents=True)
    for name,value in files.items():
        (folder/name).parent.mkdir(parents=True,exist_ok=True)
        with (folder/name).open('xb') as stream:
            stream.write(value)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('selected',type=Path,help='complete selected-*.mat directory from grazing.py')
    parser.add_argument('output',type=Path,help='new checkpoint directory')
    args = parser.parse_args()
    write_new(args.output,snapshot(args.selected.glob('selected-*.mat')))
    print('Extracted',len(originals()),'paired controls.')
