"""Check rotation and phase blocks when every bridge term vanishes."""
from pathlib import Path
import sys
import json
import numpy as np

HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    sys.path.insert(0,str(HERE.parent/'curves'))
from banks import raw
from paper_axes import need

LANES=('python','matlab')
# For each entry the flags denote BS rotation, RIS rotation and presence of a reflector.
FLAGS=((1,1,1),(1,0,1),(0,1,1),(0,0,1),(1,0,0),(0,0,0))


def load(p):
    return json.loads(p.read_bytes())


def features(paths):
    xy=np.stack([paths[k][:,2] for k in ('br','rb')])
    need(xy.shape==(2,2) and np.min(abs(xy))>1e-10,'grazing ray')
    on=xy>0.
    return dict(blocked=bool(not np.any(on[0]&on[1])),
                bs_hidden=bool(not on[0].any()),ris_hidden=bool(not on[1].any()),
                min_margin=float(np.min(abs(xy))),signs=on.astype(int).tolist())


def widths(case):
    if 'rotation_legend' not in case:
        return 90,90
    v=case['rotation_legend']
    a,b=case['point'],v['other_fixed_half_width_deg']
    return (a,b) if v['swept_array']=='BS' else (b,a)


def applicable(case,blocked):
    """Indices whose trajectories agree with a fixed BS and disabled bridge."""
    x,_=widths(case)
    return [i for i,(bs,ris,ref) in enumerate(FLAGS,1) if not (bs*x) and (not ref or blocked)]


def slot(row):
    return row['K'],*row['bs_shape'],row['b'],row['power'],row['rho']


def weights(row):
    v=np.asarray(row['w'])
    return v[...,0]+1j*v[...,1]


def endpoints(folder,begin,end):
    need(0<=begin<end<=2000 and begin%10==end%10==0,'complete endpoint pages')
    r=[x for a in range(begin,end,10) for x in load(folder/f'values-{a:04d}.json')]
    need([x['index']for x in r]==list(range(begin,end)),'endpoint index')
    return r

def certify(row,case,cfg):
    """Use the original complex fields, phasors and differentiation convention."""
    from core import initialize,evaluate,channel_base
    from figures import make_scenario
    from banks import scene_check
    i=row['index']
    c=make_scenario(case,cfg,i%100)
    paths=scene_check(c)
    proof=features(paths)
    z=[paths[tag][:,2] for tag in ('br','rb')]
    h,g,_,_,B,dB=channel_base(np.zeros(6),c)
    need(proof['blocked']==bool(not np.any(B)),'activation model')
    proof['index']=i
    proof['normal']=np.asarray(z).tolist()
    def details(p):
        moments=np.array([np.linalg.norm(p),p.sum().real,p.sum().imag])
        return moments.tolist()
    proof['moments']=[details(B)]+[details(dB[:,:,j]) for j in range(6)]
    if not proof['blocked']:return proof
    need(not np.any(dB),'bridge jacobian')
    direct=dict(c,br_gain_re=[0.]*2,br_gain_im=[0.]*2)
    w,t,r=initialize(c)
    trial=initialize(direct)
    need(np.array_equal(w,trial[0]) and not np.any(r) and np.all(t==1),'initialization')
    for lane in LANES:
        endpoint=row[lane]
        W=weights(endpoint)
        q,(_,phase,grad)=evaluate(W,t,r,c,gradients=True)
        need(not np.any(phase) and not np.any(grad[3:]),'free gradient')
        err=[abs(q[k]-endpoint[k])/max(1,abs(q[k]))for k in ('rate','nmse','iota','utility')]
        need(max(err)<1e-7,'terminal metrics')
        proof[lane]=[float(max(err)),float(abs(phase).max()),float(abs(grad[3:]).max())]
    return proof


def exchange(i,case):
    k,r,c,b,_,_=slot(case)
    p=raw(k,(r,c),i%100)
    gain=p['br_gain']
    return [i,r,c,b,*p['br'].ravel().tolist(),*p['rb'].ravel().tolist(),
            *gain.real.tolist(),*gain.imag.tolist()]


def cases20(plan):
    a=[v for f in plan[:4] for v in f['original_case_settings']]
    need(len(a)==20 and len(set(map(slot,a)))==20,'power and dimension settings')
    return a


def agreement(q,v):
    need(len(q)==len(v)==500,'panel')
    large=0.
    for a,b in zip(q,v,strict=True):
        need(a['index']==b[0] and a['blocked']==bool(b[1]) and abs(a['min_margin']-b[2])<1e-14,'ray check')
        d=np.ravel(a['moments'])
        need(len(d)==len(b[3:])==21,'bridge summaries')
        test=abs(d-b[3:])/np.maximum(1.,abs(d))
        if a['blocked']:need(max(test)==0,'matrix derivative')
        large=max(large,float(max(test)))
    need(large<1e-8,'independent moments')
    return large


def index_table(family,pages,features_by_index):
    rows=[]
    for j,c in enumerate(family['original_case_settings']):
        origin=pages.get(slot(c))
        if origin is None:
            continue
        group=features_by_index[origin]
        ids={str(k):[] for k in range(1,7)}
        for i,proof in enumerate(group):
            for key in applicable(c,proof['blocked']):
                ids[str(key)].append(i)
        rows.append(dict(setting=j,origin=origin,ids=ids))
    return rows


def groups(rows):
    return [rows[k:k+100]for k in range(0,len(rows),100)]


def count_tables(axes,bank):
    totals={}
    for key,items in axes.items():
        pairs=[(q['origin']*100+i,int(t))for q in items for t,ids in q['ids'].items()for i in ids]
        locations=[k for k,m in pairs]
        totals[key]=dict(scopes=len(items),slots=len(pairs),unique_states=len(set(locations)),
            unique_state_scheme_pairs=len(set(pairs)),
            returns_by_scheme=[sum(m==v for k,m in pairs) for v in range(1,7)],
            full_by_language={l:sum(bool(bank[k][l]['full'])for k in locations)for l in LANES},
            full_distinct_states={l:sum(bool(bank[k][l]['full']) for k in set(locations))for l in LANES})
    return totals


def shared(prefix,diagnostics,bank,paths):
    out=[]
    def compare(i,l,m,v,stop):
        idx=i+500
        if not paths[idx]['blocked'] or m not in (3,4):return
        if v is None:
            out.append([i,l,m,None,None])
            return
        r=bank[idx][l]
        delta=[abs(v[k]-r[k]) for k in ('utility','rate','nmse')]
        out.append([i,l,m,delta,stop==r['full'] if stop is not None else None])
    for b in prefix:
        for m,t in enumerate(b['schemes'],1):
            compare(b['index'],'python',m,t.get('state') if t['returned'] else None,
                    t.get('runtime',{}).get('full_stop') if t['returned'] else None)
    for t in diagnostics['endpoints']:
        # The independent re-evaluation names are checked against the export.
        if t['lane']=='python' and int(t['case'])<60:continue
        compare(int(t['case']),t['lane'],t['ordinal'],t if t['returned'] else None,None)
    return out


def collect(plan,reference,bank,earlier,diagnostics,pages,matlab):
    fixed=cases20(plan)
    need(len(pages)==len(matlab)==4 and len(bank)==2000,'population')
    diff=[agreement(p,q)for p,q in zip(pages,matlab,strict=True)]
    paths=[r for t in pages for r in t]
    need(len(paths)==2000,'paths')
    activations={(w['users'],w['rows'],w['cols'],w['b']):w['activation']for w in reference['entries']}
    for i,r in enumerate(paths):
        c=fixed[i//100]
        k,a,b,p=slot(c)[:4]
        z=features(raw(k,(a,b),i%100))
        need(i==r['index'] and all(z[f]==r[f]for f in ('signs','bs_hidden','ris_hidden','blocked')),'seed')
        need(int(r['blocked'])==activations[(k,a,b,p)][i%100][1],'channel bank')
    settings={slot(c):i for i,c in enumerate(fixed)}
    tables={u['family']:index_table(u,settings,groups(paths))for u in plan}
    totals=count_tables(tables,bank)
    extra=shared(earlier,diagnostics,bank,paths)
    return dict(panel=totals,indices=tables,blocked=sum(r['blocked']for r in paths),
        minimum_margin=min(r['min_margin'] for r in paths),matrix_errors=diff,overlaps=extra,
        terminal_error=max(r[l][0]for r in paths if r['blocked']for l in LANES),
        new_beam_optimizations=0)


def checked(plan,root,pages,native):
    earlier=[s for j in range(0,60,3) for s in load(root/f'earlier/prefix-{j:02d}.json')]
    bank=endpoints(root/'fixed/endpoints',0,2000)
    return collect(plan,load(root/'curves/arrays.json'),bank,earlier,load(root/'diagnostics.json'),pages,native)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--exchange',type=Path)
    p.add_argument('--all-fields',action='store_true')
    args=p.parse_args()
    plan=load(HERE.parents[3]/'coverage/isac-plan.json')
    cases=cases20(plan)
    if args.exchange:
        with args.exchange.open('xt',encoding='utf8')as f:
            json.dump([exchange(i,cases[i//100])for i in range(2000)],f,allow_nan=False)
    pages=[load(HERE/f'python-{j}.json')for j in range(4)]
    native=[load(HERE/f'matlab-{j}.json')for j in range(4)]
    if args.all_fields:
        root=HERE.parents[4]/'strict/rotatable-isac'
        sys.path.insert(0,str(root))
        cfg=load(root/'full_config.json')
        pages=[[certify(r,cases[r['index']//100],cfg)for r in endpoints(HERE.parent/'fixed/endpoints',j,j+500)]
               for j in range(0,2000,500)]
    result=checked(plan,HERE.parent,pages,native)
    print(json.dumps(result['panel'],indent=2))

