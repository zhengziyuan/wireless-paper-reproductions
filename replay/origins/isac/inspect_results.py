"""Read, summarize and verify the numerical evidence behind the chapter."""
import json
import csv
from pathlib import Path
import numpy as np
from channels import need
from records import tables
from plan import GROUPS,layout,STANDARD,SWEEP
from comparison import scores,average,paired
from budget import CASES,load_table as budget_table
from angular_grid import verify as dense_verify
from coplanar import check as fixed_bounds

HOME=Path(__file__).resolve().parent


def read(rel):
    return json.loads((HOME/rel).read_bytes())


def pack(a):
    return np.concatenate(tuple(a))


def budget_check():
    out={}
    for tag,ids in CASES.items():
        runs=[]
        for n in ids:
            path=f'budgets/{tag}-{n:03d}'
            data=budget_table((HOME/(path+'.csv')).read_text('utf8'))
            q=read(path+'.json')
            runs.append((q,data))
        if tag=='frozen':
            rows=[h['summary']for h,v in runs]
            out[tag]=dict(count=100*len(ids),
              cycles=runs[0][0]['policy']['cycles'],
              block_over_probe=average([v['block_minus_probe'][0]for v in rows]),
              joint_over_probe=average([v['joint_minus_probe'][0]for v in rows]),
              probe_under_block=sum(v['block_minus_probe'][2]for v in rows),
              probe_under_joint=sum(v['joint_minus_probe'][2]for v in rows),
              maximum_decrease=max(h['largest_loss']for h,v in runs))
        else:
            gains=pack(v['utility']-v['previous']for h,v in runs)
            initial=pack(v['first_stop']for h,v in runs).astype(bool)
            after=pack(v['stop']for h,v in runs).astype(bool)
            def describe(a):
                return dict(n=len(a),mean=float(a.mean())if len(a)else None,
                    quantiles=np.quantile(a,[.5,.9,.99,1.]).tolist()if len(a)else [],
                    above_001=int((a>.01).sum()))
            out[tag]=dict(first=int(initial.sum()),after=int(after.sum()),
                 previous_stop=describe(gains[initial]),previous_miss=describe(gains[~initial]),
                 all=describe(gains))
    return out


def packed_stats(data):
    families=dict(power0=(0,30),power2=(30,60),array=(60,90),users=(90,120),
                  range_added=(120,174),weight_added=(174,390),two_sided=(390,450))
    items,_=layout()
    out={}
    for tag,(a,b)in families.items():
        def joint(k):
            return pack(data[n][k]for n in range(a,b))
        stop=joint('joint_stop')>0.
        def gain(i):
            return scores(data[i],items[i].rho,'joint')[0]-scores(data[i],items[i].rho,'block')[0]
        out[tag]=dict(count=len(stop),block_stop=int(joint('block_stop').sum()),
             joint_stop=int(stop.sum()),cap=int(((~stop)&(joint('iterations')>=360)).sum()),
             stall=int(((~stop)&(joint('iterations')<360)).sum()),
             restricted=int((joint('restricted')>0).sum()),
             near_zero_overlap=int((joint('overlap')<1.e-12).sum()),
             near_unit_nmse=int((joint('nmse')>=1.-1.e-10).sum()),
             joint_gain=average(pack(gain(i)for i in range(a,b))),
             maximum_residual=[float(joint(k).max())for k in
                ('w_residual','phase_residual','rotation_residual')])
    return out


def comparisons(stats,data):
    points,keys=layout()
    out={}
    for group in ('power0','power2','array','users','rear-power','rear-array','weights'):
        xx=list(GROUPS[group][1])
        for label in list(STANDARD)[1:]:
            q=[]
            for x in xx:
                i,j=keys[group,x,'Rot+Rot'],keys[group,x,label]
                rho=points[i].rho
                a=scores(data[i],rho,'joint')[0]
                b=scores(data[j],rho,'joint')[0]
                q.append(paired(a-b))
            u=np.asarray(q)
            out.setdefault(group,{})[label]=dict(n=len(q),higher=int((u[:,0]>1.e-8).sum()),
               lower=int((u[:,0]<-1.e-8).sum()),above_two_se=int((u[:,0]>2.*u[:,1]).sum()),
               minimum=float(u[:,0].min()),maximum=float(u[:,0].max()))
    return out


def order(stats):
    _,keys=layout()
    def curve(group,method,metric,label):
        return np.asarray([stats['means'][method][keys[group,x,label]][metric]
                       for x in GROUPS[group][1]])
    out={}
    for group in ('power0','power2','range','weights','rear-power'):
        measures=(1,2)if group=='weights'else (0,)
        labels=SWEEP if group=='range'else STANDARD
        for label in labels:
            q={}
            for mode in ('joint','reuse'):
                pair=[]
                for j in measures:
                    ys=curve(group,mode,j,label)
                    diff=np.diff(ys)*(1 if group=='weights'else -1)
                    pair.append(dict(start=float(ys[0]),end=float(ys[-1]),
                      reversals=int((diff>1.e-8).sum()),maximum=float(max(0.,diff.max()))))
                q[mode]=pair
            out.setdefault(group,{})[label]=q
    return out


def audit():
    data=tables()
    stats=read('statistics.json')
    _,keys=layout()
    visible={}
    for p in (HOME/'controls').glob('control-*.json'):
        for h in json.loads(p.read_bytes())['visibility']:
            visible[h['id']]=h
    need(sorted(visible)==list(range(450)),'visibility rows')
    archive=[keys['rear-array',m,'Fix+Fix']for m in range(4,9)]
    mirror=min(float(data[i]['nmse'].min())for i in archive)
    need(mirror>=.5-1.e-9,'coplanar mirror constraint')
    matched=read('matched.json')
    control=read('gates.json')
    by_group={}
    for label in ('power0','power2','array','users','rear-power','rear-array'):
        z=[h['mixed_minus_absent'][0]for h in control if h['axis']==label]
        by_group[label]=dict(positive=sum(x>1.e-8 for x in z),count=len(z),
                            mean=average(z),minimum=min(z),maximum=max(z))
    gaps={}
    for group in ('array','users'):
        rows=[q for q in matched if q['axis']==group]
        gaps[group]=dict(maximum=max(abs(h['matched']-h['raw'])for h in rows),
           count=len(rows),better_prefix=sum(v.get('lower_user_wins',0)for v in rows))
    total=read('matlab.json')
    native=dict(total=sum(z['count']for z in total.values()),
                fields=max(max(z['peak'][:8])for z in total.values()),
                derivatives=max(max(z['peak'][8:])for z in total.values()))
    need(native['total']==61000,'full native check count')
    return dict(budgets=budget_check(),families=packed_stats(data),
      retained=[dict(id=i,checks=visible[i]['scale_checks'])for i in sorted(visible)if visible[i].get('scale_checks')],
      effects=comparisons(stats,data),directions=order(stats),native=native,
      two_sided_floor_test=mirror,nominal_power=[visible[n]for n in (*range(12,18),*range(42,48))],
      gates=by_group,matched=gaps,dense_change=dense_verify(),bounds=fixed_bounds(data))


if __name__=='__main__':
    print(json.dumps(audit(),indent=2,allow_nan=False))
