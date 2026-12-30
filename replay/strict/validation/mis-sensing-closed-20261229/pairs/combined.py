"""Combine the direction bounds with observations and test attained designs."""
from corners import *
import json

def combine(tables,pre,revised,obs,curves,report):
    cover=report['readings']
    tally={}
    closed=[[],[]]
    gaps=[[],[]]
    for i,(z,r)in enumerate(zip(cover,pre['rows'],strict=True)):
        key=z['key']
        f=z['figure']
        need((r['figure'],r['key'],r['label'],r['x'])==(f,key,z['label'],z['x']),'coordinate')
        top=report['preprint'][key]['bound']
        need(abs(z['gap']-r['reading']+top)<1e-9 and z['above']==(z['gap']>.001),'margin')
        entry=tally.setdefault(str(f),dict(count=0,previous=0,now=0))
        entry['count']+=1
        entry['previous']+=int(z['previous'])
        entry['now']+=int(z['above'])
        if 'closed'in r:
            for lane,field in enumerate(('python','matlab')):
                closed[lane].append(top-r['closed'][field])
    for i,z in enumerate(obs['jobs']):
        need(z['index']==i,'closed design order')
        top=report['revised'][i]['bound']
        if z['defined']:
            for lane in (0,1):
                val=z['units'][lane]['minimum']
                gaps[lane].append(top-10*math.log10(val))
        else:
            need(revised['points'][i]['ms1']==revised['points'][i]['ms2'],'only equal size is singular')
    need(all(len(a)==108 and min(a)>-1e-8 for a in closed),'preprint minimum exceeds certificate')
    need(all(len(a)==90 and min(a)>-1e-8 for a in gaps),'revision minimum exceeds certificate')
    axes=[(i,j)for f,i,j in revised['lookup']if f==15]
    need([i for i,j in axes]==list(range(6)),'power scan')
    groups_by_key={tuple(t['layout']):t for t in tables}
    mapping=[]
    for line in curves['points']:
        for (i,j),x,y in zip(axes,line['x'],line['y'],strict=True):
            p=revised['points'][j]
            m,n,k=shape(p)
            need((m,n,k)==(10,8,0) and x==p['power_dbm'] and len(grid(p))==4,'Figure 15 scene')
            if line['label']=='MIS':
                bound=report['revised'][j]['bound']
            else:
                # One static phase profile for all directions. Each pair is
                # constrained by its equal-offset envelope, even with unlimited bits.
                t=groups_by_key[m,n,k]
                a=min(arr[0]for arr in t['amplitude'])+1e-8
                signal=10**(cap(m,x)/10)*(min(a,m*m)/(m*m))**4
                bound=10*math.log10(signal/(1+3*signal))
            mapping.append(dict(label=line['label'],x=x,y=y,bound=bound,gap=y-bound))
    def counts(rows):
        return dict(settings=len(rows),
            improved=sum(q.get('previous',q['bound'])>q['bound']+1e-8 for q in rows),
            coupled=sum(q.get('pair',0)>q.get('joint',0)+1e-8 for q in rows))
    return dict(panels=tally,preprint=counts(report['preprint']),revised=counts(report['revised']),
        smallest_design_slack_db=dict(preprint=[min(a) for a in closed],revised=[min(a) for a in gaps]),
        fig15=mapping)


def package(tables,pre,revised,report,path):
    """Write a temporary exchange file for standalone MATLAB verification."""
    from scipy.io import savemat
    lookup={tuple(t['layout']):i+1 for i,t in enumerate(tables)}
    jobs=[]
    for arr,stats in ((pre['settings'],report['preprint']),(revised['points'],report['revised'])):
        for p,z in zip(arr,stats,strict=True):
            jobs.append(dict(layout=lookup[shape(p)],targets=len(grid(p)),power=p['power_dbm'],
                 bound=z['bound'],offsets=np.array(z['offsets'],float)+1))
    array=np.empty((1,len(tables)),dtype=object)
    for i,z in enumerate(tables):
        array[0,i]={k:np.asarray(v,float)for k,v in z.items()}
    with Path(path).open('xb')as dst:
        savemat(dst,dict(groups=array,jobs=jobs))


def sources():
    base=HERE.parent
    return (read(base/'preprint/check.json'),read(base/'settings.json'),
            read(base/'verification.json'),read(base/'figure15.json'))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matlab',type=Path,help='create this new MAT file for check_pairs and check_schedule')
    args=parser.parse_args()
    a,b,c,d=sources()
    tables=[amplitudes(layout) for layout in groups(a,b)]
    report=assessment(tables,a,b)
    data=combine(tables,a,b,c,d,report)
    print(json.dumps(data['panels'],indent=2))
    print('Excluded',report['excluded'],'of',len(report['readings']))
    if args.matlab:
        package(tables,a,b,report,args.matlab)
