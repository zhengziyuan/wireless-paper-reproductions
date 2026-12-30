"""Paired method and aperture differences, with conservative intervals at failed stops."""
import math
import statistics
import csv
import io
from pathlib import Path
if __name__=='__main__':
    import sys
    previous=Path(__file__).resolve().parent.parent
    sys.path[:0]=[str(previous),str(previous.parent/'hotspot-instantaneous-20261229')]
from results import read,need,GRID,SCHEMES,mean_se,match,close


def relationship(x,y):
    actual=[a[0]-b[0]for a,b in zip(x,y,strict=True)]
    low=[a[1]-b[2]for a,b in zip(x,y,strict=True)]
    high=[a[2]-b[1]for a,b in zip(x,y,strict=True)]
    mean,se=mean_se(actual)
    def direction(t):
        return 1 if t>1.e-8 else -1 if t<-1.e-8 else 0
    return dict(mean=mean,paired_se=se,median=statistics.median(actual),
                wins=sum(direction(z)==1 for z in actual),ties=sum(direction(z)==0 for z in actual),
                losses=sum(direction(z)==-1 for z in actual),affected=sum(a!=b for a,b in zip(low,high,strict=True)),
                lower=statistics.fmean(low),upper=statistics.fmean(high),
                certain_wins=sum(direction(z)==1 for z in low),certain_losses=sum(direction(z)==-1 for z in high))


def measures(by_language,summary,pcg,twister):
    fixed,free=pcg['tables']['12']
    out={}
    need(len(twister)==1000 and [d[0] for d in twister]==list(range(1000)),'native bounds')
    for l in ('py','mt'):
        earlier=None
        panels=[]
        for j,n in enumerate(GRID):
            page=summary[l]['series'][j]
            source=list(csv.DictReader(io.StringIO(by_language(l,n))))
            need(n==page['elements'] and len(source)==1000,'array size')
            changes={}
            scores={k:[] for k in SCHEMES}
            for i,record in enumerate(source):
                need(int(record['index'])==i and (record['all_stopped']=='0')==(i in page['nonpasses']),'stored stops')
                if l=='py':
                    direct,random,arbitrary=(sum(fixed['limits'][i][0]),sum(fixed['limits'][i][j+1]),free['limits'][i][j])
                else:
                    right=twister[i][2:]
                    direct,random,arbitrary=right[0],right[1+2*j],right[2+2*j]
                for key in SCHEMES:
                    lim={'NoRIS':direct,'RandRIS':random}.get(key,arbitrary)
                    actual=float(record[key])
                    need(0<=actual<=lim+1e-8,'rate bound')
                    flags=page['caps']
                    # The two fixed AO prefixes do not require convergence of a later step.
                    failed=(i in flags.get(key,[]) or (key=='TwoStage' and i in flags.get('RGD',[])))
                    scores[key].append((actual,0.,lim+1.e-8)if failed else (actual,actual,actual))
            for key in SCHEMES:
                close(statistics.fmean(x[0] for x in scores[key]),page['curves'][key]['mean'],'same endpoint')
                if earlier is not None:changes[key]=relationship(scores[key],earlier[key])
            compare={}
            for a,b in (('AO100','TwoStage'),('AO20','TwoStage'),('AO100','AO20'),
                        ('TwoStage','RandRIS'),('RandRIS','NoRIS')):
                compare[a+'-'+b]=relationship(scores[a],scores[b])
            if earlier is not None:need(changes['NoRIS']['ties']==1000,'direct result unchanged')
            panels.append(dict(elements=n,within=compare,increment=changes))
            earlier=scores
        out[l]=panels
    return dict(draws=1000,threshold=1e-8,bound_margin=1e-8,**out)


def replay():
    here=Path(__file__).resolve().parent
    base=here.parent.parent/'hotspot-instantaneous-20261229'
    def get(l,n):
        return (here/f'{l}-{n}.csv').read_text('ascii')
    controls=measures(get,read(here/'summary.json'),read(base/'bounds.json'),
                [r for k in range(0,1000,100)for r in read(here/f'limits-{k:04d}.json')['rows']])
    match(controls,read(here/'paired.json'))
    return controls


if __name__=='__main__':
    q=replay()
    for l in ('py','mt'):
        for t in q[l]:
            v=t['within']['AO100-TwoStage']
            print(l,t['elements'],v['mean'],v['wins'],v['lower'],v['upper'])
