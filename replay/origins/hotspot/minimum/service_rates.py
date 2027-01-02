"""Separate the aggregate rate and the rate of the least-served stream."""
import csv
import io
from scipy.stats import t as student
from deliver import *
from plots import Canvas,axis,curve,MUTED,INK,BLUE,GREEN,ORANGE,GREY

CUT=1.e-7


def csv_text(rows):
    buff=io.StringIO()
    c=csv.DictWriter(buff,list(rows[0].keys()),lineterminator='\n')
    c.writeheader()
    for r in rows:
        c.writerow({k:(format(v,'.12g') if isinstance(v,(float,np.floating)) else v)
                    for k,v in r.items()})
    return buff.getvalue()


def point(floor,R,base,stopped,blocked,gap,phase,pool):
    totals=R.sum(axis=1)
    delta=totals-base.sum(axis=1)
    se=delta.std(ddof=1)/np.sqrt(len(delta))
    width=student.ppf(1.-.025/len(FLOORS),len(delta)-1)*se
    weakest=R.min(axis=1)
    # One complete beam set per draw. No recombination of user scores.
    eligible=(pool.min(axis=2)>=floor-1.e-8)
    feasible_best=np.where(eligible,pool.sum(axis=2),-np.inf).max(axis=1)
    need(np.all(feasible_best>=totals-1.e-8),'incumbent in pool')
    return dict(target=floor,n=len(R),sum_mean=totals.mean(),paired=delta.mean(),
       paired_se=se,simultaneous_low=delta.mean()-width,simultaneous_high=delta.mean()+width,
       win=int(sum(delta>CUT)),tie=int(sum(abs(delta)<=CUT)),loss=int(sum(delta<-CUT)),
       per_draw_min_mean=weakest.mean(),per_draw_min_median=np.median(weakest),
       worst=float(weakest.min()),silent_entries=int(np.count_nonzero(R<CUT)),
       silent_draws=int(sum(weakest<CUT)),at_floor=int(sum(weakest<floor+CUT)),
       passed=stopped,blocked=blocked,worst_gap=gap,worst_phase=phase,
       better_pool=int(sum(feasible_best>totals+CUT)),pool_mean=feasible_best.mean())


def report():
    folder=HERE.parent/'transferred'
    x=json.loads((folder/'case-11.json').read_bytes())
    y=json.loads((folder/'users-11.json').read_bytes())
    need(x['panel']=='4b' and x['index']==6 and x['description']['ratio']==100.,
         'physical setting')
    base=np.array(y['Joint'])
    s=x['methods']['Joint']
    need(base.shape==(1000,6)and np.max(abs(base.sum(axis=1)-x['raw']['Joint']))<4.e-9,
         'unconstrained design')
    sets=[load(j)for j in range(len(FLOORS))]
    P=np.stack([base]+[z['rates']for z in sets],axis=1)
    out=[point(0.,base,base,s['stops'],len(s['blocked']),s['gap'],s['angle'],P)]
    errors=[]
    with limits(100.,10.**.3):
        data=prepare(1000)
        for i,z in enumerate(sets):
            errors.append(audit(i,z,data))
            out.append(point(FLOORS[i],z['rates'],base,int(sum(z['stopped'])),int(sum(z['blocked'])),
                             z['gap'].max(),z['angle'].max(),P))
    need(all(b['pool_mean']<=a['pool_mean']+1.e-9 for a,b in zip(out,out[1:])),
         'nested feasible sets')
    return out,errors


def draw(rows):
    c=Canvas(1110,574,'Six hotspot streams    /    What does a rate guarantee cost?',
        '100 W   •   20 dB satellite factor   •   1,000 paired channels   •   Each of ten other users requires +3 dB SINR')
    for x,title,color in [(45,'One joint search at each rate floor',GREEN),
                          (505,'Best eligible complete design across the five runs',BLUE)]:
        c.line(x,110,x+30,110,color,2.5)
        c.dot(x+15,110,color,3,color==BLUE)
        c.label(x+42,115,title,14,color,bold=True)
    # Plot rates directly from the rounded summary read by a reader.
    X=[r['target']for r in rows]
    lo=int(np.floor(min(r['sum_mean']for r in rows)-.08))
    hi=int(np.ceil(max(r['pool_mean']for r in rows)+.08))
    a=axis(c,82,188,417,248,'Average sum rate    (bit/s/Hz)',X,range(lo,hi+1),'Required per-user rate (bit/s/Hz)')
    curve(c,a,[(r['target'],r['sum_mean'])for r in rows],GREEN)
    curve(c,a,[(r['target'],r['pool_mean'])for r in rows],BLUE,'dashed',5.8)
    stop=.4*np.ceil((max(r['per_draw_min_mean']for r in rows)+.02)/.4)
    b=axis(c,632,188,405,248,'Mean of the six-user minimum    (bit/s/Hz)',X,
           np.arange(0.,stop+.01,.4),'Required per-user rate (bit/s/Hz)')
    c.line(b[0](0.),b[1](0.),b[0](X[-1]),b[1](X[-1]),MUTED,1.5,'4 6')
    curve(c,b,[(r['target'],r['per_draw_min_mean'])for r in rows],GREEN)
    c.label(42,531,'The left panel separates single runs and a larger search. The grey diagonal on the right is the requested lower bound.',14,INK)
    c.label(42,554,'At 1.5 bit/s/Hz six starting designs needed phase adjustments. All 1,000 channels at every floor remain in the means, including stalled solves.',13,MUTED)
    return c.finish()


def output():
    rows,errors=report()
    table=csv_text(rows)
    svg=draw([{k:float(v)for k,v in r.items()}for r in csv.DictReader(io.StringIO(table))])
    return dict(csv=table,svg=svg,errors=errors)


if __name__=='__main__':
    with limits(100.,10.**.3):
        data=prepare(1000)
        print(derivatives(data),screen(*data))
    out=output()
    need(out['csv']==(HERE/'rates.csv').read_text(encoding='utf8'),'summary')
    need(out['svg']==(HERE/'rates.svg').read_text(encoding='utf8'),'chart')
    print('4000 constrained and 1000 reference channels',out['errors'])
