"""Aligned differences after command rounding and local re-optimization."""
from lattice import *
from drawing import Chart,nice,STYLE,SLATE,INK,TEAL,LIGHT,ORANGE,BLUE

METHODS=('rounding','choice','final')
METRICS=('utility','rate','nmse','overlap')


def evaluate(i,j,d):
    current=json.loads((HERE/'results'/name(i,j)).read_bytes())
    need(current['seed']==j and current['id']==i,'trial')
    initial=decode(current['input'],4)
    x=settings(i,[j])
    a=score(x,initial)
    need(int(d['seed'])==j and max(abs(a[s]-float(d[k]))for s,k in enumerate(METRICS))<1.e-7,
         'exact local reference')
    for tick,z in zip(SPACING,current['rows'],strict=True):
        need(z['tick']==tick,'tick size')
        verify(x,initial,z)
        row=dict(setting=i,b=x.b,seed=j,degrees=tick,options=z['locations'],
          eligible=z['admissible'],origin_min_cos=z['cosine'][0],nearest_min_cos=z['cosine'][1],
          choice_min_cos=z['cosine'][2],nearest_flips=z['changed'][0],choice_flips=z['changed'][1],
          overlap_pass=int(z['nearest_domain']),eligible_nearest=int(z['nearest_safe']),
          origin_fallback=int(z['outside']),steps=z['steps'],evaluations=z['calls'],
          status=z['reason'],residual=z['residual'])
        for key in ('base',*METHODS):
            for m,v in zip(METRICS,z[key],strict=True):
                row[key+'_'+m]=v
            if key!='base':
                row[key+'_change']=z[key][0]-a[0]
        need(not z['nearest_safe'] or row['choice_utility']>=row['rounding_utility']-1.e-8,
             'available nearest')
        yield row


def summarize(rows):
    q=rows[0]
    def get(k):
        return np.asarray([t[k] for t in rows])
    need(len(rows)==100 and np.array_equal(get('seed'),np.arange(1,101)),'paired seeds')
    item=dict(setting=q['setting'],b=q['b'],degrees=q['degrees'],n=len(rows),
        nominal=get('base_utility').mean(),near=int(sum(get('origin_min_cos')<1.e-7)),
        nearest_changed=int(sum(get('nearest_flips')>0)),chosen_changed=int(sum(get('choice_flips')>0)),
        nearest_domain=int(sum(get('overlap_pass'))),nearest_safe=int(sum(get('eligible_nearest'))),
        origin_fallback=int(sum(get('origin_fallback'))),options=int(sum(get('options'))),
        steps=int(sum(get('steps'))),calls=int(sum(get('evaluations'))),
        passed=int(sum(get('status')=='residual')),blocked=int(sum(get('status')=='no_progress')),
        largest=float(max(get('residual'))))
    for method in METHODS:
        u=get(method+'_change')
        for k in METRICS:item[method+'_'+k]=get(method+'_'+k).mean()
        item[method+'_delta']=u.mean()
        item[method+'_se']=u.std(ddof=1)/10.
        item[method+'_losses']=int(sum(u<-1.e-7))
        item[method+'_large_losses']=int(sum(u<-1.))
        item[method+'_worst']=min(u)
    for k in ('choice','final'):
        d=get(k+'_utility')-get('rounding_utility')
        item[k+'_vs_rounding']=d.mean()
        item[k+'_vs_rounding_se']=d.std(ddof=1)/10.
    return item


def table(items):
    f=io.StringIO()
    h=csv.DictWriter(f,list(items[0]),lineterminator='\n')
    h.writeheader()
    for row in items:
        h.writerow({k:format(v,'.12g')if isinstance(v,(float,np.floating))else v for k,v in row.items()})
    return f.getvalue()


def chart(rows):
    c=Chart(1230,683,'Euler command precision   /   What survives rounding?',
        '100 paired channels   ·   Both orientations enabled   ·   30 dBm   ·   Weight 10   ·   Vertical bars show one paired standard error')
    c.legend(['Nearest ticks','Search adjacent ticks','Search, then update beam and phases'])
    for b,left in [(0,92),(2,694)]:
        group=[t for t in rows if t['b']==b]
        label='Front hemisphere, b = 0' if b==0 else 'Directional gain, b = 2'
        c.label(left,165,label,18,INK,bold=True)
        values=[0.]
        for r in group:
            for k in METHODS:
                for u in (-1.,1.):values.append(r[k+'_delta']+u*r[k+'_se'])
        ticks=nice(values,5)
        W,H=474,238
        def X(n):return left+W*(n+.5)/4.
        def Y(v):return 215+H*(ticks[-1]-v)/(ticks[-1]-ticks[0])
        c.label(left,191,'Change in weighted utility from the continuous command',14,SLATE)
        for v in ticks:
            line=SLATE if abs(v)<1.e-10 else LIGHT
            c.label(left-11,Y(v)+4,format(v,'.5g'),13,SLATE,'end')
            c.path([(left,Y(v)),(left+W,Y(v))],line)
        for j,r in enumerate(group):
            c.label(X(j),477,format(r['degrees'],'g')+'°',14,INK,'middle',True)
            c.label(X(j),536,str(r['nearest_changed'])+' / 100',14,SLATE,'middle')
            for h,k in enumerate(METHODS):
                a=STYLE[h][0]
                x=X(j)+23*(h-1)
                mid=r[k+'_delta']
                err=r[k+'_se']
                c.path([(x,Y(mid-err)),(x,Y(mid+err))],a,1.8)
                for u in (mid-err,mid+err):c.path([(x-4,Y(u)),(x+4,Y(u))],a,1.6)
                c.point(x,Y(mid),h,4.5)
        c.label(left+W/2,513,'Channels with a front/back change after nearest rounding',13,SLATE,'middle')
    c.path([(32,565),(1198,565)])
    c.label(32,596,'Each horizontal category gives the angle step for all six Euler commands. Zero means equal utility at the same channel. The panels use separate vertical scales.',13,SLATE)
    c.label(32,625,'The discrete search checks the lower and upper ticks for each angle and the zero orientation. The final update holds the chosen angles fixed.',14,INK)
    c.label(32,654,'At zero target overlap the nearest-tick diagnostic uses NMSE = 1. The search requires positive target overlap. No channel is dropped.',14,SLATE)
    return c.end()


def products():
    raw=[];summary=[]
    for i in CASES:
        f=json.loads((ROOT/'results'/f'run-{i:03d}.json').read_bytes())
        data=list(csv.DictReader(io.StringIO(f['csv'])))
        need(len(data)==100,'local paired reference')
        results=[r for j,d in enumerate(data,1)for r in evaluate(i,j,d)]
        raw.extend(results)
        summary.extend(summarize([r for r in results if r['degrees']==t]) for t in SPACING)
    return dict(data=table(raw),summary=table(summary),svg=chart(summary))


def check():
    out=products()
    for file,k in (('changes','data'),('resolution','summary')):
        a=list(csv.DictReader(io.StringIO(out[k])))
        with (HERE/(file+'.csv')).open(encoding='utf8')as f:b=list(csv.DictReader(f))
        for m,n in zip(a,b,strict=True):
            need(m.keys()==n.keys(),'table shape')
            for j,v in m.items():
                if v!=n[j]:need(abs(float(v)-float(n[j]))<1.e-7,'table '+j)
    need((HERE/'ticks.svg').read_text(encoding='utf8')==out['svg'],'chart')


if __name__=='__main__':
    check()
    print('Verified all 800 finite resolution cases and the plotted paired changes.')
