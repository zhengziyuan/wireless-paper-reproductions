"""Build the Figs. 15 & 16 data tables from phases, words and dual weights."""
import csv
import io
from final_lists import apply,read
from check_words import verify,load,need,HERE,SENSE,Path,np,math
from check_mobile import check,DB
from check_two_legs import inspect,tests
from signed_paths import GAINS,SIGNS

TABLES=('plane-controls','plane-mis','comparison','sphere-controls','distances','effect')


def write(rows):
    out=io.StringIO(newline='')
    w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    for row in rows:
        need(row.keys()==rows[0].keys(),'columns')
        r={}
        for k,x in row.items():
            if isinstance(x,(float,np.floating)):
                need(math.isfinite(x),'finite')
                r[k]=format(x,'.12g')
            else:r[k]=x
        w.writerow(r)
    return out.getvalue()


def summarize(rows,m):
    def decibels(group,key):
        return DB*math.log(min(x[key]for x in group))
    a=[]
    for entry in m:
        scale,f,j=entry['scale'],entry['figure'],entry['point']
        applicable=[q for q in rows if (q['scale'],q['figure'],q['point'])==(scale,f,j)]
        values=[]
        for sign,law in SIGNS.items():
            sample=[q for q in applicable if q['incidence']==sign]
            row=dict(figure=f,point=j,index=entry['index'],scale=scale,law=law,
                     power_dBm=15+3*j if f==15 else 30,targets=entry['targets'],p=entry['eta'],
                     mis_before=entry['old_dB'],mis_after=entry['level'],
                     mis_increment=entry['level']-entry['old_dB'])
            for b in (0,1,2):
                v=[q for q in sample if q['bits']==b]
                need([q['target']for q in v]==list(range(entry['targets'])),'fixed targets')
                x,y,z,h=(decibels(v,k)for k in ('before','after','upper','holder'))
                need(x<=y+1.e-7 and y<=z+1.e-7 and z<=h+1.e-7,'power ordering')
                sign_margin=row['mis_after']-z
                width=z-y
                decision=('above RIS bound' if sign_margin>1.e-6 else
                          'RIS feasible higher' if y>row['mis_after']+1.e-6 else 'within bounds')
                fields=dict(before=x,after=y,upper=z,first_upper=h,gain=y-x,
                            margin=sign_margin,width=width,status=decision)
                row.update({'b%d_%s'%(b,k):r for k,r in fields.items()})
            values.append(row)
        continuous=[v['b0_after']for v in values]
        need(max(continuous)-min(continuous)<1.e-7,'illumination absorbed')
        a.extend(values)
    need(len(a)==72,'comparison points')
    return a



def impacts(data,space):
    effects=[]
    for q in data:
        if q['law']!='path':continue
        key={k:q[k]for k in ('figure','point','scale','index')}
        same=lambda t:all(t[k]==x for k,x in key.items())
        plane={z['law']:z for z in data if same(z)}
        exact={z['mode']:z for z in space if same(z)}
        d=dict(**key,power_dBm=q['power_dBm'],targets=q['targets'])
        for b in (1,2):
            stem='b%d_'%b
            for kind in ('program','normal'):
                t=plane[kind]
                base=stem+'path_minus_'+kind
                # The two independent optima can move to opposite ends
                # of the two intervals, including any unresolved sectors.
                d[base]=q[stem+'after']-t[stem+'after']
                d[base+'_low']=q[stem+'after']-t[stem+'upper']
                d[base+'_high']=q[stem+'upper']-t[stem+'after']
        for law in ('phase','spread'):
            t=exact[law]
            d[law+'_mis_fixed']=t['mis_fixed']-q['mis_after']
            d[law+'_mis_fit']=t['mis']-q['mis_after']
            for b in (0,1,2):
                stem='b%d_'%b
                d[law+'_'+stem+'fixed']=t[stem+'fixed']-q[stem+'after']
                d[law+'_'+stem+'fit']=t[stem+'final']-q[stem+'after']
                d[law+'_'+stem+'margin']=t['mis']-t[stem+'upper']
                d[law+'_'+stem+'low']=t[stem+'final']-q[stem+'upper']
                d[law+'_'+stem+'high']=t[stem+'upper']-q[stem+'after']
        effects.append(d)
    return effects


def build(home=HERE,config=SENSE,**opts):
    base=opts.get('base')
    full=bool(opts.get('full'))
    m=check(home/'seeds',opts.get('solutions',home/'polish'),opts.get('power',HERE.parent/'power'),config)
    rows=load(home/'search')
    e=apply(rows,verify(rows,config,base,full),read(home/'last.json'),full)
    for t in e:t.pop('verified')
    summary=summarize(e,m)
    tests(config)
    dist,sphere=inspect(home/'distances',home,config,full=full,base=base)
    for t in sphere:t.pop('tests')
    return {name+'.csv':write(rows) for name,rows in
            zip(TABLES,[e,m,summary,sphere,dist,impacts(summary,dist)],strict=True)}



def match(first,second):
    a=list(csv.reader(io.StringIO(first)))
    b=list(csv.reader(io.StringIO(second)))
    need(len(a)==len(b) and a[0]==b[0],'table identity')
    for i,(x,y) in enumerate(zip(a,b)):
        need(len(x)==len(y),'columns')
        for j,(s,t) in enumerate(zip(x,y)):
            if s==t:continue
            try:
                same=math.isclose(float(s),float(t),rel_tol=1.e-9,abs_tol=1.e-8)
            except ValueError:
                same=False
            need(same,f'{i} {a[0][j]} : {s} != {t}')


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--home',type=Path,default=HERE)
    cli.add_argument('--power',type=Path,default=HERE.parent/'power')
    cli.add_argument('--base',type=Path)
    cli.add_argument('--full',action='store_true')
    cli.add_argument('--out',type=Path)
    a=cli.parse_args()
    if a.out:a.out.mkdir(parents=True)
    for name,data in build(a.home,power=a.power,base=a.base,full=a.full).items():
        if a.out:
            with (a.out/name).open('x',encoding='utf8',newline='\n')as f:f.write(data)
        else:match(data,(HERE/name).read_text('utf8'))
        print(name,len(data.splitlines())-1)
