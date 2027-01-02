"""Compare two geometry banks from trial summaries. No archive images."""
from gains import (csv,HERE,Frame,lane,limits,FACTOR,X,require,GREEN,RED,BLUE,
                   BROWN,PURPLE)


def side_by_side(title,description,footer,data,items):
    p=Frame(title,description,footer,2)
    p.legend([(label,c,d)for label,_,c,d in items])
    all_lines=[]
    for group in ('main','additional'):
        rows=[z for z in data if z['panel']==group]
        require([int(z['db'])for z in rows]==X,'levels in order')
        lines=[]
        for _,fn,c,d in items:
            series=[(int(v['db']),float(v[fn])if isinstance(fn,str)else fn(v))for v in rows]
            lines.append(lane(series,c,d))
        all_lines.append(lines)
    ticks=limits(all_lines[0]+all_lines[1])
    for i,name in enumerate(('A    Original geometries  (0 to 49)','B    Additional geometries  (50 to 99)')):
        p.panel(i,name,FACTOR,all_lines[i],X,ticks)
    return p.close()


def nested(rows):
    return side_by_side('How much does the choice of starting array matter?',
        'Mean change in sum rate (bit/s/Hz) from one start per criterion. Each panel contains 50 layouts, 6 antennas and 5 users.',
        'The same two criteria use the same increasing sets of starts. Refinement uses only the best candidate from each set of 32.',
        rows,[('4 starts each','gain4',BROWN,'dotted'),('16 starts each','gain16',BLUE,True),
              ('32 starts each','gain32',PURPLE,False),('32 then refine two','total',GREEN,False)])


def ceilings(rows):
    def minus(name):
        return lambda v:float(v[name])-float(v['rate'])
    return side_by_side('How much room remains above the new design?',
        'Mean upper bound minus feasible rate (bit/s/Hz). Fixed equal stream powers under zero forcing. All curves use the same 32-start design.',
        'Orthogonal line-of-sight channels can be unattainable. The last two bounds account for the finite travel window and can nearly coincide.',
        rows,[('Mean power',minus('simple'),RED,True),('Orthogonal means',minus('orthogonal'),BROWN,False),
              ('Window only',minus('box'),BLUE,'dotted'),('Window and spacing','gap',GREEN,False)])


def matched(rows):
    p=Frame('Should the new positions replace the earlier candidates?',
            'On the original 50 layouts, rate differences are paired by geometry. Bars extend two standard errors in bit/s/Hz.',
            'An extra option is kept only if better. The earlier eight designs and the new search require different amounts of work.',4)
    p.legend([('From saved design',BLUE,False),('From warm start',BROWN,False),
              ('Replace all eight',RED,False),('Add as an option',GREEN,False)])
    for j,(title,cols) in enumerate([
            ('Change from one previous method',[('vs_original',BLUE),('vs_warm',BROWN)]),
            ('Change from the best of eight',[('vs_eight',RED),('add_to_eight',GREEN)])]):
        for i,part in enumerate((rows[:6],rows[6:])):
            labels=[z['db']+' dB'for z in part]
            groups=[([dict(mean=float(v[k]),se=float(v[k+'_se']))for v in part],c)for k,c in cols]
            idx=2*j+i
            p.interval_panel(idx,chr(65+idx)+'    '+title,labels,groups,.001)
    return p.close()


def make(folder=HERE):
    def rows(name):
        return list(csv.DictReader((folder/(name+'.csv')).read_text(encoding='utf8').splitlines()))
    main=rows('multistart')
    pairs=rows('comparison-eight')
    require([int(z['db'])for z in pairs]==X and all(int(z['layouts'])==50 for z in main+pairs),'sets')
    return {'nested.svg':nested(main),'ceilings.svg':ceilings(main),'matched.svg':matched(pairs)}


if __name__=='__main__':
    for name,data in make().items():
        require((HERE/name).read_text(encoding='utf8')==data,name)
    print('Verified the three start-budget and reference figures.')
