"""Figs. 2–17 after destination refinement and one finite candidate rescan.

Only simulation outputs enter the plotting path. test_polish_origin.py checks
the recorded comparison, including the chosen source at every channel.
"""
import csv
import io
import json
import argparse
from pathlib import Path
from revised import axes,plot,require,METRICS,HEADER

HERE=Path(__file__).resolve().parent
EXTRA=HERE.parent/'isac-polish'
STAGES=('independent','inherited','refined')


def read_csv(path):
    with path.open(encoding='utf8',newline='')as fp:
        return list(csv.DictReader(fp))


def data(primary=HERE,extended=EXTRA):
    x=json.loads((primary/'run.json').read_bytes())
    seq=read_csv(extended/'settings.csv')
    final=read_csv(extended/'rescan-settings.csv')
    origins=read_csv(extended/'rescan-sources.csv')
    require(len(seq)==len(final)==len(origins)==390,'settings')
    # Reuse the primary axis assignments and independent checks. Populate
    # the selection fields with the finite comparison after local refinement.
    stats=dict(keys=list(METRICS),stops={'main':{'n':39000}},
         means={'joint':[],'reuse':[]},se={'reuse':[]},replacements=[],rescaled=[])
    extras=[]
    for i,(s,t,g)in enumerate(zip(seq,final,origins,strict=True)):
        require(int(s['id'])==int(t['id'])==int(g['id'])==i and int(s['channels'])==100,'index')
        rho=x['settings'][i][5]
        require(float(s['rho'])==float(t['rho'])==rho,'sensing weight')
        ids=[int(g[f's{j}'])for j in range(1,101)]
        require(all(j//1000 in (0,1)and 0<=j%1000<390 for j in ids),'winner encoding')
        power=x['settings'][i][4]
        shifts=[x['settings'][j%1000][4]!=power for j in ids]
        refined=sum(j>=1000 for j in ids)
        other=sum(j>=1000 and j!=i+1000 for j in ids)
        rescaled=sum(j>=1000 and a for j,a in zip(ids,shifts))
        require([refined,other,rescaled]==[int(t[k])for k in ('after_source','after_elsewhere','after_scaled')],
                'destination and power')
        stats['replacements'].append(sum(j!=i for j in ids))
        stats['rescaled'].append(sum(shifts))
        stats['means']['reuse'].append([float(t[k])for k in METRICS])
        stats['se']['reuse'].append([float(t[k+'_se'])for k in METRICS])
        stats['means']['joint'].append([float(s['independent_'+k])for k in METRICS])
        previous=None
        for stage in STAGES:
            u,r,n=[float(s[stage+'_'+k])for k in METRICS]
            require(abs(u-r+rho*n)<1.e-8 and (previous is None or u>=previous-1.e-8),'stage comparison')
            previous=u
        require(float(t['utility'])>=previous-1.e-8,'available refined state')
        note={h:float(s[h])for h in (st+'_'+k for st in STAGES for k in METRICS)}
        note.update(refined_wins=refined,refined_from_other=other,
                    refinements=int(s['transfers']),solver_stops=int(s['stops']),
                    hit_budget=int(s['caps']),stalled=int(s['stalls']))
        require(note['refinements']==note['solver_stops']+note['hit_budget']+note['stalled'],'statuses')
        extras.append(note)
    require(sum(q['refinements']for q in extras)==16210 and
            sum(q['refined_from_other']for q in extras)==7121,'budgets')
    return axes(x,stats),extras


def artifacts(primary=HERE,extended=EXTRA):
    results,extra=data(primary,extended)
    buf=io.StringIO()
    table=csv.DictWriter(buf,fieldnames=(*HEADER,*extra[0]),lineterminator='\n')
    table.writeheader()
    files={}
    lines=0
    for number in sorted(results):
        curves=results[number]
        for curve in curves:
            for r in curve:
                table.writerow(dict(**r,**extra[r['id']]))
                lines+=1
        svg=plot(number,curves)
        labels=[('Additional search budget','Refined and compared again'),
                ('Same-channel feasible designs','Extra work depends on transfers'),
                ('Each mean uses 100 channels. At each channel, select the feasible design with highest rate − ρ × NMSE after power and weight adjustments.',
                 '100 channels per point. Refine transferred designs at the new setting, then compare eligible solutions on the same channel.')]
        for old,new in labels:
            require(svg.count(old)==1,'caption')
            svg=svg.replace(old,new)
        files[f'final-{number:02d}.svg']=svg
    require(lines==706,'ordinary and trade-off coordinates')
    files['rescanned.csv']=buf.getvalue()
    return files


def verify(folder=HERE,extended=EXTRA,output=None):
    for name,text in artifacts(folder,extended).items():
        path=(output or folder)/('charts' if name.endswith('.svg')else '')/name
        if output:
            path.parent.mkdir(parents=True,exist_ok=True)
            with path.open('x',encoding='utf8',newline='\n')as f:f.write(text)
        else:require(path.read_text('utf8')==text,name)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path)
    verify(output=cli.parse_args().output)
    print('16 ISAC comparisons, 706 coordinates after one refinement and rescan.')
