"""Plot the larger search budget from the recorded ISAC simulation bank."""
from pathlib import Path
import argparse
import csv
import io
import json
import sys

ROOT=Path(__file__).resolve().parent
BASIC=ROOT.parent/'isac'
sys.path.insert(0,str(BASIC))
from revised import axes,plot,require,METRICS,HEADER


def data(folder=ROOT,basic=BASIC):
    model=json.loads((basic/'run.json').read_bytes())
    with (folder/'settings.csv').open(encoding='utf8',newline='')as f:
        states=list(csv.DictReader(f))
    with (folder/'selection.csv').open(encoding='utf8')as f:
        ids=list(csv.reader(f))
    require(ids.pop(0)==['id']+[f's{i+1}'for i in range(100)],'labels')
    require(len(states)==len(ids)==390,'one row per setting')
    mean={'joint':[],'reuse':[]}
    errors=[]
    changes=[]
    scaled=[]
    extra=[]
    for i,(s,idx) in enumerate(zip(states,ids,strict=True)):
        require(int(s['id'])==i==int(idx[0])and int(s['rate_count'])==100,'configuration')
        t=model['settings'][i]
        winners=list(map(int,idx[1:]))
        require(len(winners)==100 and min(winners)>=0 and max(winners)<390,'assignments')
        require(t[5]==float(s['rho']),'weight')
        changes.append(sum(j!=i for j in winners))
        scaled.append(sum(model['settings'][j][4]!=t[4]for j in winners))
        require(changes[-1]==int(s['other'])and scaled[-1]==int(s['scaled']),'source counts')
        before,local,pool=([float(s[k+h])for h in METRICS]for k in ['previous_','local_',''])
        for u,r,e in [before,local,pool]:require(abs(u-r+t[5]*e)<1.e-8,'utility')
        require(before[0]<=local[0]+1.e-7 and local[0]<=pool[0]+1.e-8,'objective progression')
        mean['joint'].append(local)
        mean['reuse'].append(pool)
        errors.append([float(s[k+'_se'])for k in METRICS])
        extra.append({k:s[k]for k in ('previous_utility','previous_rate','previous_nmse',
            'local_utility','local_rate','local_nmse','local_utility_se','combined_utility_gain',
            'combined_utility_gain_se','steps','evaluations','residual','budget','roundoff',
            'no_progress','changed_weight')})
        require(sum(int(s[k])for k in ('residual','budget','roundoff','no_progress'))==100,'runs')
    stats=dict(keys=list(METRICS),stops={'main':{'n':39000}},means=mean,se={'reuse':errors},
               replacements=changes,rescaled=scaled)
    return axes(model,stats),extra


def artifacts(folder=ROOT,basic=BASIC):
    panels,extra=data(folder,basic)
    rows=io.StringIO()
    table=csv.DictWriter(rows,fieldnames=[*HEADER,*extra[0]],lineterminator='\n')
    table.writeheader()
    out={}
    n=0
    for number,curves in sorted(panels.items()):
        for curve in curves:
            for r in curve:
                table.writerow({**r,**extra[r['id']]})
                n+=1
        svg=plot(number,curves)
        for a,b in [
             ('Additional search budget','Coupled second-order search'),
             ('Same-channel feasible designs','One final candidate comparison'),
             ('Each mean uses 100 channels. At each channel, select the feasible design with highest rate − ρ × NMSE after power and weight adjustments.',
              '100 draws per setting, paired within each M and K. Compare feasible designs at the target power and weight.')]:
            require(svg.count(a)==1,'panel caption')
            svg=svg.replace(a,b)
        out[f'joint-{number:02d}.svg']=svg
    require(n==706,'plotted means')
    out['coordinates.csv']=rows.getvalue()
    return out


def verify(folder=ROOT,output=None):
    for filename,s in artifacts(folder).items():
        path=(output or folder)/('charts' if filename.endswith('.svg')else '')/filename
        if output:
            path.parent.mkdir(exist_ok=True,parents=True)
            with path.open('x',encoding='utf8',newline='\n')as g:g.write(s)
        else:
            require(path.read_text(encoding='utf8')==s,filename)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path)
    verify(output=cli.parse_args().output)
    print('16 ISAC plots from the second-order search with 706 plotted means.')
