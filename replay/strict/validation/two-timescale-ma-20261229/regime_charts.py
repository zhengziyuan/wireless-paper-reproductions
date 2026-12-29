"""Original diagrams of the Rician factor and user-count comparisons."""
from pathlib import Path
import json
from charts import Chart, INK, TEAL, GRAY, ORANGE, BLUE
from power import METHODS

HERE = Path(__file__).resolve().parent


def panel(chart, data, setting, title, xvals, limits, x, y, w, height):
    X,Y=chart.axes(x,y,w,height,xvals,limits,title)
    rows=[t for t in data if t['method']==setting and t['language']=='python']
    for which,color,dash in [('reference', INK, ''), ('mean',TEAL,''), ('matlab', ORANGE, '4 6')]:
        group=[t for t in data if t['method']==setting and t['language']=='matlab'] if which=='matlab' else rows
        if which=='reference' and group[0][which] is None:
            continue
        line=[(X(t['point']),Y(t['reference' if which=='reference' else 'mean'])) for t in group]
        chart.line(line,color,3 if which=='mean' else 2,dash)
        if which!='matlab':
            for a,b in line:
                chart.dot(a,b,color,2.8)


def draw(f):
    d=json.loads((HERE/f'fig{f:02d}'/'means.json').read_text(encoding='utf8'))
    user=f==11
    head='Users per channel' if user else 'Rician factor in dB'
    foot='N = 6 and N = 8, κ = 100' if user else ('N = 6, M = 5' if f==7 else 'N = 4, M = 3')
    c=Chart('Figure '+str(f)+'    /    '+head,
            foot+'    /    Sum rate in bit/s/Hz    /    100 geometries × 1,000 samples per point',1080 if user else 1060)
    for x, color, label, dash in [(50,INK,'EPS readings',''),(273,TEAL,'Python',''),(465,ORANGE,'MATLAB','4 6')]:
        c.legend(x,108,color,label,dash)
    c.label(1028,114,head,15,GRAY,'end')
    if not user:
        for j,method in enumerate(METHODS):
            panel(c,d,method,method,[-20,-10,0,10,20,30],list(range(0,41,10)) if f==7 else list(range(0,26,5)),
                  72+515*(j%2),178+273*(j//2),420,185)
        c.label(570,745,'Largest discrepancy in each implementation',17,weight=650)
        results=json.loads((HERE/f'fig{f:02d}'/'checks.json').read_text(encoding='utf8'))
        for j,lang in enumerate(('python','matlab')):
            row=results['graphic_errors'][lang]['worst']
            yy=783+j*73
            c.label(570,yy,('Python' if not j else 'MATLAB')+'    /    '+row['method']+'    /    '+str(row['point'])+' dB',15,GRAY)
            c.label(570,yy+25,f"Mean {row['mean']:.4f}      EPS {row['reference']:.4f}      Δ {row['signed']:+.4f}",16,weight=600)
        base=970
    else:
        for j,method in enumerate(METHODS[:4]):
            for index,n in enumerate([6,8]):
                panel(c,[r for r in d if r['N']==n],method,f'{method}    /    N = {n}',
                      list(range(1,n)),list(range(0,51,10)),70+515*index,172+210*j,420,135)
        base=985
    c.line([(34,base),(1040,base)],'#CCD8DC',1)
    c.label(37,base+33,'Overlapping positions retain both solutions. The data table reports the standard error across the 100 geometry means.',15,INK)
    c.label(37,base+60,'FPA-OPT is evaluated as a fifth method throughout. Figure 11 shows only the four published methods.',14,GRAY)
    return c.finish()


if __name__=='__main__':
    for f in (7,8,11):
        if (HERE/f'fig{f:02d}'/'scan.svg').read_text(encoding='utf8')!=draw(f):
            raise ValueError('chart changed')
        print('Checked scan',f)
