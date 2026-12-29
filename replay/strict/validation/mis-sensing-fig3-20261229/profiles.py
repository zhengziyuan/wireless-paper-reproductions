"""Regenerate the sensing panels directly from the saved arrays and phases."""
import argparse
from pathlib import Path
import json
from math import isfinite,log10
from statistics import fmean
import numpy as np
from census import HERE, LANGUAGES, load, require
from measure import evaluate, patterns, close, TARGET_AZ, TARGET_EL

COLORS = ('#006B71','#B84520')
INK = '#172F41'
FAINT = '#516878'
GRID = '#D7E2E6'


def read(path):
    return json.loads(path.read_text(encoding='utf8'))


def traces(averages,folder=HERE):
    z = read(folder/'selections.json')['states']
    summary = read(folder/'summary.json')
    results = {}
    for lang in LANGUAGES:
        source = averages[lang]
        rows = load(lang,folder)
        sid = summary[lang]['reconstructed_selection']['start']
        require(z[str(sid)]['language']==lang and len(rows)==6000,'population')
        h = z[str(sid)]['history']
        require(source['n']==[6000]*30 and [r['step'] for r in h]==list(range(1,31)), 'outer slots')
        data = dict(eta=source['eta'],q=source['q'],selected_eta=[r['eta'] for r in h],
                    selected_q=[max(0.,*r['q']) for r in h])
        require(all(len(a)==30 and all(isfinite(v) for v in a) for a in data.values())
                and min(data['q'])>=0,'invalid samples')
        close([data['eta'][-1],data['q'][-1]],[fmean(r[13] for r in rows),fmean(r[6] for r in rows)],
              'entire population at step 30',1e-11)
        close([data['selected_eta'][-1],data['selected_q'][-1]],[rows[sid-1][13],rows[sid-1][6]],
              'selected at step 30',1e-11)
        results[lang] = data
    return results


def label(x,y,text,size=14,color=FAINT,bold=400,anchor='start'):
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{bold}" '
            f'text-anchor="{anchor}" fill="{color}">{text}</text>')


def line(x,y,x2,y2,color=GRID,w=1,ticks=False):
    dash = ' stroke-dasharray="5 4"' if ticks else ''
    return f'<path d="M{x:.2f} {y:.2f}L{x2:.2f} {y2:.2f}" stroke="{color}" stroke-width="{w}"{dash}/>'


def dot(x,y,c,r=2.5):
    return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}"/>'


def trace(points,c,thickness=2,dashed=False):
    d = ''
    move = True
    for p in points:
        if p is None:
            move = True
            continue
        d += ('M' if move else 'L')+f'{p[0]:.2f} {p[1]:.2f}'
        move = False
    style = ' stroke-dasharray="6 3"' if dashed else ''
    return f'<path fill="none" stroke="{c}" stroke-width="{thickness}" d="{d}"{style}/>'


def canvas(title,subtitle,h):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="{h}" viewBox="0 0 1180 {h}" role="img">',
            f'<title>{title}</title><desc>{subtitle}</desc>',
            '<rect width="100%" height="100%" fill="#ffffff"/>',
            '<g font-family="Arial, Helvetica, sans-serif" stroke-linejoin="round">',
            label(48,38,'MIS SENSING     /     TWO INDEPENDENT OPTIMIZATIONS',13,COLORS[0],700),
            label(48,82,title,31,INK,700),label(48,110,subtitle,16),
            line(790,70,833,70,COLORS[0],3),label(845,76,'Python',17,INK,600),
            line(944,70,987,70,COLORS[1],3,True),label(999,76,'MATLAB',17,INK,600),line(48,136,1132,136)]


def curve_plot(d):
    g = canvas('Objective and constraint history',
               '30 outer steps  ·  means retain all 6,000 starts  ·  selected histories use Python 851 and MATLAB 3072',876)
    specs = [('eta','Mean objective η',32,48,[32,36,40,44,48]),
             ('selected_eta','Selected objective η',64.9,65.35,[64.9,65,65.1,65.2,65.3]),
             ('q','Mean maximum violation',-6,0,[-6,-4,-2,0]),
             ('selected_q','Selected maximum violation',-9,0,[-9,-6,-3,0])]
    for m,(key,title,lo,hi,ticks) in enumerate(specs):
        log = key.endswith('q')
        left = 102+(m%2)*565
        top = 211+(m//2)*313
        width,height = 451,183
        g.append(label(left,top-30,title,19,INK,700))
        def X(i):return left+i*width/29
        def Y(v):return top+height*(hi-v)/(hi-lo)
        for t in ticks:
            s = ('1' if not t else f'1e{t}') if log else f'{t:g}'
            g.extend([label(left-12,Y(t)+5,s,14,FAINT,400,'end'),line(left,Y(t),left+width,Y(t))])
        if key=='selected_q':
            g.extend([label(left-12,top+height+25,'zero',13,FAINT,400,'end'),
                      line(left,top+height+20,left+width,top+height+20,GRID,1,True)])
        for t in [1,5,10,15,20,25,30]:
            g.append(label(X(t-1),top+height+46,t,13,FAINT,400,'middle'))
        for language,color in zip(LANGUAGES,COLORS):
            points = []
            for i,v in enumerate(d[language][key]):
                if log and v==0:
                    require(key=='selected_q','unexpected zero in mean')
                    points.append(None)
                    g.append(dot(X(i),top+height+20,color,3.1))
                    continue
                v = log10(v) if log else v
                require(lo<=v<=hi,('plot range',key,v))
                points.append((X(i),Y(v)))
            g.append(trace(points,color,2.2,language=='matlab'))
            for p in points:
                if p is not None:
                    g.append(dot(*p,color,2.4))
    g.extend([line(48,789,1132,789),
              label(48,822,'Horizontal axes show outer iteration. The objective is linear. Violation is the largest positive constraint residual.',15),
              label(48,848,'The lower panels use a logarithmic scale. Exact zeros have their own row. The original nonpassing selections are retained.',15),
              '</g></svg>'])
    return '\n'.join(g)+'\n'


def cuts(folder=HERE):
    z = read(folder/'selections.json')['states']
    g = canvas('Gain along the target elevations',
               'Fixed binary placements  ·  azimuth from −180° to 180°  ·  power normalized to the full hemisphere maximum',1002)
    data = []
    for key in ['851','3072']:
        info = evaluate(z[key])
        gain,_ = patterns(z[key],info)
        data.append(gain[np.arange(9),TARGET_EL.astype(int),:])
    for k in range(9):
        x = 84+370*(k%3)
        y = 210+242*(k//3)
        g.append(label(x,y-29,f'{k+1}    Az {TARGET_AZ[k]:.0f}°    El {TARGET_EL[k]:.0f}°',18,INK,700))
        def X(a):return x+302*(a+180)/360
        def Y(v):return y+141*max(0.,min(1.,-v/50))
        for db in (0,-25,-50):
            g.extend([line(x,Y(db),x+302,Y(db)),label(x-10,Y(db)+5,db,13,FAINT,400,'end')])
        for a in [-180,-90,0,90,180]:
            g.append(label(X(a),y+166,f'{a}°',12,FAINT,400,'middle'))
        g.append(line(X(TARGET_AZ[k]),y,X(TARGET_AZ[k]),y+141,'#9CAEB7',1.4,True))
        for channel,c in zip(data,COLORS):
            db = 10*np.log10(np.maximum(channel[k],1e-5))
            g.append(trace([(X(i-180),Y(v)) for i,v in enumerate(db)],c,1.6,c==COLORS[1]))
            g.append(dot(X(TARGET_AZ[k]),Y(db[int(TARGET_AZ[k])+180]),c,3))
    g.extend([line(48,904,1132,904),label(48,938,'Vertical axes show normalized gain in dB. The −50 dB floor is for display only. Vertical guides mark the target azimuth.',15),
              label(48,964,'All 91 × 361 directions per target are available from the field routines. These cuts use the original selected starts.',15),
              '</g></svg>'])
    return '\n'.join(g)+'\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,help='new output folder for the two SVG charts')
    ap.add_argument('--arrays',action='store_true',help='write all linear maps as NumPy and MATLAB comparison inputs')
    args = ap.parse_args()
    if args.arrays and not args.output:
        ap.error('--arrays requires --output')
    d = traces(read(HERE/'averages.json')['data'])
    svg = {'curves.svg':curve_plot(d),'cuts.svg':cuts()}
    if args.output:
        args.output.mkdir(parents=True,exist_ok=False)
        for name,s in svg.items():
            (args.output/name).write_bytes(s.encode('utf8'))
        if args.arrays:
            z = read(HERE/'selections.json')['states']
            for k in ('851','3072'):
                gain,sinr = patterns(z[k],evaluate(z[k]))
                np.savez_compressed(args.output/f'maps-{k}.npz',gain=gain,sinr=sinr,
                                    azimuth=np.arange(-180,181),elevation=np.arange(91))
                wire = np.stack([gain,sinr],axis=-1).astype('<f8').tobytes(order='F')
                (args.output/f'grid-{k}.bin').write_bytes(wire)
    print('Two languages, 30 outer steps and nine angular cuts checked.')


if __name__=='__main__':
    main()
