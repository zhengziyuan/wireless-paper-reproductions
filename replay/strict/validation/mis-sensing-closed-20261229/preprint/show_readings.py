"""Version-labelled numerical differences and physical limitations."""
from io import StringIO
from csv import writer
from pathlib import Path
from v1_summary import HERE,read,require


def table(q):
    raw=StringIO()
    csv=writer(raw,lineterminator='\n')
    csv.writerow('v1_figure curve x v1_key prior_key same_label_at_figure_plus_three M_side N_side azimuths elevations dBm v1_dB upper_dB above python_closed_dB matlab_closed_dB python_delta_dB matlab_delta_dB'.split())
    for r in q['rows']:
        p=q['settings'][r['key']]
        values=[r['figure'],r['label'],r['x'],r['key'],r['prior'],r['same_point'],p['ms1'][0],
                p['ms2'][0],p['Kphi'],p['Ktheta'],p['power_dbm'],r['reading'],round(r['bound']['combined_db'],8),int(r['above'])]
        values.extend(round(r['closed'][k],8)if 'closed'in r else None for k in ('python','matlab','python_signed','matlab_signed'))
        csv.writerow(values)
    return raw.getvalue()


def draw(refs,q):
    ink='#112F45';muted='#49687C';rust='#BB471D';sea='#007879';gray='#D9E4E7'
    a=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="800" viewBox="0 0 1040 800">',
       '<title>Beam annotation checks and upper bounds on eight preprint sweeps</title>',
       '<desc>Each plotted SINR is above the coherent bound from its normalized gain labels under the tested noise convention.</desc>',
       '<rect width="1040" height="800" fill="white"/><g font-family="Segoe UI,Arial,sans-serif">']
    def label(x,y,s,size=15,fill=ink,align='start',weight=400):
        a.append(f'<text x="{x}" y="{y}" fill="{fill}" font-size="{size}" font-weight="{weight}" text-anchor="{align}">{s}</text>')
    def dot(x,y,c):
        a.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.6" fill="{c}"/>')
    def line(x,y,xx,yy,c,w=1):
        a.append(f'<path d="M{x:.2f} {y:.2f}L{xx:.2f} {yy:.2f}" stroke="{c}" stroke-width="{w}"/>')
    label(36,44,'MIS sensing   /   Printed SINR and physical limits',27,weight=700)
    label(36,74,'First preprint   ·   30 dBm for the beam panels   ·   −73.88 dB per watt   ·   One pulse repetition interval',16,muted)
    for x,c,title in [(40,rust,'Printed SINR'),(212,sea,'Bound from printed gains'),(490,ink,'Independent design')]:
        dot(x,110,c)
        label(x+12,115,title)
    label(1000,115,'SINR in dB',15,muted,'end')
    b=q['beams']
    for x,n,title,values in [(76,'2','Closed form',b['closed']['sinr']),(580,'3','Python selection 851',b['selected']['851']['sinr'])]:
        label(x,161,'Figure '+n+'   /   '+title,18,weight=650)
        X=lambda j:x+17+j*46
        Y=lambda v:420-6.7*v
        for t in range(0,36,5):
            line(x,Y(t),x+401,Y(t),gray)
            label(x-13,Y(t)+5,t,13,muted,'end')
        for j,(reading,cap,calc)in enumerate(zip(refs['annotations'][n]['sinr'],b['intervals'][n],values,strict=True)):
            xx=X(j)
            y=Y(reading);cy=Y(cap['coherent'])
            line(xx,y,xx,cy,'#D89D88',2)
            dot(xx,y,rust)
            dot(xx,cy,sea)
            dot(xx,Y(calc),ink)
            label(xx,445,j+1,14,muted,'middle')
        label(x+201,468,'Target',14,muted,'middle')
    line(37,491,1003,491,gray)
    label(37,526,'How many curve readings exceed the bound?',20,weight=650)
    label(37,552,'Includes each design once per plotted coordinate. The 17 repeated comparison points are checked separately.',15,muted)
    for k,v in q['summary'].items():
        j=int(k)-4
        x=40+j*124
        pct=v['above']/v['n']
        label(x,594,'Fig. '+k,16,weight=600)
        line(x,614,x+88,614,gray,10)
        line(x,614,x+88*pct,614,rust,10)
        label(x,649,f"{v['above']} / {v['n']}",19,weight=600)
        label(x,675,'Closed'if 'python'in v else 'RALM',14,muted)
    line(37,700,1003,700,gray)
    label(37,733,'For equal layer sizes the four targets share one pattern. Even with zero noise, the weakest target',16,weight=600)
    label(37,758,'cannot exceed −4.77 dB. The two preprint readings at equal size are −1.29 and −1.76 dB.',16,weight=600)
    a.append('</g></svg>\n')
    return '\n'.join(a)


if __name__=='__main__':
    q=read(HERE/'check.json')
    require(table(q)==(HERE/'comparisons.csv').read_text(encoding='utf8'),'CSV')
    require(draw(read(HERE/'v1.json'),q)==(HERE/'readings.svg').read_text(encoding='utf8'),'chart')
    print('Numerical comparisons and chart checked.')
