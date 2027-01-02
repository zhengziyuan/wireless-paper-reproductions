"""Check and plot the 100 W frame-level service controls."""
from corrected_rows import write_table
from corrected_figures import (top,series,scale,bounds,axis,footer,STAT,BLUE,MUTED,INK)
from frame_service import schedules,HERE,need


def draw(t):
    h=932
    c=top(h,'10b    |    Scheduling protection in time',
          'Additional experiment    /    100 W    /    +3 dB statistical SINR during service    /    1,000 paired frames',STAT)
    high=scale(bounds(t))
    for i,d in enumerate([0,10,20]):
        loc=73+370*i
        entries=[r for r in t if r['db']==d]
        duty=[q for q in entries if q['method']=='AO']
        for j,(label,tag)in enumerate([('Mean hotspot sum rate','mean'),('Lowest protected user mean','worst_average_rate')]):
            xy=axis(c,loc,203+302*j,290,162,f'{d} dB    /    {label}',range(1,7),
                 high if j==0 else scale([e[tag]for e in t]),'Hotspot users')
            for name in STAT:
                points=[(q['U'],q[tag],q['se'])for q in entries if q['method']==name]
                need(len(points)==6,'users')
                series(c,xy,name,points,se=j==0)
        c.line(loc,752,loc+290,752)
        for q in duty:
            n=q['slots']
            c.label(xy[0](q['U']),779,'1'if n==1 else f'1/{n}',14,BLUE,'middle')
        c.label(loc+145,808,'Fraction of a frame per protected user',13,MUTED,'middle')
    c.label(34,148,'Rates in bit/s/Hz per full frame. Columns show satellite Rician factors.',14,INK)
    return footer(c,h,'Rates include inactive time. Each protected receiver gets one slot per frame. Hotspot users can receive in every slot.',
        'Whiskers span ±1.96 standard errors. Fixed beams enforce a ratio of moments. Per-draw outage is reported separately.')


def results():
    t,u,v=schedules()
    return {'frame-rates.csv':write_table(t),'frame-users.csv':write_table(u),
            'frame-differences.csv':write_table(v),'frame-rates.svg':draw(t)}


if __name__=='__main__':
    for key,s in results().items():
        need((HERE/key).read_bytes()==s.encode('utf8'),key)
        print(key,len(s))
