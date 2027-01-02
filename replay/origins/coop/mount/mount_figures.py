"""Protection sweeps for matched mounting and directional-gain comparisons."""
from html import escape
from pointing import need
from panels import (Sheet,W,H,SEA,BLUE,ORANGE,IRIS,MUTED,SOFT,INK,chart,ceiling)

KEYS=(
    ('sphere','Original gain',(MUTED,'7 5','square')),
    ('rotated','Tilt only',(IRIS,'3 5','diamond')),
    ('front','Facing user, cosine',(ORANGE,'8 4','triangle')),
    ('narrow','Tilted, cosine cubed',(BLUE,'8 3 2 3','square')),
    ('tilted','Tilted, cosine',(SEA,'','dot')),
)
SLOTS=(('AP-AO',20),('MR-TTS-TS',20),('AP-AO',0),('MR-TTS-TS',0))


class Study(Sheet):
    def __init__(self,heading,note,detail):
        self.items=[
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
            'role="img" aria-labelledby="heading information" font-family="Arial, Liberation Sans, sans-serif" '
            'stroke-linejoin="round" stroke-linecap="round">',
            f'<title id="heading">{escape(heading)}</title>',
            f'<desc id="information">{escape(note+" "+detail)}</desc>']
        self.rect(0,0,W,H,'#f4f7f7')
        self.rect(0,0,W,7,SEA)
        self.text(46,43,'MOUNTING SENSITIVITY     /     COOPERATIVE SATELLITE DOWNLINK',15,SEA,700)
        self.text(1394,43,'SIX TERMINALS     /     25 SUBSURFACES PER RIS',15,SOFT,700,'end')
        self.text(46,88,heading,34,INK,700)
        self.text(46,120,note,18,SOFT)
        self.text(46,918,detail,16,SOFT)
        for i,(_,label,style)in enumerate(KEYS):
            self.key(55+i*277,159,style,label)


def draw(rows,lat=None,metric='minimum'):
    if lat is None:
        values=[r for r in rows if r['layout']=='MSC']
        sheet=Study('The same three satellites under five panel models',
             'Minimum user SINR (linear) with 50 W per satellite. The four sensitivity controls each solve the phase and power problems again.',
             'Original gain and tilt only omit angular loss. The cosine and cosine-cubed controls also change the reflected GEO interference.')
    else:
        values=[r for r in rows if r['latitude']==lat]
        rate=metric=='sum_rate'
        title='Sum rate' if rate else 'Minimum SINR'
        sheet=Study(f'{title} ratio against a single satellite at {lat:g} degrees',
             'Three satellites divided by the stronger single-satellite design. Values above 1 favor cooperation. Total power 150 W and 48 transmit elements.',
             'Pick the single-satellite aperture by minimum SINR at each limit. '+(
             'Sum rates refer to the very same max-min designs.'if rate else
             'Both 6 by 8 and 4 by 12 are tested. Use the same RIS mount.'))
    for j,(method,db)in enumerate(SLOTS):
        part=[v for v in values if v['scheme']==method and v['leo_db']==db]
        lines=[]
        for tag,label,style in KEYS:
            points=[dict(x=v['limit'],value=v[metric if lat is None else metric+'_ratio'])
                    for v in part if v['profile']==tag]
            need(sorted(a['x']for a in points)==[k/100 for k in range(1,13)],'limit sweep')
            lines.append((label,style,points))
        if lat is not None:
            lines.insert(0,('Equal performance',('#879b9a','2 6','dot'),
                  [dict(x=t,value=1.) for t in (.01,.12)]))
        top=ceiling([p['value']for _,_,group in lines for p in group])
        chart(sheet,4,j,f'{chr(65+j)}    {method}     /     Satellite factor {db} dB',top,lines,False)
    return sheet.result()


def make(rows,selected):
    return {'thresholds.svg':draw(rows),'near.svg':draw(selected,1.25),
            'far.svg':draw(selected,2.5),'rates.svg':draw(selected,1.25,'sum_rate')}
