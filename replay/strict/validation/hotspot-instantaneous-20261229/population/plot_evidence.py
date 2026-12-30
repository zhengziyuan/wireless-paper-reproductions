"""Show thresholds against the observed chapter axes."""
from html import escape
from population_report import CURVES,regenerate,HERE,need


def chart(report):
    ink='#122f42';gray='#446174';red='#a43723';blue='#185c7a';muted='#e2eaef'
    out=['<svg xmlns="http'+'://www.w3.org/2000/svg" viewBox="0 0 1192 990" width="1192" height="990">',
       '<title>Hotspot channel law and chapter readings</title>',
       '<desc>Five methods, 36 graph points and three limits on the cooperative sum rate.</desc>',
       '<rect width="1192" height="990" fill="white"/>',
       '<g font-family="Segoe UI,DejaVu Sans,sans-serif">']
    def text(x,y,s,size=15,color=ink,anchor='start',weight=400):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{weight}" '
                   f'font-size="{size}" fill="{color}">{escape(str(s))}</text>')
    def rect(x,y,w,h,c,b=2):
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{b}" fill="{c}"/>')
    text(38,46,'Reading gaps under the reconstructed channel law',28,ink,weight=700)
    text(39,80,'Each mark compares a reading, after its allowance, with an upper bound that allows fully cooperating receivers.',16,gray)
    colors=[muted,'#89bdc1',blue,red]
    for x,i,s in [(40,3,'Above joint 95% limit'),(326,2,'Above pointwise 99% only¹'),(694,1,'Above expectation only'),(1005,0,'Inconclusive')]:
        rect(x,105,22,18,colors[i])
        text(x+30,120,s,14)
    for j,(name,title)in enumerate([('4a','4a   Hotspot users at 10 dB'),('4b','4b   Hotspot users at 20 dB'),
               ('8a','8a   Satellite factor in dB, six users'),('8b','8b   Satellite factor in dB, one user'),
               ('9','9   Thousands of elements per subsurface')]):
        rows=[v for v in report['rows']if v['panel']==name]
        n=len(rows)//5
        box=39 if not j%2 else 624
        top=168+(j//2)*247
        text(box,top,title,17,ink,weight=650)
        gap=419/n
        for i in range(n):
            r=rows[5*i]
            axis=r['users']if j<2 else r['db']if j<4 else r['elements']//1000
            text(box+113+(i+.5)*gap,top+30,axis,13,gray,'middle')
        for l,(method,title) in enumerate(zip(CURVES,('No RIS','Random','AO20','Two-stage','AO100'),strict=True)):
            h=top+41+29*l
            text(box,h+18,title,14)
            for i in range(n):
                r=rows[5*i+l]
                need(r['curve']==method,'method order')
                rank=sum(r['above'].values())
                x=box+113+i*gap
                rect(x,h,gap-4,25,colors[rank])
                text(x+(gap-4)/2,h+18,str(rank)if rank else '·',14,'white' if rank>=2 else ink,'middle',650)
    x=624;top=662
    text(x,top,'Number of readings above each limit',17,ink,weight=650)
    for l,(name,k,c) in enumerate([('Expected rate','expectation',colors[1]),('One mean, 99%','individual_99',blue),
                                  ('All means, 95%','simultaneous_95',red)]):
        y=top+53+l*52
        v=report['counts']['overall'][k]
        text(x,y,name,15)
        rect(x+165,y-16,252,18,muted)
        rect(x+165,y-16,v/180*252,18,c)
        text(x+432,y,str(v)+' / 180',15,ink,weight=650)
    rect(39,886,1113,1,muted)
    text(39,920,'The cell number counts exceeded limits. A dot means the reading is below all three ceilings after its allowance.',15,gray)
    text(39,950,'¹ A value of 2 exceeds the expectation and pointwise limits. The joint limit covers all 180 means of 1,000 draws at once.',15,gray)
    out.append('</g></svg>')
    return ''.join(out)


if __name__=='__main__':
    need(chart(regenerate())==(HERE/'comparison.svg').read_text('utf8'),'figure')
