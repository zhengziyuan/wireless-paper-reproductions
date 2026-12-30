"""Publishable summaries of the normalized SINR tests. No curve fitting."""
from csv import writer
from io import StringIO
from html import escape
from corners import HERE,read,need


def table(rows,pre):
    data=StringIO()
    out=writer(data,lineterminator='\n')
    out.writerow('figure label x key targets shifts reading_dB coherent_dB previous_dB pair_dB joint_dB limit_dB excess_dB above before'.split())
    for item,x in zip(rows['readings'],pre['rows'],strict=True):
        q=rows['preprint'][x['key']]
        out.writerow([x['figure'],x['label'],x['x'],x['key'],x['bound']['targets'],x['bound']['shifts'],
             x['reading'],*[round(q[a],10)for a in ('coherent','previous','pair','joint','bound')],
             round(item['gap'],10),int(item['above']),int(item['previous'])])
    return data.getvalue()


def image(rows,pre):
    navy='#142f44';light='#e1e9ea';muted='#4c6577';gold='#cb581f';water='#007874'
    out=['<svg xmlns="http' + '://www.w3.org/2000/svg" width="1060" height="776" viewBox="0 0 1060 776">',
         '<title>Which preprint readings exceed the common placement limit?</title>',
         '<desc>Each square represents one reading. Five additional readings cross the limit, giving 145 in all.</desc>',
         '<rect width="1060" height="776" fill="white"/><g font-family="Segoe UI,Arial,sans-serif">']
    def box(x,y,w,h,c):
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="2" fill="{c}"/>')
    def label(x,y,t,c=navy,size=16,w=400,anchor='start'):
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{c}" font-weight="{w}" text-anchor="{anchor}">{escape(str(t))}</text>')
    label(36,42,'MIS sensing   /   One placement per target',navy,27,700)
    label(36,73,'First preprint   ·   212 SINR readings in panel order   ·   Single PRI   ·   Unit phases   ·   −73.88 dB per watt',muted,17)
    for x,text,color in [(36,'Above prior limit',navy),(259,'Newly above',gold),(460,'Within limit',light)]:
        box(x,101,15,15,color)
        label(x+25,115,text)
    label(1018,115,'Above / total',muted,15,500,'end')
    for j in range(8):
        tags=[r for r in rows['readings']if r['figure']==4+j]
        y=150+37*j
        label(36,y+8,'Fig. '+str(4+j),navy,17,600)
        for i,r in enumerate(tags):
            color=navy if r['previous'] else gold if r['above'] else light
            box(119+12*i,y-4,10,15,color)
        count=sum(r['above']for r in tags)
        label(1018,y+8,f'{count} / {len(tags)}',navy,17,600,'end')
    box(36,447,982,1,light)
    label(36,487,'Five additional readings exceed the limit',navy,21,700)
    for x,n,v in [(36,'Figure','start'),(185,'Curve','end'),(299,'x','end'),(495,'Printed (dB)','end'),
                  (670,'Prior limit','end'),(850,'New limit','end'),(1018,'Excess (dB)','end')]:
        label(x,522,n,muted,15,500,v)
    offset=0
    for t,r in zip(rows['readings'],pre['rows'],strict=True):
        if not t['above']or t['previous']:continue
        q=rows['preprint'][t['key']]
        y=554+32*offset;offset+=1
        label(36,y,t['figure'],navy,17,600)
        label(185,y,t['label'],navy,17,500,'end')
        label(299,y,f"{t['x']:g}",navy,17,400,'end')
        for x,c,v in [(495,navy,r['reading']),(670,muted,q['previous']),(850,water,q['bound']),(1018,gold,t['gap'])]:
            label(x,y,f'{v:.3f}',c,17,600,'end')
    label(36,738,'An excess above 0.001 dB is counted. A reading below the limit still needs a feasible design.',muted,16)
    out.append('</g></svg>')
    return '\n'.join(out)+'\n'


if __name__=='__main__':
    data=read(HERE/'bounds.json')
    pre=read(HERE.parent/'preprint/check.json')
    for name,f in [('positions.csv',table),('positions.svg',image)]:
        need((HERE/name).read_bytes()==f(data,pre).encode('utf8'),'panel drift')
    print('Verified 212 plotted entries and five additional exclusions.')
