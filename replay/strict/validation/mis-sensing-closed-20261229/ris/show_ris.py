from discrete import *
from csv import writer
from io import StringIO


def compare_choices(data,exacts,ref,native):
    first=summary(*data[0],ref);second=summary(*data[1],ref)
    result=[]
    need(len(native)==90,'native search coverage')
    objective_errors=[];widths=[]
    for z,t,r in zip(*exacts,native,strict=True):
        ids=['figure','x','target','bits']
        need([z[k] for k in ids]==[t[k]for k in ids]==r[:4],'order')
        objective_errors.append(max(abs(z['value']-t['value']),abs(z['value']-r[4])))
        need(r[5]>0,'empty search')
    need(max(objective_errors)<1e-9,'discrete optimum')
    for left,right in zip(first,second,strict=True):
        row={k:left[k]for k in ('figure','x','label')}
        need(all(right[k]==v for k,v in row.items()),'comparison order')
        key,bits=next((name,k) for k,name in LABELS.items()if name==row['label'])
        q=[z for z in exacts[0]if z['figure']==row['figure']and z['x']==row['x']and z['bits']==bits]
        row.update(rounded_python=left['direct_rounding_db'],rounded_matlab=right['direct_rounding_db'])
        if bits:
            need(len(q)==(4 if row['figure']==15 else row['x']),'all quantized targets')
            top=10*math.log10(min(z['value']for z in q))
            row.update(best=top,upper=top)
        else:
            lo=max(left['lower_db'],right['lower_db'])
            hi=min(left['upper_db'],right['upper_db'])
            need(0<=hi-lo<1e-7,'continuous interval')
            widths.append(hi-lo)
            row.update(best=lo,upper=hi)
        need(max(row['rounded_python'],row['rounded_matlab'])<=row['upper']+1e-8,'phase rounding')
        if row['figure']==15:
            row['reading']=left['printed']
            row['excess']=row['reading']-row['upper']
        result.append(row)
    return dict(rows=result,max_discrete_error=max(objective_errors),max_continuous_interval=max(widths),
          enumeration_totals=[sum(z['visits']for z in lane)for lane in exacts]+[sum(z[5]for z in native)],
          max_direct_loss=[max(z['best']-z[key]for z in result)for key in ('rounded_python','rounded_matlab')])


def tabular(report):
    out=StringIO()
    rows=writer(out,lineterminator='\n')
    keys='figure x label best upper rounded_python rounded_matlab reading excess'.split()
    rows.writerow(keys)
    for row in report['rows']:rows.writerow([row.get(k,'')for k in keys])
    return out.getvalue()


def chart(q):
    ink='#102f45';soft='#556a7b';linecol='#dce4e9';ref='#b34920';teal='#006f70';blue='#2b60a5'
    out=['<svg xmlns="http'+'://www.w3.org/2000/svg" width="1120" height="718" viewBox="0 0 1120 718">',
        '<title>Optimal per-target RIS phases with all off-target echoes</title>',
        '<desc>At the six powers all 18 readouts exceed the attainable SINR. The lower row uses the inferred single elevation grid.</desc>',
        '<rect width="1120" height="718" fill="#ffffff"/><g font-family="Segoe UI,Arial,sans-serif">']
    def text(x,y,s,size=16,c=ink,w=400,align='start'):
        out.append(f'<text x="{x}" y="{y}" fill="{c}" font-size="{size}" font-weight="{w}" text-anchor="{align}">{s}</text>')
    def dot(x,y,c,r=4.2):
        out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}"/>')
    def line(x,y,xx,yy,c,d=1.):
        out.append(f'<path d="M{x:.2f} {y:.2f}L{xx:.2f} {yy:.2f}" stroke="{c}" stroke-width="{d}"/>')
    text(34,42,'RIS sensing   /   Independent phases for every target',28,w=700)
    text(34,72,'Worst-target SINR in dB   ·   10 × 10 array   ·   All other target echoes in the denominator   ·   One PRI',17,soft)
    for x,c,s in [(40,ref,'Figure 15 reading'),(276,teal,'Best feasible phase design'),(588,blue,'Direct rounding of a continuous design')]:
        dot(x,108,c);text(x+13,113,s)
    for f,head,yy,ticks in [(15,'Fig. 15   /   Power (dBm) at four targets',145,[-20,-10,0,10,20,30]),
                            (16,'Fig. 16   /   Target count at 30 dBm',400,[-2,0,2,4,6,8])]:
        line(35,yy,1080,yy,linecol)
        text(35,yy+28,head,18,w=650)
        for j,(k,lab)in enumerate(LABELS.items()):
            rows=[r for r in q['rows']if r['figure']==f and r['label']==lab]
            x=83+351*j
            text(x,yy+55,lab,16,w=600)
            X=lambda i:x+10+52*i
            Y=lambda v:yy+209-137*(v-ticks[0])/(ticks[-1]-ticks[0])
            for t in ticks:
                line(x,Y(t),x+282,Y(t),linecol)
                text(x-10,Y(t)+5,t,14,soft,align='end')
            for i,r in enumerate(rows):
                text(X(i),yy+230,r['x'],14,soft,align='middle')
            for key,c in [('reading',ref),('rounded_python',blue),('best',teal)]:
                if key not in rows[0] or (key=='rounded_python'and k==0):continue
                for i,r in enumerate(rows):
                    if i:line(X(i-1),Y(rows[i-1][key]),X(i),Y(r[key]),c,1.7)
                    dot(X(i),Y(r[key]),c,5.5 if c==blue else 3.6)
    text(35,676,'Rounding depends on the chosen global phase. The lower row uses elevation 50° at each target.',16,soft)
    text(35,701,'The open comparison covers every Figure 15 RIS reading. Original Figure 16 ordinates remain unavailable.',16,soft)
    out.append('</g></svg>')
    return '\n'.join(out)+'\n'
