"""Render fixed-phase placement counts and worst-target scores."""
from html import escape
from schedule import read,HERE,LABELS,need


def chart(d):
    q=d['profiles']['py'];B='#162E43';G='#526678';T='#00746D'
    title='MIS sensing    /    How smoothing changes the starting objective'
    desc='Figure 4 inputs. All 6,000 initial phase pairs stay fixed as the smoothing parameter varies.'
    s=['<svg xmlns="http' '://www.w3.org/2000/svg" width="1100" height="644" viewBox="0 0 1100 644">',
       f'<title>{title}</title><desc>{desc}</desc>','<rect width="1100" height="644" fill="#FFFFFF"/>',
       '<g font-family="Segoe UI,Arial,sans-serif">']
    def txt(x,y,t,size=14,color=B,weight=400,anchor='start'):
        s.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}">{escape(str(t))}</text>')
    txt(34,42,title,26,B,700)
    txt(35,72,desc,16,G)
    txt(35,119,'Starts with a nonnegative worst-target score',18,B,650)
    txt(1061,118,'Count out of 6,000',14,G,400,'end')
    labels=['Initial simplex','Largest entry','Best placement']
    for i,key in enumerate(LABELS):
        y=158+i*49;txt(35,y+5,labels[i],15,B,600)
        for j,v in enumerate(q[key]['nonnegative'][:14]):
            x=185+j*63
            col='#EEF3F5' if v==0 else '#CEEBE6' if v<1500 else '#94D5CB' if v<3500 else '#13766E' if v<5000 else '#00675D'
            s.append(f'<rect x="{x}" y="{y-21}" width="60" height="43" rx="4" fill="{col}"/>')
            txt(x+30,y+5,v,15,'#FFFFFF' if v>=3500 else B,600,'middle')
    txt(35,306,'Halvings',14,G)
    for j in range(14):txt(215+j*63,306,j,14,G,400,'middle')
    txt(35,337,'The smoothing parameter starts at 10 and falls to 10 / 8,192. Each value uses the same original phases and full angular grid.',15,G)
    txt(35,388,'Largest worst-target score among starting pairs',18,B,650)
    txt(1061,387,'Linear ratio',14,G,400,'end')
    for x,t in zip((436,727,1024),('Initial smoothing','Last scheduled value','Hard minimum'),strict=True):
        txt(x,426,t,15,G,500,'end')
    for i,k in enumerate(LABELS):
        y=462+36*i
        txt(37,y,labels[i],16,B,600)
        for x,j in ((436,0),(727,13),(1024,14)):
            txt(x,y,f"{q[k]['best'][j]:.8f}",16,T,600,'end')
    txt(35,588,'Largest entry selects the largest initial weight in each row. Best placement chooses the highest score per target.',15,G)
    txt(35,614,'The hard minimum retains the denominator regularizer. None of these rows represents a completed phase optimization.',15,G)
    return '\n'.join(s+['</g></svg>',''])


if __name__=='__main__':
    need(chart(read(HERE/'summary.json'))==(HERE/'schedule.svg').read_text(encoding='utf-8'),'figure data')

