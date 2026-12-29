"""Unpaired, independent optimizer comparison using the full chapter samples."""
from math import ceil, floor
from figures import Chart, LABELS, PALETTE, INK, GRAY, TEAL, ORANGE, BLUE, histogram
from chapter_summary import HERE, FIVE, ORDER, load_rows
from instant import read,need
from native_summary import load_native


def comparison(q,py,native,original):
    c=Chart('Independent simulations at 20 dB',
        'Each language uses its own 1,000 channels. The same channel enters every method within a language.',986)
    c.legend(42,113,TEAL,'Python')
    c.legend(188,113,ORANGE,'MATLAB')
    c.legend(345,113,INK,'Chapter readings','4 4')
    c.label(1027,117,'Sum rate in bit/s/Hz',14,GRAY,'end')
    means=q['endpoints']['figure4b']
    low=floor(min([min(d['matlab'],d['python']) for d in q['streams'].values()]+means['readings'])/2)*2
    high=ceil(max(*means['readings'],*means['estimates'],*original['endpoints']['figure4b']['estimates'])/2)*2
    x=lambda v:240+(v-low)*776/(high-low)
    for tick in range(low,high+1,2):
        c.line([(x(tick),160),(x(tick),365)],'#DEE6EB',1)
        c.label(x(tick),386,tick,13,GRAY,'middle')
    for i,k in enumerate(FIVE):
        h=173+44*i
        c.label(42,h+4,LABELS[k],16,weight=600)
        d=q['streams'][k]
        c.line([(x(d['python']),h-5),(x(d['matlab']),h+5)],GRAY,1)
        c.dot(x(d['python']),h-5,TEAL,5)
        c.dot(x(d['matlab']),h+5,ORANGE,5)
        c.line([(x(means['readings'][i]),h-14),(x(means['readings'][i]),h+14)],INK,2,'4 4')
    c.label(42,421,'Figure 4b, six users. Each mean uses the original endpoint including runs that reached the RGD cap.',14,GRAY)
    for offset,k in enumerate(('TwoStage','AO100')):
        left=76+510*offset
        data=[[r['observations'][ORDER.index(k)][1]for r in bank] for bank in (py,native)]
        marks=q['endpoints']['figure5'][k]
        low=max(0,2*floor(min([min(s)for s in data]+[m['reading']for m in marks])/2))
        high=2*ceil(max([max(s)for s in data]+[m['reading']for m in marks])/2)
        X,Y=c.axes(left,484,427,200,list(range(low,high+1,2)),[0,.25,.5,.75,1],LABELS[k]+' / Empirical probability')
        for z,col in zip(data,(TEAL,ORANGE),strict=True):
            c.line(histogram(X,Y,z),col,2.5)
        for m in marks:
            c.dot(X(m['reading']),Y(m['p']),INK,4)
    c.label(540,735,'Figure 5 / Sum rate in bit/s/Hz',14,GRAY,'middle')
    c.line([(37,754),(1044,754)],'#CCD8E0',1)
    c.label(40,789,'How different are the two simulated distributions?',18,weight=600)
    for j,k in enumerate(FIVE):
        c.label(396+j*156,822,LABELS[k],14,INK,'end',600)
    for i,(r,label) in enumerate((('delta','MATLAB mean − Python mean'),('independent_se','Standard error of difference'),('ecdf_gap','Largest empirical CDF gap'))):
        h=855+i*31
        c.label(40,h,label,14)
        for j,k in enumerate(FIVE):
            c.label(396+j*156,h,format(q['streams'][k][r],'.4f'),15,INK,'end')
    c.label(39,958,'The standard error assumes independent channel draws. Same-state calculations are tested separately.',14,GRAY)
    return c.finish()


if __name__=='__main__':
    out=comparison(read(HERE/'native-comparison.json'),load_rows(),load_native(),read(HERE/'comparison.json'))
    need(out==(HERE/'independent.svg').read_text(encoding='utf8'),'independent chart')
    print('Independent comparison verified.')
