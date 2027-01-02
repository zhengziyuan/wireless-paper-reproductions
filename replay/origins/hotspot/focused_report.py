"""A full +3 dB panel at the earlier reconstructed beam centres."""
from corrected_figures import (top,series,scale,axis,footer,STAT,BLUE,MUTED,INK)
from corrected_rows import write_table
from focused_feeds import HERE,verify,need


def plot(t):
    h=1090
    c=top(h,'10a    |    Separate beam centres and simultaneous protection',
          'Footprint model    /    50 km between beam centres    /    100 W    /    +3 dB statistical SINR    /    1,000 paired draws',STAT)
    c.label(34,151,'Rates in bit/s/Hz. Columns show the satellite Rician factor. Compare rows on the same 18 channel laws.',15,INK)
    for j,(name,col,se)in enumerate([('Earlier solver','python_mean','python_se'),
                                   ('Reduced solver','mean','se'),('Paired change','python_diff','python_paired_se')]):
        axes=[(col,se)]if j==2 else [('python_mean','python_se'),('mean','se')]
        ticks=scale([r[k]+side*1.96*r[s]for k,s in axes for r in t for side in (-1,1)])
        for i,d in enumerate((0,10,20)):
            xy=axis(c,84+370*i,214+j*265,277,147,f'{d} dB    /    {name}',range(1,7),ticks,'Hotspot users',(.8,6.2))
            for p,scheme in enumerate(STAT):
                data=[(r['U'],r[col],r[se])for r in t if r['method']==scheme and r['db']==d]
                need(len(data)==6,'scheme')
                series(c,xy,scheme,data,se=True,shift=(p-1)*3.)
    return footer(c,h,'Earlier Python solver uses U + 1 starts. The reduced solver uses 50. Whiskers span ±1.96 standard errors.',
           'Changes include both algorithm and search budget. Beam centres are assumed. Markers shift slightly where lines overlap.')


def results():
    t=[r for i in range(1,19)for r in verify(i)]
    need(len(t)==54 and sum(x['all_starts']for x in t)==2700,'outcome count')
    summary=dict(stops=sum(r['stops']for r in t),selected=sum(r['selected_stop']for r in t),
                 minimum=min(r['min_protected']for r in t),largest_need=max(r['required_w']for r in t))
    for name in STAT:
        v=[r for r in t if r['method']==name]
        summary[name]=dict(best=max(r['python_diff']for r in v),worst=min(r['python_diff']for r in v),
            above=sum(r['python_diff']>1.e-6 for r in v),below=sum(r['python_diff']<-1.e-6 for r in v),
            largest_gap=max(abs(r['python_mean']-r['matlab_mean'])for r in v))
    return dict(files={'focused.csv':write_table(t),'focused.svg':plot(t)},summary=summary)


if __name__=='__main__':
    r=results()
    import csv,io,math
    need((HERE/'focused.svg').read_bytes()==r['files']['focused.svg'].encode(),'plots')
    with (HERE/'focused.csv').open(encoding='utf8')as f:
        for a,b in zip(csv.DictReader(f),csv.DictReader(io.StringIO(r['files']['focused.csv'])),strict=True):
            need(set(a)==set(b),'table')
            for k,value in b.items():
                if a[k]!=value:
                    need(math.isclose(float(a[k]),float(value),rel_tol=1.e-9,abs_tol=1.e-10),k)
    print(r['summary'])
