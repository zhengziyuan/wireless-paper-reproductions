"""Index Figures 7 to 11 from model dimensions and cross-check the stored sweeps."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import csv
import io
import json
import math

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]/'replay'
PAPER='mis-communications'
BASE='origins/mis/'


def need(ok,*why):
    if not ok:
        raise ValueError(why)


def data(path):
    with path.open(encoding='utf8',newline='')as fp:
        return list(csv.DictReader(fp))


def read(p):
    return json.loads(p.read_bytes())


def key(m,n,k):
    # One permitted position is a single effective stationary aperture.
    if not math.prod(n) or m==n:
        n=(0,0)
    return f'{m[0]}x{m[1]}-{n[0]}x{n[1]}-{k}'


def axes():
    # Recreate the legacy list first. The displayed two-row orientation
    # is selected separately and does not renumber the configuration bank.
    yield 7,0,(1,2),(1,1),4,0
    yield 8,0,(2,2),(1,1),4,0
    j=0
    for b,k in product((6,8,10),(8,16,32)):
        for n in product(range(1,b+1),repeat=2):
            yield 9,j,(b,b),n,k,0
            j+=1
    j=0
    for b,k in product((8,10,12),(8,16,32)):
        for r in range(b//2+1):
            m,n=(b,b-r),(2*r,b//2)
            yield 10,j,m,n,k,1
            yield 10,j+1,m[::-1],n[::-1],k,2
            j+=2
    for j,(k,linear,b)in enumerate(product(range(2,17,2),(True,False),(6,4,2))):
        yield 11,j,(1,64)if linear else (8,8),(1,b*b)if linear else (b,b),k,0


def settings(replay):
    replay=Path(replay)
    work=replay/BASE
    config=read(replay/'strict/validation/mis-communications-20261229/configurations.json')
    pairs=data(work/'independent/balanced.csv')
    stored={(int(v['figure']),int(v['point']),v['axis']):v for v in pairs}
    need(len(stored)==len(pairs)==2*len(config)==1516,'grid size')
    sources=data(work/'comm-columns.csv')+data(work/'comm-rows.csv')
    design=set()
    plots={f:data(work/f'figures/comm-{f:02d}.csv') for f in range(7,12)}
    alt=data(work/'figures/comm-07-axis.csv')
    need([len(z)for z in plots.values()]==[721,721,600,108,48] and len(alt)==721,'panel lengths')
    output=[]
    fixed=set()
    for (f,j,m0,n0,k,s),p in zip(axes(),config,strict=True):
        need((f,j,m0,n0,k,s)==(p['figure'],p['point'],tuple(p['first']),tuple(p['second']),p['K'],p['scheme']),
             'bank row',f,j)
        for branch in ('columns','rows'):
            m,n=(m0,n0)if branch=='columns'else (m0[::-1],n0[::-1])
            code=key(m,n,k)
            fixed_key=key(m,(0,0),k)
            side=math.isqrt(p['SMS_elements'])
            total_key=key((side,side),(0,0),k)if f==10 else fixed_key
            ref=stored[f,j,branch]
            need((ref['case'],ref['stationary'],ref['total_control'])==(code,fixed_key,total_key),'controls',code)
            need(int(ref['users'])==k,'user binding',code)
            design.update([code,fixed_key,total_key])
            fixed.update([fixed_key,total_key])
            if f>8:
                count=(0 if branch=='columns'else 756)+{9:0,10:600,11:708}[f]+j
                row=sources[count]
                need((int(row['figure']),int(row['point']),row['case'])==(f,j,code),'Python configuration')
            if f!=7 and branch=='rows':
                continue
            axis_control=f==7 and branch=='columns'
            cells=math.prod(m)+math.prod(n)
            positions=1 if math.prod(n)==0 else math.prod(a-b+1 for a,b in zip(m,n))
            need(positions==p['patterns'] and positions*k==p['scheduling_entries'],'schedule dimensions')
            if f==10:
                need(cells==p['SMS_elements']==side**2,'element budget')
            dest=f'figures/comm-{f:02d}'+('-axis'if axis_control else '')+'.csv'
            if f<=8:
                chart=alt if axis_control else plots[f]
                need([float(t['azimuth_deg'])for t in chart]==[(q-360)*.25 for q in range(721)],'angle grid')
                need([float(t['azimuth_deg'])for t in chart if t['target']=='True']==[-60,-20,20,60],'users')
                need(all(t['case']==code and (int(t['m_rows']),int(t['m_cols']))==m and
                         len([a for a in t if a.startswith('position_')])==positions for t in chart),'pattern identity')
                label=chart[0]['mobile_source']
                reference=chart[0]['fixed_source']
            else:
                t=plots[f][j]
                need(t['case']==code and
                     tuple(int(t[a])for a in ('point','K','m_rows','m_cols','n_rows','n_cols',
                     'split','mobile','elements','positions'))==(j,k,*m,*n,s,math.prod(n),cells,positions),
                     'plot coordinate',f,j)
                label,reference=t['source'],t['static_source']
                need(bool(t['square_control'])==(f==10),'equal hardware comparator')
            output.append(dict(paper=PAPER,figure=f,point=j,variant='axis-control' if axis_control else 'main',
                    users=k,first_rows=m[0],first_cols=m[1],second_rows=n[0],second_cols=n[1],
                    split=s,elements=cells,allowed_positions=positions,scheduled_entries=positions*k,
                    min_azimuth_deg=-60,max_azimuth_deg=60,azimuth_step_deg=repr(120/(k-1)),polar_deg=45,
                    pitch_wavelengths=.5,snr_coefficient=.01,case=code,stationary=fixed_key,
                    equal_total=total_key if f==10 else '',alternate_axis=key(m[::-1],n[::-1],k),
                    bank_view=branch,selected_source=label,stationary_source=reference,
                    initial_starts_per_solver=6000,table=BASE+dest))
    need(len(design)==859 and len(fixed)==127 and len(output)==759,'distinct cases')
    need(Counter(r['figure']for r in output if r['variant']=='main')=={7:1,8:1,9:600,10:108,11:48},'coverage')
    py=read(work/'communications-summary.json')['groups']
    mat=read(work/'independent/summary.json')
    for group,count in {'fixed':127,'users':75,'splits':72,'map':585}.items():
        for summary in (py,mat):
            need(summary[group]['items']==count and summary[group]['starts']==6000*count,'screening',group)
    return sorted(output,key=lambda r:(r['figure'],r['point'],r['variant']!='main'))


def render(rows):
    b=io.StringIO()
    writer=csv.DictWriter(b,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return b.getvalue()


def check(replay=ROOT):
    rows=settings(replay)
    need(render(rows)==(HERE/'settings.csv').read_text(encoding='utf8'),'settings.csv')
    return len(rows)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,help='new CSV file')
    dst=cli.parse_args().output
    if dst:
        with dst.open('x',encoding='utf8',newline='') as fp:
            fp.write(render(settings(ROOT)))
    else:
        print(check(),'parameter rows checked. Two axis conventions, 859 distinct problems.')
