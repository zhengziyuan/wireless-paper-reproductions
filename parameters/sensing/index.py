"""Index sensing Figures 2 through 16 and check settings, geometry and branch identities."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import ast
import csv
import io
import json
import math

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]/'replay'
PAPER='mis-sensing'
BASE='origins/mis/'


def need(ok,*why):
    if not ok:
        raise ValueError(why)


def data(path):
    with path.open(encoding='utf8',newline='')as fp:
        return list(csv.DictReader(fp))


def read(p):
    return json.loads(p.read_bytes())


SCALES={'single_PRI':10**(-73.88/10),'archive':(.04*.0016)**2/.001}
UPDATED={'single_PRI':'declared','archive':'archived'}


def grid(f):
    """First side, second side, counts in azimuth and polar angle, dBm."""
    if f<=6:
        yield 20,16,3,3,30
    if f in (7,8):
        for p,n in product(range(15,31,3),range(6,10)):
            yield 10,n,2,2,p
    if f in (9,10):
        for m,d in product(range(10,15),range(1,5)):
            yield m,m-d,2,2,30
    if f in (11,12):
        base=8 if f==11 else 5
        for m,n in product(range(base+2,base+8),range(base,base+3)):
            yield m,n,2,2,30
    if f in (13,14):
        for u,(n,v) in product(range(2,8),[(17,2),(16,2),(15,2),(16,3)]):
            yield 20,n,u,v,30
    if f==15:
        for p in range(15,31,3):
            yield 10,8,2,2,p
    if f==16:
        for u in range(1,7):
            yield 10,8,u,1,30


def angles(k,low,high):
    if k==1:
        return [(low+high)/2]
    return [low+(high-low)*i/(k-1) for i in range(k)]


def positions(m,n,az,polar):
    """Zero-based, first coordinate along x, round a positive tie upwards."""
    d=m-n
    need(d>0,'geometric design requires different widths')
    out=[]
    for el,phi in product(polar,az):
        q=d*math.sin(math.radians(el))
        x,y=[math.floor(q*trig(math.radians(phi))+.5+1.e-13) for trig in (math.cos,math.sin)]
        out.append(x*(d+1)+y)
    return out


def controls(home):
    """Read solver constants without importing or running the numerical code."""
    def confirm(name, fixed):
        tree=ast.parse((home/name).read_text(encoding='utf8'))
        found={e.targets[0].id:ast.literal_eval(e.value) for e in tree.body
               if isinstance(e,ast.Assign) and isinstance(e.targets[0],ast.Name)
               and e.targets[0].id in fixed}
        need(found==fixed,'solver constants',name)
    confirm('sense_grid.py',dict(COUNT=6000,TOP=3,OUTER=20,INNER=100,REFINE=600))
    confirm('ensemble.py',dict(STEPS=30,BATCH=32))
    confirm('illumination/offset_search.py',dict(ALIGN=18,GUESS=4,ROUNDS=48,KEEP=16))
    facts=read(home/'source-facts.json')['sensing'][0]
    need(facts['grid']=='wide' and (facts['first_loss']*facts['last_loss'])**2/facts['noise']
         ==facts['echo']==SCALES['archive'] and facts['spacing_ratio']==1/3,'wide-sector normalization')
    for name,clue in [('ensemble.py','241219071*pow(16807,'),('sensing.py','seed=241219071'),
                      ('illumination/offset_search.py','np.random.default_rng(7331+group)')]:
        need(clue in (home/name).read_text(encoding='utf8'),'seed',name)
    route_counts=[]
    for i,expected in enumerate((768,4,21,135,768,3816,15144)):
        q=read(home/f'illumination/seeds/seed-{i}.json')
        routes=q['routes']
        need(q['group']==i and routes['classes']==expected and
             sum(int(k)*n for k,n in routes['sizes'].items())==routes['total'] and
             routes['total']==math.perm(9,4 if i==0 else i),'route census',i)
        route_counts.append(expected)
    return route_counts


def settings(replay=ROOT):
    plan=read(replay/'strict/validation/mis-sensing-closed-20261229/settings.json')
    ref=plan['physics']
    need(ref['spacing_over_wavelength']==1/3 and ref['reference_echo_db']==-73.88 and
         ref['reference_echo_unit']=='inverse_watt' and ref['power_dbm']==30 and
         ref['pslr_grid']==[60,60] and ref['pslr_epsilon']==1.e-12 and
         ref['mainlobe_guard_azimuth_deg']==22.5 and ref['mainlobe_guard_elevation_deg']==10,'units')
    cases=plan['points']
    lookup={(f,j):i for f,j,i in plan['lookup']}
    need(len(cases)==92 and len(lookup)==len(plan['lookup'])==189 and
         set(lookup.values())==set(range(92)),'lookup')
    home=replay/BASE
    route_counts=controls(home)
    geodata=data(home/'geometry-fields/settings.csv')
    geo={(int(r['figure']),int(r['point0']),r['scale']):r for r in geodata}
    matrix=data(home/'illumination/comparison.csv')
    lamps={(int(r['figure']),int(r['point']),r['scale'],r['law']):r for r in matrix}
    need(len(geo)==len(geodata)==136 and len(lamps)==len(matrix)==72,'cross references')
    rows=[]
    for f in range(2,17):
        source=f'figures/echo-{f:02d}.csv'
        table=data(home/source)
        dims=list(grid(f))
        need(len(table)==({2:18,3:18,4:9,5:120,6:120}.get(f,2*len(dims))) and
             all(int(r['figure'])==f for r in table),'panels',f)
        for j,(m,n,u,v,p) in enumerate(dims):
            i=lookup[f,j]
            need(cases[i]==dict(ms1=[m,m],ms2=[n,n],Kphi=u,Ktheta=v,power_dbm=p),'point',f,j,i)
            az=angles(u,0,90)
            pol=angles(v,30,70)
            slots=(m-n+1)**2
            for tag,refgain in SCALES.items():
                if f==4 and tag=='archive':
                    continue  # one shared sidelobe design, two SINR evaluations
                subset=[r for r in table if r.get('scale',tag)==tag and int(r.get('point',0))==j]
                eta=refgain*10**((p-30)/10)
                trial=trial_base=used=starts=law=extra=''
                if f in (2,3,4):
                    need([int(r['target']) for r in subset]==list(range(9)),'target ids')
                    for r,(el,phi) in zip(subset,product(pol,az),strict=True):
                        a,b=int(r['row']),int(r['column'])
                        need((float(r['azimuth']),float(r['polar']))==(phi,el) and
                             0<=a<=m-n and 0<=b<=m-n and int(r['slot'])==a*(m-n+1)+b,'target',f,i)
                    assigned=[int(r['slot']) for r in subset]
                    used=len(set(assigned))
                    if f==2:
                        model='geometric'
                        need(assigned==positions(m,n,az,pol),'analytic')
                    elif f==3:
                        model='all-start refine'
                        trial,trial_base,starts=(2993 if tag=='single_PRI' else 237),0,6000
                        need(all(int(r['trial'])==trial for r in subset),'selected refinement')
                    else:
                        model='protected sector'
                        trial,trial_base=851,1
                        need(all(r['design']=='floor851_fixed' and
                                 float(r['signal'])+1.e-8>=float(r['power_floor'])>0 and
                                 float(r['sector_lower_dB'])<=float(r['sector_upper_dB']) and
                                 math.isfinite(float(r['recovered_sinr_dB'])) for r in subset),'sector')
                elif f in (5,6):
                    model='screen'
                    trial,trial_base,starts=(3071 if tag=='single_PRI' else 3777),0,6000
                    need(Counter((r['group'],int(r['outer'])) for r in subset)==
                         Counter(product(('mean','history'),range(1,31))),'trajectory',f)
                    need(all(int(r['selected_trial'])==trial and int(r['peak_step'])==240
                             for r in subset if r['group']=='history'),'screen winner')
                else:
                    r,=subset
                    need(tuple(int(r[k]) for k in ('index','m','n','azimuths','polar','power_dBm','targets','slots'))
                         ==(i,m,n,u,v,p,u*v,slots) and math.isclose(float(r['coefficient']),eta,rel_tol=1.e-10),
                         'dimensions or power',f,j,tag)
                    model='geometric' if f in (8,10,14) else 'optimized'
                    need(r['design']==model,'mislabeled design',f,j)
                    if model=='geometric':
                        extra=BASE+'geometry-fields/settings.csv'
                        g=geo[f,j,tag]
                        assigned=positions(m,n,az,pol)
                        used=len(set(assigned))
                        need(list(map(int,g['geo_slots0'].split()))==assigned and int(g['geo_used'])==used and
                             int(g['opt_used'])==int(r['used']) and
                             math.isclose(float(g['geo_min_dB']),float(r['value_dB']),abs_tol=1.e-8),
                             'primary schedule',f,j,tag)
                    else:
                        starts=6000
                        used=int(r['used'])
                        need(1<=used<=min(slots,u*v),'position count')
                        if f>=15:
                            law='program'
                common=dict(paper=PAPER,figure=f,point=j,variant='main' if f<15 else 'earlier',
                    case=i,scale=tag,design=model,first_side=m,second_side=n,azimuth_count=u,polar_count=v,
                    azimuth_deg=' '.join(f'{x:.12g}' for x in az),polar_deg=' '.join(f'{x:.12g}' for x in pol),
                    targets=u*v,available_slots=slots,used_slots=used,geometric_defined=int(m>n),
                    power_dBm=p,tx_W=10**((p-30)/10),echo_per_W=refgain,coefficient=eta,
                    pitch_wavelengths=1/3,wavelength_m=.025,trial=trial,trial_base=trial_base,screened_starts=starts,
                    mis_seed=241219071 if f!=2 else '',route_classes='',solver='phase stream' if f!=2 else '',
                    scan_outer_cap=30 if f in (3,5,6) else 20 if f>=7 else '',
                    scan_inner_cap=8 if f in (3,5,6) else 100 if f>=7 else '',
                    scan_scope='direct numerical' if f in (3,5,6) else 'numerical comparison' if f>=7 else '',
                    numerical_source=r['source'] if f>=7 else '',
                    incidence=law,ris_bits='1 2 continuous' if f>=15 else '',table=BASE+source,
                    table_rows=len(subset),schedule_detail=extra)
                rows.append(common)
                if f>=15:
                    group=0 if f==15 else j+1
                    for mode in ('path','program','normal'):
                        updated=UPDATED[tag]
                        b=lamps[f,j,updated,mode]
                        need((int(b['index']),int(b['power_dBm']),int(b['targets']))==(i,p,u*v)
                             and math.isclose(float(b['p']),eta,rel_tol=1.e-10),'incidence',f,j,updated)
                        need(all(math.isfinite(float(b[k+'_after'])) for k in ('mis','b0','b1','b2')),
                             'incomplete baseline',f,j,updated)
                        rows.append(dict(common,variant='main' if mode=='path' else 'incidence-control',
                            scale=updated,design='route search and electronic controls',incidence=mode,
                            used_slots='',screened_starts='',mis_seed=7331+group,
                            route_classes=route_counts[group],solver='default_rng',numerical_source='',
                            scan_scope='route alignment and screening',scan_outer_cap='',scan_inner_cap='',
                            table=BASE+'illumination/comparison.csv'))
    need(len(rows)==449 and len({(r['figure'],r['point'],r['scale'],r['incidence']) for r in rows})==449,
         'branch coverage')
    return rows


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
        print(check(),'parameter rows checked. 92 cases, 189 figure entries, 72 updated incidence rows.')
