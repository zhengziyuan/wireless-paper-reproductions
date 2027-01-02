"""Audit paired version comparisons without reading artwork or original figures.

Run under Python 3.12. No third-party packages are needed. This small audit
checks transitions between computations. See RUN.md for the physical solves.
"""
import argparse
import cmath
import csv
import json
import math
from pathlib import Path
from statistics import fmean, median, stdev

BASE = Path(__file__).resolve().parent / 'origins'


def require(ok, *args):
    if not ok:
        raise ValueError(args)


def close(left, right, label, tol=2e-9):
    require(math.isclose(float(left), float(right), abs_tol=tol, rel_tol=1.e-12),
            label, left, right)


def table(file):
    with (BASE / file).open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        names = reader.fieldnames
        require(names and len(set(names)) == len(names), file, 'duplicate heading')
        rows = list(reader)
    require(rows and all(None not in r and None not in r.values() for r in rows),
            file, 'missing or malformed row')
    return rows


def only(rows, **key):
    found = [r for r in rows if all(r[k] == str(v) for k,v in key.items())]
    require(len(found) == 1, key, len(found))
    return found[0]


def item(fig, metric, before, after, a, b, n='', se=''):
    a,b = float(a),float(b)
    require(math.isfinite(a) and math.isfinite(b), fig, metric)
    return dict(figure=fig, metric=metric, baseline=before, comparison=after,
                old_value=a, new_value=b, difference=b-a, paired_n=n, difference_se=se)


def hotspot():
    rows = table('hotspot/qrcontrast/paired.csv')
    require(sorted(int(z['draw']) for z in rows) == list(range(1000)), 'draw identifiers')
    for z in rows:
        for n in ('20','100'):
            close(float(z['domain'+n])-float(z['strict'+n]), z['change'+n], 'selection')
    for a,b in [('affine_strict100','affine_domain100'), ('strict100','domain100'),
                ('scaled100','domain100'), ('AO100','Joint600')]:
        x = [float(r[a]) for r in rows]
        y = [float(r[b]) for r in rows]
        d = [v-u for u,v in zip(x,y,strict=True)]
        yield item('4b','sum rate (bit/s/Hz)',a,b,fmean(x),fmean(y),len(d),stdev(d)/math.sqrt(len(d)))

    schemes = table('hotspot/fairness/summary.csv')
    users = table('hotspot/fairness/users.csv')
    require(len({r['policy'] for r in schemes})==len(schemes)==9 and len(users)==144, 'nine schemes')
    old=only(schemes,policy='Sum, alternating')
    for s in schemes:
        sample=[r for r in users if r['policy']==s['policy']]
        require(sorted(int(r['terminal']) for r in sample)==list(range(1,17)), 'receiver indexing')
        h=[float(r['average']) for r in sample if r['protected']=='0']
        require(len(h)==6 and 0<=float(s['average_min'])<=min(h)+1.e-10, 'minimum and mean')
        close(min(h),s['worst_average'],'minimum average user rate')
        close(sum(h),s['mean'],'total mean')
        if s['policy']=='Sum, direct':
            require(s['vs_ao']==s['paired_se']=='','unreported paired field')
        else:
            close(float(s['mean'])-float(old['mean']),s['vs_ao'],'paired sum rate')
    for policy in ('Together, optimized','Slots, switch phases'):
        z=only(schemes,policy=policy)
        yield item('10','sum rate (bit/s/Hz)',old['policy'],policy,old['mean'],z['mean'],1000,z['paired_se'])
        yield item('10','worst mean (bit/s/Hz)',old['policy'],policy,old['worst_average'],z['worst_average'])
    guards=table('hotspot/theory/bounds/bounds.csv')
    require(len({(v['case'],v['ris']) for v in guards})==len(guards)==10, 'power intervals')
    for v in guards:
        lo,hi=float(v['lower']),float(v['upper'])
        require(0<lo<=hi<=float(v['unconditional'])+1.e-6 and hi-lo<.000251 and
                float(v['min_protected'])>=float(v['target']) and float(v['power_W'])<=100, 'protected bounds')
        close(hi-lo,v['gap'],'fixed case gap')


def coop():
    ref = table('coop/propagation/curves.csv')
    rows = table('coop/polish/results.csv')
    require(len(rows) == len({(z['case'],z['method']) for z in rows}) == 72, 'design count')
    for z in rows:
        old = only(ref,figure=z['figure'],case=z['case'],scheme=z['method'])
        close(old['limit'],z['limit'],'protection')
        for q,column in ((old,'minimum'),(z,'selected')):
            close(min(float(q[f'sinr_{i}']) for i in range(1,7)),q[column],'weakest user')
        close(old['minimum'],z['main'],'input from propagation model')
        close(float(z['selected'])-float(z['main']),z['over_main'],'gain')
        require(float(z['gt']) <= float(z['limit'])+1.e-8 and
                max(float(z[f'watts_{j}']) for j in range(1,4)) <= float(old['watts'])+1.e-8,
                'protected receiver or satellite power')
    for fig in ('4','5'):
        for method in ('MR-S-TS','MR-TTS-TS'):
            group = [r for r in rows if r['figure']==fig and r['method']==method]
            require(len(group) == 12, 'budget sweep')
            # A median of paired relative gains, never a ratio of medians.
            rel = median(100.*(float(r['selected'])/float(r['main'])-1.) for r in group)
            yield item(fig,method+' paired gain (%)','reference','refined',0.,rel)
    for method in ('AP-AO','MR-S-TS','MR-TTS-TS'):
        z = only(rows,case='M046',method=method)
        yield item('4','min SINR at 0.12',method,method+' refined',z['main'],z['selected'])
    count = sum(float(z['over_input_upper'])>1.e-6 for z in rows)
    yield item('4+5','past all starting caps (cases)','starting phases','refined phases',0,count)

    base='coop/spherical/'
    branch=base+'pool/'
    exact=table(base+'curves.csv')
    fair=table(branch+'matched/curves.csv')
    pairs=table(branch+'matched/comparisons.csv')
    require(len(fair)==384 and len(pairs)==192, 'architecture sizes')
    def inspect(data,tag,scheme):
        v=only(data,figure=11,case=tag,scheme=scheme)
        h=[float(v['sinr_'+str(i)]) for i in range(1,7)]
        close(min(h),v['minimum'],'individual minimum')
        close(math.fsum(math.log2(1.+x) for x in h),v['sum_rate'],'common sum rate')
        require(float(v['max_power'])<=float(v['watts'])+1.e-7 and
                float(v['gt'])<=float(v['limit'])+1.e-8,'resource controls')
        return v
    winners={1.25:0,2.5:0}
    for row in pairs:
        method=row['method']
        m,s=[inspect(fair,row[k],method) for k in ('multi','single')]
        require(3*float(m['watts'])==float(s['watts'])==150. and
                float(m['leo_db'])==float(s['leo_db'])==float(row['leo_db']) and
                int(s['rows'])*int(s['columns'])==3*int(m['rows'])*int(m['columns'])==48,
                'antenna and power match')
        close(m['limit'],s['limit'],'protection match')
        close(s['limit'],row['limit'],'paired budget')
        for v,k in [(m,'multi'),(s,'single')]:
            close(v['minimum'],row[k+'_lower'],'paired endpoint')
        ratio=float(m['minimum'])/float(s['minimum'])
        close(ratio,row['minimum_ratio'],'architecture ratio')
        close(float(m['sum_rate'])/float(s['sum_rate']),row['sum_ratio'],'throughput ratio')
        require(float(row['ratio_low'])<=ratio<=float(row['ratio_high']),'bracket')
        winners[float(s['latitude'])]+=int(float(row['ratio_low'])>1.)
    require(winners=={1.25:96,2.5:12},'recorded order')
    ratio=only(pairs,multi='M045',single='S088',method='MR-TTS-Joint')
    for k,t in [('single','S088'),('multi','M045')]:
        older=inspect(exact,t,'MR-TTS-TS')
        close(older['limit'],.11,'test point')
        yield item('11',t+' minimum SINR','two stages','matched search',older['minimum'],ratio[k+'_lower'])
    x,y=[float(inspect(exact,t,'MR-TTS-TS')['minimum']) for t in ('M045','S088')]
    close(x/y,ratio['initial_ratio'],'baseline denominator')
    yield item('11','multi / single','two stages','matched search',x/y,ratio['minimum_ratio'])
    z=only(table(branch+'finish/finish.csv'),case='M096',method='AP-AO')
    close(float(z['after'])-float(z['before']),z['change'],'phase finish')
    yield item('9','M096 AP minimum SINR','shared commands','final refinement',z['before'],z['after'])


    # Retain the three-start and matched runs. Pair the extra local
    # refinement by case, with one six-user design for both metrics.
    final=table(branch+'matched/finish/curves.csv')
    ratios=table(branch+'matched/finish/comparisons.csv')
    bound=table(branch+'finish/global/pairs.csv')
    separate=table(branch+'finish/global/interval/separation.csv')
    require(len(final)==384 and len(ratios)==len(pairs) and
            len(separate)==len(bound)==96, 'coverage of AP and MR pairs')
    for v in pairs:
        key={k:v[k] for k in ('multi','single','method')}
        r=only(ratios,**key)
        close(r['previous'],v['minimum_ratio'],'matched input')
        for arm in ('multi','single'):
            t=inspect(final,r[arm],r['method'])
            close(t['minimum'],r[arm+'_final'],'matched finish')
            close(t['sum_rate'],r['sum_'+arm],'matched throughput')
        rel=float(r['multi_final'])/float(r['single_final'])
        close(rel,r['minimum_ratio'],'matched finish ratio')
        require((float(v['minimum_ratio'])-1.)*(rel-1.)>0.,'unchanged winner')
        if r['method']=='AP-Joint':
            del key['method']
            q=only(bound,**key)
            i=only(separate,**key)
            close(q['observed'],rel,'same AP controls')
            close(float(q['multi_lower'])/float(q['single_upper']),q['ratio_low'],'AP lower')
            close(float(q['multi_upper'])/float(q['single_lower']),q['ratio_high'],'AP upper')
            winning='multi' if q['latitude']=='1.25' else 'single'
            require((float(q['ratio_low'])>1 if winning=='multi' else float(q['ratio_high'])<1)
                    and q['winner']==winning and i['winner']==key[winning]
                    and {i['winner'],i['loser']}==set(key.values()),'AP classification')
            close(int(i['latitude_mdeg'])/1000,q['latitude'],'same latitude')
            close(int(i['limit_cents'])/100,q['limit'],'same limit')
            require(i['rows']==q['rows'] and i['leo_db']==q['leo_db'] and
                    min(float(i[s]) for s in ('gap_floor','gt_margin','watts_margin'))>0.,
                    'positive separation and resource margins')
            close(float(i['achieved_floor'])-float(i['opponent_ceiling']),i['gap_floor'],
                  'integer interval gap after display rounding',3.e-10)
    for method in ('AP-Joint','MR-TTS-Joint'):
        r=only(ratios,multi='M045',single='S088',method=method)
        yield item('11',method+' M045 / S088','three starts','matched finish',
                   r['three_start'],r['minimum_ratio'])

    mr='coop/spherical/pool/finish/matching-bound/'
    candidates=table(mr+'signs.csv')
    compared=table(mr+'refined.csv')
    fixed=table(mr+'interval/ratios.csv')
    require(len(candidates)==120 and len(compared)==len(fixed)==96,'MR coverage')
    count=0
    for q in compared:
        key={k:q[k]for k in ('multi','single')}
        t=only(fixed,**key)
        m,s=[only(candidates,case=key[k])for k in ('multi','single')]
        for field,a,b in [('matched_augmented','matched_best','matched_best'),
               ('nominal_ratio','lower','lower'),('ratio_low','lower','upper'),('ratio_high','upper','lower')]:
            close(float(m[a])/float(s[b]),q[field],'MR '+field)
        close(100*float(q['limit']),t['limit_cents'],'same protection')
        close(1000*float(q['latitude']),t['latitude_mdeg'],'same latitude')
        require(t['rows']==q['rows'] and t['leo_db']==q['leo_dB'],'array and propagation profile')
        first=q['separation']=='first'
        require((float(q['ratio_low'])>1. if first else float(q['ratio_high'])<1.) and
                (float(t['ratio_lower'])>1. if first else float(t['ratio_upper'])<1.)
                and t['winner']==q['multi'if first else 'single'],'two independent MR rankings')
        count+=int(first)
    require(count==60,'MR winner count')
    e=only(fixed,multi='M045',single='S088')
    first=only(ratios,multi='M045',single='S088',method='MR-TTS-Joint')
    require(float(e['ratio_upper'])<float(first['three_start']),'large early ratio')
    champ=max(candidates,key=lambda r:float(r['matched_change_pct']))
    yield item('11','MR-TTS minimum SINR, '+champ['case'],'matched','also search signs',
               champ['matched'],champ['matched_best'])


def movable():
    rows = table('ma/loading-checked.csv')
    require(len(rows)==len({z['key'] for z in rows})==24, 'paired loadings')
    tests = [('earlier','amplitude','proportional'),
             ('as_plotted','selected','proportional'),
             ('same_proportional','proportional','proportional'),
             ('same_selected','selected','selected')]
    for z in rows:
        for metric,base,end in tests:
            close(float(z['mobile_'+end])-float(z['fixed_'+base]),z[metric],metric)
    z = only(rows,key='p-6-30')
    require([int(z[k]) for k in ('N','M','kappa')] == [6,5,6], 'shared array input')
    for metric,base,end in tests:
        yield item('11-12','MRT rate (bit/s/Hz)','fixed '+base,'mobile '+end,
                   z['fixed_'+base],z['mobile_'+end],50,z[metric+'_se'])

    rows=table('ma/inverse/paired.csv')
    require(len(rows)==len({(r['db'],r['layout']) for r in rows})==550,'array layouts')
    for r in rows:
        require(float(r['Lstar'])<=float(r['original'])+1.e-8, 'Jensen bound')
    group=[r for r in rows if r['db']=='30']
    require(len(group)==50,'30 dB layouts')
    for u,v in [('L0','Lstar'),('Lstar','original'),('original','rate')]:
        x=[float(r[u]) for r in group]
        y=[float(r[v]) for r in group]
        delta=[b-a for a,b in zip(x,y,strict=True)]
        yield item('7','ZF at 30 dB (bit/s/Hz)',u,v,fmean(x),fmean(y),50,stdev(delta)/math.sqrt(50))
    m=only(table('ma/inverse/comparison-eight.csv'),db=10)
    a=only(table('ma/inverse/aperture/means.csv'),panel='main',db=10)
    close(a['multi'],m['rate'],'same mean')
    close(fmean(float(z['original']) for z in rows if z['db']=='10'),m['original'],'original')
    for start,field in [('original','vs_original'),('portfolio','vs_eight')]:
        close(float(m['rate'])-float(m[start]),m[field],'paired gain')
        yield item('7','ZF at 10 dB (bit/s/Hz)',start,'32 starts per criterion',m[start],m['rate'],50,m[field+'_se'])
    close(float(a['best_two'])-float(a['multi']),a['optional'],'additional candidate')
    yield item('7','ZF at 10 dB (bit/s/Hz)','multi','multi + single',a['multi'],a['best_two'],50,a['optional_se'])
    x=only(table('ma/inverse/aperture/exchange.csv'),layout='51',db=25)
    close(float(x['stable'])-float(x['six']),x['change'],'end of exchanges')
    yield item('7','ZF at 25 dB, layout 51','six rounds','stable grid',x['six'],x['stable'])


def rotatable():
    before = table('isac/rescanned.csv')
    after = table('isac-kkt/coordinates.csv')
    fields = 'figure axis coordinate scheme id rho quantity'.split()
    def index(rows):
        keyed = {tuple(z[k] for k in fields):z for z in rows}
        require(len(keyed)==len(rows)==706,'figure coordinates')
        return keyed
    a,b = index(before), index(after)
    require(a.keys()==b.keys(),'unaligned axes')
    for key,new in b.items():
        old = a[key]
        require(old['channels']==new['channels']=='100','sample size')
        for col in ('utility','rate','nmse'):
            close(old[col],new['previous_'+col],('incumbent',col))
        for z in (old,new):
            close(float(z['rate'])-float(z['rho'])*float(z['nmse']),z['utility'],'utility identity')
        close(float(new['utility'])-float(old['utility']),new['combined_utility_gain'],'utility delta')
    setting = only(table('isac-kkt/settings.csv'),id=42)
    z = only(after,figure=3,id=42)
    x = only(before,figure=3,id=42)
    require(z['scheme']=='Rot+Rot' and float(z['x'])==30 and float(z['rho'])==10,'scenario')
    yield item('3','utility','prior selection','local Newton',x['utility'],z['local_utility'],
               100,setting['local_utility_gain_se'])
    yield item('3','utility','prior selection','Newton + reuse',x['utility'],z['utility'],
               100,z['combined_utility_gain_se'])
    for fig,metric in ((5,'rate'),(7,'nmse')):
        q = only(after,figure=fig,id=42)
        close(z[metric],q['y'],'same design for all metrics')
        close(float(q[metric])-float(x[metric]),setting['combined_'+metric+'_gain'],'paired shift')
        yield item(str(fig),metric,'prior selection','Newton + reuse',x[metric],q[metric],
                   100,setting['combined_'+metric+'_gain_se'])

    combined=table('isac-kkt/receiving/final/coordinates.csv')
    c=index(combined)
    require(c.keys()==b.keys(),'combined axes')
    settings=table('isac-kkt/receiving/final/summary.csv')
    require(sorted(int(v['id']) for v in settings)==list(range(390)), 'setting coverage')
    require(sum(int(v['final_ordinary']) for v in settings)==34465 and
            sum(int(v['final_clear']) for v in settings)==39000,'separate tests')
    for key,v in c.items():
        j=int(v['id'])
        q=settings[j]
        require(int(q['id'])==j and v['channels']=='100','paired channels')
        for metric in ('utility','rate','nmse'):
            close(q['previous_'+metric],b[key][metric],'initial state')
            close(v[metric],q['final_'+metric],'combined metric')
        close(v['y'],v[v['quantity']],'display')
        close(float(v['rate'])-float(v['rho'])*float(v['nmse']),v['utility'],'combined utility')
    z=settings[42]
    for fig,metric in ((3,'utility'),(5,'rate'),(7,'nmse')):
        close(float(z['final_'+metric])-float(z['previous_'+metric]),z['delta_'+metric],'reused channels')
        yield item(str(fig),metric,'Newton + reuse','combined',z['previous_'+metric],
                   z['final_'+metric],100,z['delta_'+metric+'_se'])


    rx='isac-kkt/receiving/'
    direct=table(rx+'active/diagnostics.csv')
    extra=table(rx+'active/comparison.csv')
    require(len(direct)==65 and len(extra)==40,'direct-ray coverage')
    for r in direct:
        q=settings[int(r['id'])]
        require(r['old_clear']==r['clear']==q['final_clear']=='100' and
                r['ordinary']==q['final_ordinary'] and r['different']=='0',
                'physical recheck')
    old=sum(int(r['old_switch']) for r in direct)
    new=sum(int(r['switch']) for r in direct)
    require((old,new)==(3127,3121),'active switch count')
    yield item('2-16','changed visibility (moves)','all directions','physical rays',old,new)
    for r in extra:
        q=settings[int(r['id'])]
        for key in ('utility','rate','nmse'):
            close(r['old_'+key],q['final_'+key],'start control')
            close(float(r[key])-float(r['old_'+key]),r['delta_'+key],'extra start')
        close(float(r['rate'])-float(q['rho'])*float(r['nmse']),r['utility'],'utility after extra start')
        require(0<=int(r['promoted'])<=int(r['clear'])<=int(r['starts'])<=100,'admission')
    for fig,j in (('2',2),('8',62)):
        r=only(extra,role='physical',id=j)
        yield item(fig,'utility, setting '+str(j),'combined','physical start',
                   r['old_utility'],r['utility'],100,r['delta_utility_se'])
    seven=table(rx+'corners/independent/seven.csv')
    require(len(seven)==len({(r['id'],r['seed']) for r in seven})==7,'angular controls')
    for r in seven:
        close(float(r['utility_after'])-float(r['utility_before']),r['gain'],'joint axes')
        require(float(r['gain'])>0.,'gain')
    require(sum(float(r['gain'])>1.e-6 for r in seven)==6,'beyond single-axis probes')

    coupled=table(rx+'coupled/settings.csv')
    require(len(coupled)==390 and sum(int(t['adopted'])for t in coupled)==1457,'coupled trials')
    for r in coupled:
        close(float(r['utility'])-float(r['old_utility']),r['delta_utility'],'coupled utility')
        require(int(r['channels'])==100 and int(r['utility_down'])==0,'new controls')
    q=max(coupled,key=lambda r:float(r['delta_utility']))
    require(q['id']=='72','largest mean change')
    yield item('8','utility, setting 72','combined','coupled rotation',
               q['old_utility'],q['utility'],100,q['delta_utility_se'])


    bridge='isac-kkt/bridge/'
    solved=table(bridge+'solves.csv')
    switched=table(bridge+'paired.csv')
    rotations=table(bridge+'rotation.csv')
    active=table(bridge+'activity.csv')
    require(len(solved)==36 and len(switched)==160 and len(active)==24,'bridge scope')
    require(sum(int(v['two'])for v in active)==185 and
            all(int(v['two'])==int(v['floor_count'])for v in active),'visible pairs')
    for z in switched+rotations:
        close(float(z['rate'])-10*float(z['nmse']),z['mean'],'paired utility')
    for b,figure in ((0,2),(2,3)):
        s=dict(b=b,scheme='Rot+Rot')
        first=only(solved,**s,sign='H',mirror=0)
        target=only(solved,**s,sign='T',mirror=0)
        for mode,interpretation in [('fixed','reuse H control'),('align','phase fit'),
                                    ('cold','separate starts')]:
            z=only(switched,**s,contrast='H-T',method=mode)
            require(int(z['n'])==100,'paired samples')
            after=float(first['utility'])+float(z['mean'])
            if mode=='cold':
                close(after,target['utility'],'T endpoint utility')
            yield item(str(figure),f'30 dBm utility, b={b}','H',f'T, {interpretation}',
                       first['utility'],after,100,z['se'])
        for model in ('H','T','C'):
            gain=only(rotations,b=b,contrast=model,scheme='Rot',method='cold')
            require(int(gain['n'])==100 and float(gain['mean'])>0,'mean rotation gain',model,b)


def communications():
    # The grouping in the published text constrains the two outer users
    # to share one position. Re-optimize the unit phases analytically.
    root = BASE/'mis/communication-theory'
    sol = json.loads((root/'four_cells.json').read_bytes())
    curves = table('mis/figures/comm-08.csv')
    require(len(curves)==721 and {float(z['azimuth_deg']) for z in curves}==
            {j/4 for j in range(-360,361)},'azimuth coverage')
    q = math.pi/math.sqrt(2)
    c2 = q*math.cos(math.radians(60))
    d = (q*math.cos(math.radians(20))-c2)/2
    unit = lambda t: cmath.rect(1.,t)
    fixed = (1.,unit(-c2),-1.,unit(-c2-d))
    before = []
    released = []
    for alpha,pos in zip((-60,-20,20,60),(4,3,3,4),strict=True):
        theta = math.radians(alpha)
        b,c = q*math.sin(theta),q*math.cos(theta)
        field = sum(fixed[j]*unit((j//2)*b+(j%2)*c)*(-unit(d) if j+1==pos else 1.)
                    for j in range(4))
        before.append(.01*abs(field)**2)
        z = only(curves,azimuth_deg=float(alpha))
        require(z['target']=='True','marked angle')
        gain = max(float(z[f'position_{j}']) for j in range(1,5))
        released.append(gain)
        close(gain,z['maximum'],'scanned positions')
    cap = .08*(1.+abs(math.cos(q*math.sin(math.radians(60)))))
    close(min(before),cap,'attainment with prescribed grouping',1.e-13)
    close(sol['mobile'],sol['upper'],'attainment with free positions',1.e-13)
    close(min(released),sol['mobile'],'numeric vs analytic optimum')
    yield item('8','minimum linear SNR','static optimum','prescribed grouping',sol['fixed'],min(before))
    yield item('8','minimum linear SNR','prescribed grouping','free assignment',
               min(before),sol['mobile'])

    costs=table('mis/travel/travel.csv')
    stats=table('mis/travel/fractions.csv')
    limits=(0,1,2,4,8,16)
    points=[r for r in costs if r['figure']=='10']
    require(len({r['point'] for r in points})==len(points)==72,'fixed total panel size')
    for r in points:
        values=[float(r['snr_'+str(x)]) for x in limits]
        require(all(lo<=hi+1.e-8 for lo,hi in zip(values,values[1:])) and
                max(values)<=float(r['free'])+1.e-8,'movement nesting')
        require(all(int(r['travel_'+str(x)])<=x*int(r['trip']) for x in limits),'round trip')
    for field,key in [('better','compare'),('certified','ceiling')]:
        counts=[]
        for x in limits:
            z=only(stats,figure=10,trips=x)
            total=sum(float(r['snr_'+str(x)])>float(r[key])+1.e-7 for r in points)
            require(total==int(z[field]),'motion ordering')
            counts.append(total)
        yield item('10','above static '+key+' (of 72)','one trip','four trips',counts[1],counts[3])

    root='mis/travel/joint/'
    comparisons=table(root+'points.csv')
    proof=table(root+'interval/summary.csv')
    require(len(proof)==21 and sum(int(t['entries'])for t in proof)==4977,'crossings')
    for f in [9,10,11]:
        data=[r for r in comparisons if r['figure']==str(f)]
        for j in [1,2,4]:
            a,b='locked_'+str(j),'joint_'+str(j)
            for col in (a,b):
                group=only(proof,figure=f,mode=col)
                count=sum(float(r[col])>float(r['comparator_upper'])+1.e-6 for r in data)
                require(count==int(group['separated']),'bound and sharp comparison',f,col)
            if j==1:
                yield item(str(f),'above stationary upper bound, one trip','fixed phases','joint design',
                    only(proof,figure=f,mode=a)['separated'],only(proof,figure=f,mode=b)['separated'])
    record=only(comparisons,figure=10,point=75)
    pair=only(table(root+'interval/joint.csv'),figure=10,point=75,mode='joint_1')
    require(pair['code']==record['code'] and pair['comparator']=='12x12-0x0-8' and
            float(pair['route_lo'])>float(pair['static_hi']),'144-cell benchmark')
    close(record['joint_1'],pair['route_lo'],'same final score')
    yield item('10','worst SNR at 12 steps','fixed phases','joint design',
               record['locked_1'],record['joint_1'])


def sensing():
    rows = table('mis/sensing-theory/phase-offset.csv')
    keys = {(z['source'],z['index'],z['law'],z['choice']) for z in rows}
    require(len(rows)==len(keys)==592,'angular certificates')
    for z in rows:
        a,b,l,h = (float(z[k]) for k in ('start_dB','achieved_dB','lower_dB','upper_dB'))
        close(b-a,z['gain_dB'],'phase gain')
        require(b>=a-1.e-8 and l-1.e-8<=b<=h+1.e-8 and 0.<=h-l<=2.001e-6,'phase interval')
    for law in ('single_PRI','archive'):
        z = only(rows,source='revised',index=0,choice='round',law=law)
        require(int(z['dBm'])==30 and int(z['azimuths'])*int(z['polar'])==9,'nine targets')
        yield item('7-16',law+' SINR (dB)','rounded design','common phase',z['start_dB'],z['achieved_dB'])

    d=only(table('mis/peaks/mesh-contrast.csv'),scope='weakest')
    for field in ('grid','dense','lower','upper'):
        a,b=float(d['initial_'+field+'_db']),float(d['final_'+field+'_db'])
        key=field+'_change_db' if field in ('grid','dense') else 'sector_change_'+field+'_db'
        if field in ('grid','dense'): close(b-a,d[key],field)
        else:
            reverse='upper' if field=='lower' else 'lower'
            close(b-float(d['initial_'+reverse+'_db']),d[key],field)
        yield item('4','peak ratio, '+field+' (dB)','continuous search','grid search',a,b)
    summary=json.loads((BASE/'mis/regenerate/independent-echo/summary.json').read_bytes())
    require(summary['matched_plots']==23,'fresh plots')
    for law,s in summary['fresh']['by_law'].items():
        require(s['starts']==s['final_passed']==6000 and
                s['uniform_passed']+s['repairs']==6000 and
                float(summary['differences'][law]['final_max_abs_db'])<1.e-8,
                'all six thousand starts')
        yield item('7-16',law+' best SINR (dB)','initial screen','full refinement',
                   s['screen_db'],s['final_db'])

    base='mis/illumination/'
    summary=table(base+'comparison.csv')
    reverse=table(base+'ceiling/opposite.csv')
    ceiling=table(base+'ceiling/ceilings.csv')
    require(len(summary)==72 and len(ceiling)==24 and len(reverse)==84,'illumination count')
    require(all(float(r['mis_lower'])>float(r['ris_upper'])and r['mis_above_all_ris']=='1'
                for r in reverse),'reverse inequality')
    require(sum(float(r['mis_upper'])<float(r['ris2_lower'])for r in ceiling)==19,'electronic advantage')
    near=table(base+'ceiling/nearby.csv')
    official=table(base+'ceiling/priced/attained.csv')
    winners=table(base+'ceiling/comparison/winners.csv')
    require(len(winners)==144 and len(official)==3,'three propagation models')
    for mode in ('planar','phase','spread'):
        initial=only(ceiling,figure=16,point=5,coefficient='archived')if mode=='planar'else only(
            near,figure=16,point=5,coefficient='archived',density=mode)
        final=only(official,model=mode)
        group=[z for z in winners if z['model']==mode]
        require(len(group)==48 and [sum(z['winner']=='MIS'and int(z['bits'])==b for z in group)
                                     for b in (1,2)]==[24,4],'strict hardware counts')
        require(float(final['mis_lower'])<float(final['mis_ceiling'])<float(final['ris2_lower'])<
                float(initial['mis_upper']),'tightened ceiling')
        yield item('16','MIS upper bound, archived gain, 6 targets, '+mode+' (linear)',
                   'geometric ceiling','interference-aware ceiling',initial['mis_upper'],final['mis_ceiling'])
    for i in ceiling:
        key=dict(scale=i['coefficient'],point=i['point'],figure=i['figure'])
        physical=only(summary,law='path',**key)
        for sign in ['normal','program']:
            t=only(summary,law=sign,**key)
            close(t['mis_after'],physical['mis_after'],'same effective phases')
            close(t['b0_after'],physical['b0_after'],'continuous invariance')
        require(float(physical['mis_after'])>=float(physical['mis_before'])-1.e-7,'paired improvement')
        require(10**(float(physical['mis_after'])/10.)<=float(i['mis_upper'])+1.e-7 and
                10**(float(physical['b2_after'])/10.)>=float(i['ris2_lower'])-1.e-7,
                'hardware enclosure')
    q=only(summary,scale='archived',law='program',figure=16,point=0)
    x=only(summary,scale='archived',law='path',figure=16,point=0)
    yield item('16','1-bit SINR at one target (dB)','program incidence','two-leg path',
               q['b1_after'],x['b1_after'])
    a=only(summary,scale='declared',law='path',figure=16,point=3)
    yield item('16','MIS at four targets (dB), single PRI','original phase pair','offset search',
               a['mis_before'],a['mis_after'])


STUDIES = {'hotspot-satcom':hotspot, 'cooperative-satcom':coop,
           'two-timescale-ma':movable, 'rotatable-isac':rotatable,
           'mis-communications':communications, 'mis-sensing':sensing}


def results(which=None):
    for paper,study in STUDIES.items():
        if which and paper!=which:
            continue
        for record in study():
            yield dict(paper=paper,**record)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paper',choices=STUDIES)
    parser.add_argument('--csv',type=Path,help='export to a new file outside replay/')
    args = parser.parse_args()
    checks = list(results(args.paper))
    previous = ''
    for r in checks:
        if r['paper']!=previous:
            previous=r['paper']
            print(previous)
        extra = '' if r['difference_se']=='' else f"  (SE {float(r['difference_se']):.6g})"
        print(f"  Fig. {r['figure']}  {r['metric']}  {r['baseline']} -> {r['comparison']}"
              f"  {r['old_value']:.8g} -> {r['new_value']:.8g}  ({r['difference']:+.7g}){extra}")
    if args.csv:
        path = args.csv.resolve()
        if path.is_relative_to(BASE.parent):
            parser.error('choose a new CSV outside replay/')
        with path.open('x', encoding='utf8', newline='') as f:
            writer = csv.DictWriter(f,fieldnames=checks[0].keys(),lineterminator='\n')
            writer.writeheader()
            writer.writerows(checks)


if __name__ == '__main__':
    main()
