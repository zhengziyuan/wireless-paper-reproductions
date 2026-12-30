"""Version-specific optical and echo checks, independent of image styling."""
from pathlib import Path
import math
import sys
import numpy as np
from coordinates import SOURCE,FINGERPRINT,require
from scenes import mappings,additional,envelopes

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
SELECT=ROOT.parent/'mis-sensing-fig3-20261229'
if (ROOT/'analytic.py').is_file():
    sys.path[:0]=[str(ROOT),str(SELECT)]
from analytic import cap,nearest,schedule,power,grid,rates,read
from measure import evaluate,patterns,TARGET_EL,TARGET_AZ

READ=.005
COORD=.001


def db(v):
    return 10*math.log10(v)


def difference(a,b):
    a,b=map(np.asarray,(a,b))
    require(a.shape==b.shape,'dimensions')
    d=float(np.max(abs(a-b)/(1+abs(b))))
    require(d<2.e-10,'native agreement')
    return d


def native_inputs(refs,settings,extra,records):
    require(additional(refs,settings)==extra and records['count']==len(records['records'])==len(extra),'native count')
    result={}
    for j,(p,r)in enumerate(zip(extra,records['records'],strict=True)):
        require(r['index']==j and p['key'] not in result,'native order')
        choices=[int(i)for i in r['choices']]
        require(choices==r['choices'],'integer shifts')
        nearest(p,choices)
        g,s=rates(p)
        tx=s[np.arange(len(choices)),choices]
        e=max(difference(g[:,choices],r['gain']),difference(tx,r['target']),difference(min(tx),r['minimum']))
        result[p['key']]=dict(choices=choices,minimum=r['minimum'],error=e)
    return result


def bound(p):
    """Coherent power and, when K>U, a shared-pattern interference bound."""
    M=p['ms1'][0];N=p['ms2'][0]
    u=(M-N+1)**2
    k=p['Kphi']*p['Ktheta']
    r=math.ceil(k/u)
    power_db=cap(M,p['power_dbm'])
    reuse=-db(r-1)if r>1 else None
    return dict(shifts=u,targets=k,shared=r,power_db=power_db,interference_db=reuse,
                combined_db=-db(10**(-power_db/10)+(r-1)))

def checks(refs,settings,old,extra,records):
    tab,points=mappings(refs,settings)
    controls=native_inputs(refs,settings,extra,records)
    rows=[]
    for r in tab:
        p=points[r['key']]
        z=dict(**r,bound=bound(p))
        f=r['figure']
        z['above']=r['reading']-COORD>z['bound']['combined_db']
        if f in (5,7,11):
            prior=r['prior']
            if prior is None:
                a=schedule(p)
                b=controls[r['key']]['choices']
                _,s=rates(p)
                py=float(min(s[np.arange(len(a)),a]))
                mt=controls[r['key']]['minimum']
            else:
                require(p==settings['points'][prior],'prior key')
                q=old['jobs'][prior]
                left,right=q['units']
                a=left['choices']
                b=right['choices']
                py=left['minimum']
                mt=right['minimum']
                _,s=rates(p)
                difference(s[np.arange(len(a)),a],left['target'])
                difference(s[np.arange(len(b)),b],right['target'])
                difference(min(left['target']),py)
                difference(min(right['target']),mt)
            ties=nearest(p,a)
            require(ties==nearest(p,b),'nearest choices')
            z['closed']=dict(python=db(py),matlab=db(mt),different=a!=b,ties=ties,
                    python_signed=db(py)-r['reading'],matlab_signed=db(mt)-r['reading'])
            require(max(z['closed'][k] for k in ('python','matlab'))<z['bound']['combined_db']+1.e-8,'coherent sanity')
        rows.append(z)
    envelope=envelopes(refs)
    require(max(abs(v['error']) for v in envelope)<COORD,'lower envelope control')
    return points,rows,envelope,max(z['error']for z in controls.values())


def annotation_bounds(ann):
    # Gain in dB is the normalized one-way power. Treat every printed value
    # as a rounded reading. The raising and lowering below give the source
    # the most favorable simultaneous endpoints of the rounding intervals.
    upper=db(10**(-73.88/10)*400**4)
    q=[]
    for i,row in enumerate(ann['gain']):
        require(len(row)==9 and all(-90<g<=0 for g in row),'gain range')
        target=min(0,row[i]+READ)
        others=sum(10**((v-READ)/5) for j,v in enumerate(row)if j!=i)
        limit=2*target-db(10**(-upper/10)+others)
        without_noise=2*target-db(others)
        minimum=ann['sinr'][i]-READ
        q.append(dict(coherent_peak=upper,coherent=limit,interference=without_noise,
                      above=minimum>limit,above_interference=minimum>without_noise,margin=minimum-limit))
    require(len(q)==len(ann['sinr'])==9,'beam count')
    return q


def panel(reading,power_ratio,sinr):
    gx=10*np.log10(power_ratio)
    sx=10*np.log10(sinr)
    require(np.isfinite(gx).all()and gx.shape==(9,9) and gx.max()<1e-8,'normalized power')
    require(np.isfinite(sx).all()and sx.shape==(9,),'panel')
    dg=gx-np.asarray(reading['gain'])
    ds=sx-np.asarray(reading['sinr'])
    # Round the recomputed values well below the resolution of the labels.
    return dict(gain=np.round(gx,8).tolist(),sinr=np.round(sx,8).tolist(),
                max_gain=round(float(abs(dg).max()),8),max_sinr=round(float(abs(ds).max()),8),
                gain_matches=int(np.count_nonzero(abs(dg)<=READ)),sinr_matches=int(np.count_nonzero(abs(ds)<=READ)))


def beam_checks(refs,settings,old,saved):
    source=refs['annotations']
    q=settings['points'][0]
    require(grid(q).tolist()==[[x,y]for y in (30.,50.,70.)for x in (0.,45.,90.)],'angular order')
    choices=old['jobs'][0]['units'][0]['choices']
    require(choices==old['jobs'][0]['units'][1]['choices'],'same closed design')
    p=power(q,grid(q),choices)
    peak=old['hemisphere']['peaks']
    norm=np.diag(p)/np.asarray([t['target_gain']for t in peak])
    filled=(p/norm).T
    require(np.all(np.asarray([t['target_deg']for t in peak])==grid(q)),'hemisphere indices')
    c=panel(source['2'],filled,old['jobs'][0]['units'][0]['target'])
    results={}
    for key in ('851','3072'):
        z=saved['states'][key]
        info=evaluate(z)
        gain,sinr=patterns(z,info)
        targets=gain[:,TARGET_EL.astype(int),TARGET_AZ.astype(int)+180]
        results[key]=panel(source['3'],targets,info['by_target'])
        results[key].update(language=z['language'],passes=z['combined'])
    return dict(closed=c,selected=results,
                intervals={k:annotation_bounds(v)for k,v in source.items()})


def findings(refs,settings,old,saved,extra,records):
    require(refs['source']==SOURCE and refs['digest']==FINGERPRINT,'version identity')
    c=settings['physics']
    require(c['reference_echo_db']==-73.88 and c['reference_echo_unit']=='inverse_watt' and
            c['reference_echo_noise_domain']=='raw_per_PRI' and c['effective_reference_gain_factor']==1,'units')
    points,rows,controls,worst=checks(refs,settings,old,extra,records)
    beams=beam_checks(refs,settings,old,saved)
    groups={}
    for f in range(4,12):
        sub=[q for q in rows if q['figure']==f]
        g=dict(n=len(sub),above=sum(q['above']for q in sub),
               matched_designs=sum(q['same_point']is not None for q in sub))
        if 'closed'in sub[0]:
            for lang in ('python','matlab'):
                diffs=[abs(q['closed'][lang+'_signed'])for q in sub]
                g[lang]=dict(within=sum(v<=COORD for v in diffs),maximum=max(diffs))
            g['ties']=sum(bool(q['closed']['ties'])for q in sub)
            g['different_choices']=sum(q['closed']['different']for q in sub)
        groups[str(f)]=g
    return dict(beams=beams,settings=points,rows=rows,summary=groups,lower_envelopes=controls,
                max_additional_error=worst)


def load():
    return tuple(map(read,[HERE/'v1.json',ROOT/'settings.json',ROOT/'verification.json',
                           SELECT/'selections.json',HERE/'additional.json',HERE/'native.json']))


def check_numbers(actual,expected):
    if isinstance(expected,dict):
        require(isinstance(actual,dict)and actual.keys()==expected.keys(),'result keys')
        for k,v in expected.items():check_numbers(actual[k],v)
    elif isinstance(expected,list):
        require(isinstance(actual,list)and len(actual)==len(expected),'list length')
        for a,b in zip(actual,expected,strict=True):check_numbers(a,b)
    elif type(expected)is float:
        require(type(actual)in (float,int)and abs(actual-expected)<1.1e-8,'numerical readback')
    else:
        require(actual==expected and type(actual)is type(expected),'exact field')


if __name__=='__main__':
    q=findings(*load())
    check_numbers(q,read(HERE/'check.json'))
    print('Preprint panels, label count and readings above the conditional upper bound')
    for k,v in q['summary'].items():
        print(k,v['n'],v['above'])

