"""Replay local escapes, keeping the original thresholds."""
from inspect_angles import (BASE,states,key,np,need,near,TOL,CHANGE,diagnostics,load,math,
                            pivots,local,budget,Counter,csv_text,read,write,argparse,Path)
from escape import PASSES,TIE
from retune import accurate
from review_reception import NAMES,rays,COLUMNS


def assess_cases(records):
    cases = []
    contacts = []
    for j,(earlier,b) in enumerate(zip(states(),records,strict=True),1):
        a,x,s,before,_ = earlier
        need(key(a)==key(b) and a['source']==b['source'],'unchanged channel')
        _,t = load(b)
        after = diagnostics(x,t)
        prior = max(pivots(x,s,before)[1].values())
        probes = pivots(x,t,after)[1]
        best = max(probes.values())
        initial = before['utility']
        gain = after['utility']-initial
        path = b['path']
        final = path[-1]
        need(1<=len(path)<=PASSES and all(p['gain']>=-TIE for p in path),'progress')
        near(gain,math.fsum(p['gain'] for p in path),1.e-10)
        near(final['probe'],best)
        near(final['side'],after['side'])
        if b['state'] != a['state'] and gain<=TIE:
            high = float(accurate(x,t)-accurate(x,s))
            need(high>0.,'high-precision sign')
        else:
            high = ''
        clear = after['side']<=TOL and best<=CHANGE
        reason = 'clear' if clear else 'stalled' if final['chosen']=='incoming' else 'limit'
        need(reason!='limit' or len(path)==PASSES,'round rule')
        check,_ = budget(x,t,local(x,0,*t))
        entry = dict(id=b['id'],seed=b['seed'],exponent=x.b,weight=x.rho,reason=reason,
                     passes=len(path),before=initial,gain=gain,precise_tie=high,
                     rate_change=after['rate']-before['rate'],nmse_change=after['nmse']-before['nmse'],
                     before_side=before['side'],before_probe=prior,
                     **{k:after[k] for k in COLUMNS},**probes,**check,**b['work'])
        near(entry['rate_change']-x.rho*entry['nmse_change'],gain,1.e-9)
        cases.append(entry)
        contacts.extend(rays(j,b,x,t[2]))
    need(len(cases)==63,'scope')
    report = dict(cases=len(cases),exit=dict(Counter(v['reason'] for v in cases)),
                  gain_above_1em7=sum(v['gain']>1.e-7 for v in cases),
                  initial_positive_probes=sum(v['before_probe']>CHANGE for v in cases),
                  final_positive_probes=sum(max(v['tick'],v['micro'])>CHANGE for v in cases),
                  touches=len(contacts),maximum_gain=max(v['gain'] for v in cases),
                  work={k:sum(v[k] for v in cases) for k in records[0]['work']})
    return {'cases.csv':csv_text(cases),'contacts.csv':csv_text(contacts,NAMES),'review.json':report}


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--new',type=Path,help='directory containing new states.json')
    args = p.parse_args()
    root = args.new or BASE
    result = assess_cases(read(root/'states.json'))
    for name,output in result.items():
        target = root/name
        if args.new:
            if name.endswith('.json'):
                write(target,output)
            else:
                with target.open('xb') as f:
                    f.write(output.encode('utf8'))
        else:
            need(output==(read(target) if name.endswith('.json') else target.read_text('utf8')),name)
    print(result['review.json'])
