"""Re-evaluate both continuation budgets and summarize all paired channels."""
import argparse
import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from branch_checks import (HERE, BRIDGE, SPANS, CASES, CHALLENGES, Case, NAMES, need, one,
    stats, table, control, minus, average, TOL, EPS, FLOOR, WEAK)
from continue_bridge import (INPUTS, EXPENSE, restore, section, unpack, file_name, prices)
from decimal_check import utility
from box_contact import poses, CHECKS
from intervene import TIE

BANDS = ('cold','restart')
STEPS = ('original','matched','extra')


def contact(c,x,e,contacts):
    """Audit a final mechanical contact and price it in the extra budget."""
    before = e['rescue']
    e['before_contact'] = before
    e['face_gain'] = '0'
    if before['passed']:
        return
    k = (c.number,e['family'],e['draw'])
    item = contacts.pop(k)
    w,p,r = old = unpack(before)
    result = item['retained']
    u,q,t = new = unpack(result)
    need(np.array_equal(w,u) and np.array_equal(p,q),'angle-only face update')
    need(0<=item['ties']<=CHECKS and item['ties']<=item['admissible']<=item['examined'],
         'contact budget')
    if item['accepted']:
        need(any(np.array_equal(t,s) for s in poses(x,r)),'mechanical contact menu')
        a,A = utility(x,old)
        b,B = utility(x,new)
        need(A>FLOOR and B>FLOOR and b>a and
             abs(float(b-a)-float(item['decimal_gain']))<1.e-19,'decimal face improvement')
    else:
        need(np.array_equal(t,r),'retained coordinates')
    e['rescue'] = result
    e['last_price'] = item['price']
    e['face_gain'] = item['decimal_gain']
    e['route'] += '/contact' if item['accepted'] else '/hold'
    e['extra']['examined'] += item['examined']
    e['extra']['rejected'] += item['examined']-item['admissible']
    e['extra']['ties'] += item['ties']


def consistent(x,event,first):
    """Check the pricing trial and robustly ordered near ties from stored controls."""
    second = unpack(event['matched'])
    last = unpack(event['rescue'])
    for state,key in ((first,'first_price'),(last,'last_price')):
        q = prices(x,state)
        for k,v in q.items():
            need(abs(v-event[key][k])<=1.e-7*(1.+abs(v)),'linearized diagnostic')
    for old,state,keys in ((first,second,('initial','matched')),
                           (second,last,('matched','rescue'))):
        if all(np.array_equal(a,b) for a,b in zip(old,state,strict=True)):
            continue
        gap = event[keys[1]]['utility']-event[keys[0]]['utility']
        if abs(gap)<=TIE:
            a,_ = utility(x,old)
            b,h = utility(x,state)
            need(b>a and h>FLOOR,'normalized positive tie difference')


def flag(e):
    return ('both' if e['side']>TOL else 'step') if max(e['small'],e['large'])>EPS else (
            'side' if e['side']>TOL else 'pass')


def detail(e):
    r = dict(id=e['id'],family=e['family'],draw=e['draw'],used=e['used'],
             first=flag(e['initial']),chosen=e['chosen'],second=flag(e['matched']),
             route=e['route'] or 'skip',last=flag(e['rescue']),
             before_contact=flag(e['before_contact']),face_gain=e['face_gain'])
    for name in ('initial','matched','rescue'):
        for key in ('utility','rate','nmse','overlap','side','small','large','visible'):
            r[name+'_'+key] = e[name][key]
    for t in ('first_limit','extra'):
        for k in EXPENSE:
            r[t+'_'+k] = e[t][k]
    for t in ('first_price','last_price'):
        for k in ('without','with_floor','price','charge'):
            r[t+'_'+k] = e[t][k]
    return r


def diagnostics(c,band,raw,after,extra):
    for j in range(100):
        edge = dict(id=c.number,family=band,draw=j+1,selected=int(not raw['passed'][j]))
        native = edge.copy()
        for tag,q in zip(STEPS,(raw,after,extra),strict=True):
            for key in ('ordinary','side','small','large','overlap','minimum','visible','passed'):
                value = q[key][j]
                edge[tag+'_'+key] = int(value) if key=='passed' else value
            if tag!='original':
                for k in ('rate','nmse','utility'):
                    native[tag+'_'+k] = q[k][j]
        yield edge,native


def weak_cases(x,c,i,state,events,stages):
    """Retest every weak target, including zero-change commands, at 36 digits."""
    by_draw = {e['draw']:e for e in events}
    for j in np.flatnonzero(np.minimum.reduce([a['overlap'] for a in stages])<WEAK):
        model = x.subset(np.array([j]))
        raw = one(state,j)
        e = by_draw.get(j+1)
        controls_ = (raw,raw,raw) if e is None else (raw,unpack(e['matched']),unpack(e['rescue']))
        for label,values,cmd in zip(STEPS,stages,controls_,strict=True):
            high,energy = utility(model,cmd)
            gap = float(high)-values['utility'][j]
            base = values['overlap'][j]
            need(abs(gap)<1.e-7 and base>FLOOR and energy>0.,'normalized weak target')
            yield dict(id=c.number,family=BANDS[i],draw=j+1,stage=label,
                overlap=base,normalized_decimal=str(energy),relative_gap=float(energy)/base-1.,
                decimal_above_floor=int(energy>FLOOR),utility_gap=gap,
                forward_ratio=values['inv'][j],visible=values['visible'][j])


def grouped(c,band,stage,q,old):
    row = dict(id=c.number,family=BANDS[band],stage=stage,b=c.b,scheme=c.scheme,
               sign=c.sign,mirror=int(c.mirror),draws=len(q['rate']))
    for k in ('utility','rate','nmse'):
        row[k] = np.mean(q[k])
        row[k+'_se'] = np.std(q[k],ddof=1)/10.
    record = stats(c.b,c.scheme,'change',stage,minus(q,old))
    row.update(gain=record['mean'],gain_se=record['se'],improved=record['up'],
               reduced=record['down'],largest=np.max(q['utility']-old['utility']),
               ordinary=sum(q['ordinary']<=TOL),side=sum(q['side']<=TOL),
               small=sum(q['small']>EPS),large=sum(q['large']>EPS),passed=sum(q['passed']),
               max_side=max(q['side']),max_gain=max(q['gain']),low_overlap=sum(q['overlap']<WEAK),
               min_overlap=min(q['overlap']),min_clearance=min(q['minimum']))
    return row


def compare(sets):
    paired,rotation = [],[]
    for (family,stage),data in sets.items():
        for b in (2,0):
            def append(where,what,scheme,comparison,change):
                v = stats(b,scheme,comparison,what,change)
                where.append(dict(family=family,stage=stage,**v))
            def lookup(name,sign,turned=False):
                return control(data,b,name,sign,turned).m
            for name in NAMES[:4]:
                main = minus(lookup(name,'T'),lookup(name,'H'))
                mirror = minus(lookup(name,'T',True),lookup(name,'H',True))
                paired_mean = average(main,mirror)
                if name.endswith('Fix'):
                    need(np.max(abs(paired_mean['utility']))==0.,'horizontal mirror')
                append(paired,'ordinary',name,'H-T',main)
                append(paired,'antithetic',name,'H-T',paired_mean)
                if family=='cold':
                    append(paired,'ordinary',name,'H-C',minus(lookup(name,'C'),lookup(name,'H')))
            for bs in ('Rot','Fix'):
                for sign in ('HTC' if family=='cold' else 'HT'):
                    gain = minus(lookup(bs+'+Rot',sign),lookup(bs+'+Fix',sign))
                    append(rotation,'rotated-minus-fixed',bs,sign,gain)
    return paired,rotation


def totals(cases,selected):
    out = []
    for band,family in enumerate(BANDS):
        subset = [e for e in selected if e['family']==band]
        for j,stage in enumerate(STEPS):
            use = [r for r in cases if r['family']==family and r['stage']==stage]
            def total(k):
                return int(sum(r[k] for r in use))
            ledgers = ('first_limit','extra')[:j]
            row = dict(family=family,stage=stage,cases=len(use),draws=total('draws'),
                       passed=total('passed'),misses=total('draws')-total('passed'),
                       ordinary=total('ordinary'),small=total('small'),large=total('large'),
                       side=total('side'),improved=total('improved'),reduced=total('reduced'),
                       largest_gain=max(t['largest'] for t in use),
                       max_probe=max(t['max_gain'] for t in use),
                       max_side=max(t['max_side'] for t in use))
            for key in EXPENSE:
                row[key] = sum(e[t][key] for e in subset for t in ledgers)
            out.append(row)
    return out


def assemble(root,records):
    output,sets = {},{}
    tail = json.loads((records/'contacts.json').read_bytes())
    contacts = {(r['id'],r['family'],r['draw']):r for r in tail}
    need(len(contacts)==len(tail),'unique box trials')
    summary,selected,changes,native,weak = [],[],[],[],[]
    for span in SPANS:
        sparse = json.loads((records/file_name(span)).read_bytes())
        selected.extend(sparse)
        batch = []
        pos = 0
        for c,i,x,state,old,t in section(root,span):
            size = int((~old['passed']).sum())
            items = sparse[pos:pos+size]
            pos += size
            for entry in items:
                contact(c,x.subset(np.array([entry['draw']-1])),entry,contacts)
            q,f = restore(c,i,x,state,old,t,items)
            weak.extend(weak_cases(x,c,i,state,items,(old,q,f)))
            for e in items:
                j = e['draw']-1
                consistent(x.subset(np.array([j])),e,one(state,j))
                changes.append(detail(e))
            for a,k in diagnostics(c,i,old,q,f):
                batch.append(a)
                native.append(k)
            for label,row in zip(STEPS,(old,q,f),strict=True):
                summary.append(grouped(c,i,label,row,old))
                sets.setdefault((BANDS[i],label),{})[c] = SimpleNamespace(m=row)
        need(pos==len(sparse),'extra or missing corrections')
        output['diagnostics-%02d-%02d.csv'%span] = table(batch)
    need(not contacts and len(native)==6000 and len(summary)==180,'complete population')
    if weak:
        output['weak.csv'] = table(weak)
    paired,rotation = compare(sets)
    report = totals(summary,selected)
    output.update({'registered.csv':table(native),'selected.csv':table(changes),
                   'cases.csv':table(summary),'paired.csv':table(paired),
                   'rotation.csv':table(rotation),'budget.csv':table(report)})
    counts = {r['family']+'_'+r['stage']:r['misses'] for r in report}
    return output,dict(cases=60,draws=len(native),flagged=len(selected),misses=counts,
                       weak_records=len(weak),below=sum(1-r['decimal_above_floor'] for r in weak))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root',type=Path,default=BRIDGE,help='folder with states and restart')
    cli.add_argument('--records',type=Path,default=HERE,help='sparse continuation commands')
    cli.add_argument('--out',type=Path,help='new output location, compare here if absent')
    args = cli.parse_args()
    products,report = assemble(args.root,args.records)
    if args.out:
        args.out.mkdir(parents=True,exist_ok=True)
    for file,s in products.items():
        if args.out:
            with (args.out/file).open('xb') as fp:
                fp.write(s.encode('utf8'))
        else:
            old = csv.reader((HERE/file).read_text(encoding='utf8').splitlines())
            for a,b in zip(old,csv.reader(s.splitlines()),strict=True):
                for p,q in zip(a,b,strict=True):
                    if p!=q:
                        need(np.isclose(float(p),float(q),rtol=2.e-7,atol=2.e-8),'table '+file)
    print(report)


if __name__=='__main__':
    main()
