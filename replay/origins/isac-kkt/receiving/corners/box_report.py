"""Recheck all controls from the targeted near-wall step."""
from inspect_angles import (BASE,read,load,diagnostics,near,need,TOL,CHANGE,
                            key,local,budget,pivots,csv_text,write,Path,argparse)
from active_box import unresolved,STEPS
from review_reception import rays,NAMES,COLUMNS
from retune import TIE,accurate


def products(src=BASE):
    output = []
    contacts = []
    for j,(a,b) in enumerate(zip(unresolved(src),read(src/'box.json'),strict=True),1):
        need(key(a)==key(b) and a['source']==b['source'],'matching physical channel')
        x,s = load(a)
        _,t = load(b)
        start = diagnostics(x,s)
        d = diagnostics(x,t)
        old = max(pivots(x,s,start)[1].values())
        new = pivots(x,t,d)[1]
        gain = d['utility']-start['utility']
        path = b['path']
        near(start['side'],a['path'][-1]['side'])
        near(old,a['path'][-1]['probe'])
        near(d['side'],path[-1]['side'])
        near(max(new.values()),path[-1]['probe'])
        need(1<=len(path)<=STEPS and gain>=-TIE,'feasible improvement')
        precise = float(accurate(x,t)-accurate(x,s))
        near(gain,precise,1.e-8)
        need(precise>=0.,'negative full-precision comparison')
        if gain<=TIE and a['state']!=b['state']:
            need(precise>0.,'strict sign for ties')
        test,_ = budget(x,t,local(x,0,*t))
        clear = d['side']<=TOL and max(new.values())<=CHANGE
        entry = dict(id=b['id'],seed=b['seed'],exponent=x.b,weight=x.rho,passes=len(path),
                     before=start['utility'],gain=gain,precise_gain=precise,
                     before_side=start['side'],before_probe=old,clear=int(clear),
                     limit_gap=min((x.limits-abs(s[2]))[x.limits>0.]),after_gap=min(
                        (x.limits-abs(t[2]))[x.limits>0.]),
                     **{k:d[k] for k in COLUMNS},**new,**test,**b['work'])
        output.append(entry)
        contacts.extend(rays(j,b,x,t[2]))
    need(len(output)==14,'scope')
    summary = dict(rows=len(output),clear=sum(r['clear'] for r in output),
                   changed=sum(r['gain']>1.e-7 for r in output),
                   probes=sum(max(r['micro'],r['tick'])>CHANGE for r in output),
                   largest_residual=max(r['side'] for r in output),
                   largest_gain=max(r['gain'] for r in output),
                   largest_roundoff=max(abs(r['precise_gain']-r['gain']) for r in output))
    return {'resolved.csv':csv_text(output),'box-contacts.csv':csv_text(contacts,NAMES),
            'resolution.json':summary}


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--new',type=Path)
    args = cli.parse_args()
    root = args.new or BASE
    files = products(root)
    for k,data in files.items():
        p=root/k
        if args.new:
            if k.endswith('.json'):
                write(p,data)
            else:
                with p.open('xb')as f:
                    f.write(data.encode('utf8'))
        else:
            need(data==(read(p) if k.endswith('.json')else p.read_text('utf8')),k)
    print(files['resolution.json'])
