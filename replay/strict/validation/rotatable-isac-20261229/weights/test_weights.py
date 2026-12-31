"""Run the independent end-state and cross-weight checks offline."""
from weighted import *
from response import figure,table


def match(x,y):
    if isinstance(x,dict):
        need(x.keys()==y.keys(),'fields')
        for k,v in x.items():match(v,y[k])
    elif isinstance(x,list):
        for a,b in zip(x,y,strict=True):match(a,b)
    elif isinstance(x,float):
        need(abs(x-y)<=1.e-7*max(1.,abs(x)),'numeric discrepancy')
    else:need(x==y,'discrete record')


def run():
    if not __debug__:raise RuntimeError('run checks with assertions enabled')
    data=read(HERE/'summary.json')
    # Verify directional differences against their own stored controls.
    # The extremal probe index can move under a change in math libraries.
    for j in range(37):
        actual=witness(saved(j),j)
        ref=data['points'][j]['derivatives']
        for a,b in zip(actual,ref,strict=True):
            need(a['max_error']<=max(1.e-6,5.*b['max_error'])and
                 b['max_error']>=0 and 0<=b['worst']<100,'finite differences')
    fresh=rebuild(check_directions=False)
    match(fresh,data)
    from physical_inputs import verify
    verify(HERE)
    from competition import compare
    rows=[saved(j)for j in range(37)]
    from direction_check import selected
    match(selected(rows,data['points']),read(HERE/'precision.json'))
    robust=compare(rows)
    match(robust,read(HERE/'interior.json'))
    for lane,row in robust.items():
        need(row['stopped']==data['total'][lane]['full'] and 0<row['min_power_factor']<=1.
             and sum(row['counts'])==row['beaten'],'constrained alternatives')
    proof=read(HERE/'inputs.json')
    need(proof['cases']==3700 and proof['weights']==WEIGHTS and proof['blocked']==56 and
         max(proof[k]for k in ('initial_error','objective_error','direct_solve_error','scaled_complementarity'))<1.e-7,
         'input controls')
    need((HERE/'weights.csv').read_text(encoding='utf8')==table(data),'CSV')
    need((HERE/'results.svg').read_text(encoding='utf8')==figure(data),'plot')
    t=saved(0)[0]
    for key in ('utility','rate','nmse','iota'):
        broken={**t,'python':dict(t['python'])}
        broken['python'][key]+=1.
        try:audit(broken,WEIGHTS[0])
        except (AssertionError,ValueError,RuntimeError):continue
        raise AssertionError(key)
    for l,a in data['total'].items():print(l,a['full'],a['full_slots'],a['support']['worse'])
    print('ISAC',len(data['points']),'weights checked')


if __name__=='__main__':run()
