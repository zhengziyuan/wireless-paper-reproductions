"""Post-computation comparisons for the full communication run.

Run after optimization and figure generation, in a separate process.
"""
import argparse
import hashlib
import json
from pathlib import Path

BASE=Path(__file__).resolve().parent
SRC=BASE.parent
SIZES={'fixed':127,'users':75,'splits':72,'map':585}


def content(path):
    return json.loads(path.read_bytes())


def require(ok,what):
    if not ok:
        raise ValueError(what)


def digest(item):
    body=json.dumps(item,sort_keys=True,separators=(',',':'),allow_nan=False)
    return hashlib.sha256(body.encode()).hexdigest()


def group(path,key):
    rows={}
    for file in sorted(path.glob(key+'-*.json')):
        block=content(file)
        require(not rows.keys()&block.keys(),file.name)
        rows.update(block)
    return rows


def continued(root,name):
    return [v for f in sorted((root/name).glob('comm-*.json'))for v in content(f)]


def compare(a,b,count,tag):
    require(len(a)==count and a==b,tag)
    return dict(rows=count,identical=True,sha256=digest(b))


def check(bank,figured,passing,additional):
    for p in (bank,figured,additional):
        require(p.resolve()!=SRC.resolve(),'provide a newly solved bank')
    plan=content(bank/'plan.json')
    require(not plan['patterns_only'] and plan['starts']==6000,'full plan')
    table={}
    for lang,new,path in [('python',bank,'communications'),
                          ('matlab',figured,'independent/states')]:
        for name,n in SIZES.items():
            tag=lang+'-'+name
            earlier=group(SRC/path,name)
            fresh=group(new/path,name)
            require(set(plan['keys'][name])==fresh.keys(),'problem labels')
            require(all(v['screening']['count']==6000 for v in fresh.values()),'start budget')
            table[tag]=compare(fresh,earlier,n,tag)
    table['python-extra']=compare(group(additional/'communications','extra'),
                                    group(SRC/'communications','extra'),71,'external grid')
    table['python-continuation']=compare(
        continued(figured,'continued')+content(additional/'continued/extra.json'),
        continued(SRC,'continued'),48,'continuations')
    table['python-curvature']=compare(continued(figured,'curvature'),
                                      continued(SRC,'curvature'),1,'curvature')
    path='independent/metric/cases.json'
    follow=content(figured/path)
    keep={v['code']:v for v in content(passing)}
    require(len(follow)==30 and len(keep)==8 and not follow.keys()&keep.keys(),
            'native follow-up groups')
    table['matlab-curvature']=compare({**follow,**keep},content(SRC/path),38,'native checks')
    for path,n in (('independent/fixed-bounds.json',127),('diagonal-prices.json',127),
                   ('two-rays.json',14)):
        table[path]=compare(content(figured/path),content(SRC/path),n,path)
    plots={}
    for reference in sorted((SRC/'figures').glob('comm-*')):
        body=(figured/'figures'/reference.name).read_bytes()
        require(body==reference.read_bytes(),reference.name)
        plots[reference.name]=hashlib.sha256(body).hexdigest()
    require(len(plots)==12,'six chart pairs')
    return dict(layouts_per_solver=sum(SIZES.values()),starts_per_layout=plan['starts'],
                comparisons=table,identical_bytes=plots)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('link_run',type=Path)
    cli.add_argument('additional',type=Path)
    cli.add_argument('passing',type=Path)
    cli.add_argument('--save',type=Path)
    args=cli.parse_args()
    report=check(args.link_run,args.link_run,args.passing,args.additional)
    baseline=content(BASE/'link-checks.json')
    if args.save:
        with args.save.open('x',encoding='utf8')as f:
            json.dump(report,f,indent=2,allow_nan=False)
    require(report==baseline,'post-comparison record')
    print('Reproduced 859 Python and 859 MATLAB designs, extra controls and 12 figure products.')

