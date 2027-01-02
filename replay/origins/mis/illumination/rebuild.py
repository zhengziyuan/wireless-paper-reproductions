"""Independent cold run for Figs. 15–16. See README.md for the two commands.

The solve step synthesizes the twelve settings and has no numerical file
inputs. It writes all solutions in a new folder. The report step may
then open the earlier MIS incumbents for the before/after columns.
"""
from pathlib import Path
from signed_paths import HERE,ROOT,dump,read,need,generate,indexed,slots,SIGNS,GAINS
from projected import design,blocks
from offset_search import run,models,RUNS
from mobile_finish import solve,originals,score,coherent
import final_lists
import sphere_lists
import two_legs


def setup(folder):
    # Keep the identifiers from the larger sweep. Unused entries are null.
    points=[None]*92
    where=[]
    for f in (15,16):
        for j in range(6):
            number=3+4*j if f==15 else 86+j
            where.append([f,j,number])
            a,b=((2,2)if f==15 else (j+1,1))
            power=15+3*j if f==15 else 30
            points[number]=dict(ms1=[10,10],ms2=[8,8],Kphi=a,Ktheta=b,power_dbm=power)
    folder.mkdir(parents=True)
    dump(folder/'settings.json',dict(points=points,lookup=where))
    return folder


def electronic(home,cfg):
    stage=home/'electronic'
    generate(stage,cfg)
    first=design(stage,cfg)
    out=home/'search'
    out.mkdir()
    for file,data in blocks(first):dump(out/file,data)
    dump(home/'last.json',final_lists.solve(first))


def movement(home,cfg):
    seeds=home/'seeds'
    seeds.mkdir()
    out=home/'polish'
    out.mkdir()
    for j in range(7):
        dump(seeds/('seed-%d.json'%j),run(j,cfg))
        packet=solve(j,seeds,cfg,power=None)
        dump(out/('group-%d.json'%j),packet)
        print(j,[t['chosen']['metrics']['worst']for t in packet['results']],flush=True)


def distances(home,cfg):
    two_legs.generate(home/'distances',home,cfg,base=home/'electronic')
    dump(home/'sphere-last.json',sphere_lists.solve(home,cfg))



def optimize(home,stage='all'):
    cfg=home/'configuration'
    if stage in ('all','electronic'):
        home.mkdir(parents=True)
        setup(cfg)
        electronic(home,cfg)
    if stage in ('all','movement'):movement(home,cfg)
    if stage in ('all','distances'):distances(home,cfg)


def attach(home,prior,dest):
    """Construct the comparison layer after completing all optimizations."""
    earlier=originals(prior)
    cfg=home/'configuration'
    dest.mkdir(parents=True)
    for j in range(7):
        key='group-%d.json'%j
        data=read(home/'polish'/key)
        settings=models(j,cfg)
        for r in data['results']:
            v=settings[r['point'],r['name']]
            label=next(n for n in RUNS if RUNS[n]==r['name'])
            reference=earlier[r['index']]
            need(reference['scene']==v.scene,'identical geometry')
            old=score(v,coherent(reference['designs'][label]))
            first=r['first']
            need(old<=first['metrics']['worst']+1.e-7 and
                 old<=max(t['final']for t in first['attempts'])+1.e-7,
                 'an earlier control wins for this numerical configuration')
            need(first['old'] is None and r['chosen']['old'] is None,'unseeded search')
            first['old']=old
            first['attempts'].insert(0,dict(source='previous',final=old))
            first['pick']+=1
            r['chosen']['old']=old
        dump(dest/key,data)


def report(home,out,power=ROOT/'power',full=False):
    from echo_tables import build
    from illumination_plots import render
    out.mkdir(parents=True)
    cfg=home/'configuration'
    attach(home,power,out/'paired')
    tables=build(home,cfg,power=power,solutions=out/'paired',base=home/'electronic',full=full)
    images=render(tables=tables)
    for k,value in {**tables,**images}.items():
        with (out/k).open('x',encoding='utf8',newline='\n')as f:
            f.write(value)
    return len(tables),len(images)



def match(home,out,reference=HERE):
    """Exact reference-environment check. Does not modify either run."""
    count=0
    for gain in GAINS:
        for sign in SIGNS:
            fresh=slots(home/'electronic',sign,gain)
            if reference==HERE:
                old=slots(None,sign,gain)
            elif sign==-1:
                old=[read(reference/'stops'/(gain+'-%02d.json'%i))for i in range(12)]
            else:
                tag='ris-'if gain=='archived'else'pulse-'
                kind='normal'if sign==0 else'records'
                old=read(reference.parent/(tag+kind+'.json'))
            need(fresh==old,'per-target controls')
            count+=len(fresh)
    for directory,key,numbers in [('search','part-%03d.json',range(0,540,30)),
                                ('seeds','seed-%d.json',range(7)),
                                ('polish','group-%d.json',range(7)),
                                ('distances','field-%02d.json',range(48))]:
        d=out/'paired'if directory=='polish'else home/directory
        for n in numbers:
            file=key%n
            need(read(d/file)==read(reference/directory/file),file)
            count+=1
    for name in ('last.json','sphere-last.json'):
        need(read(home/name)==read(reference/name),name)
        count+=1
    files=[]
    for ext in ('csv','svg'):
        for path in sorted(out.glob('*.'+ext)):
            need(path.read_bytes()==(reference/path.name).read_bytes(),path.name)
            files.append(path.name)
    need(count==154 and len(files)==12,'complete evidence')
    return count,files


def main():
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='action',required=True)
    solve_cli=sub.add_parser('solve')
    solve_cli.add_argument('home',type=Path)
    solve_cli.add_argument('--stage',choices=('all','electronic','movement','distances'),default='all')
    publish=sub.add_parser('report')
    publish.add_argument('home',type=Path)
    publish.add_argument('output',type=Path)
    publish.add_argument('--power',type=Path,default=ROOT/'power')
    publish.add_argument('--full',action='store_true')
    publish.add_argument('--check',action='store_true')
    opt=cli.parse_args()
    if opt.action=='solve':
        optimize(opt.home,opt.stage)
    else:
        print(report(opt.home,opt.output,opt.power,opt.full))
        if opt.check:print(match(opt.home,opt.output))


if __name__=='__main__':main()
