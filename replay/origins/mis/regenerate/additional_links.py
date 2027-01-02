"""The separate 12 x 12 control array from a historical parameter grid.

Use fresh stationary controls, then solve the 71 additional layouts with
the original, smaller screening budget. These layouts are outside Figures 7-11.
"""
from fresh_links import (grid,describe,need,read,save,Path,argparse)
from transitions import run


def controls(folder,dest):
    plan = describe(False)
    need(read(folder/'plan.json')==plan,'full communication run')
    base = grid.load('fixed',folder/'communications')
    need(set(base)==set(plan['keys']['fixed']),'complete stationary bank')
    codes = [grid.key([12,12],[i,j],8) for i in range(7,13) for j in range(1,13)]
    codes = [c for c in codes if c not in base]
    need(len(codes)==71 and not set(codes).intersection(
        c for group in plan['keys'].values() for c in group),'distinct layouts')
    dest.mkdir(parents=True)
    for n in range(0,len(codes),6):
        rows={}
        for code in codes[n:n+6]:
            r = grid.design(code,base[grid.fixed_id(code)],count=200)
            need(r['screening']['count']==200,'additional budget')
            rows[code] = r
        save(dest/'communications'/f'extra-{n:03d}.json',rows)
    # Keeping extras in a separate directory makes them local indices 0..70.
    # Restore their original global indices for the comparison with the release.
    data=run('comm',0,len(codes),dest)
    need(data['stop']==len(codes),'incomplete grid')
    for v in data['data']:
        need(v['law']==codes[v['index']],'additional order')
        v['index']+=859
    save(dest/'continued/extra.json',data['data'])
    return len(codes),len(data['data'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('full_link_run',type=Path)
    parser.add_argument('new_destination',type=Path)
    args=parser.parse_args()
    print('Extra layouts, targeted continuations',controls(args.full_link_run,args.new_destination))
