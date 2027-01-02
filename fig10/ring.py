"""Small sensitivity experiment. Keep all other array inputs fixed."""
import argparse,json
from solve import ROOT,Path,solve,channel_law,draws,need
from check import check_design,check_trials,admission,covariance

def experiment(results=ROOT/'results'):
    rows=[]
    for case in (6,12,18):
        a=solve('B',case,50,ring=True)
        old=json.loads((results/f'B{case:02}.json').read_bytes())
        need(abs(a['bound']['lower']-old['bound']['lower'])<1.e-10,'same 10 protected links')
        z=channel_law('B',6,a['db'],ring=True)
        admission(a,covariance(z,10)[:10])
        sample=draws(z,6)
        err=dict.fromkeys(('score','ratios','samples','mean','se','users','outage'),0.)
        for key,s in a['designs'].items():
            _,picked=check_trials(s,key,50)
            check_design(z,sample,10,key,s,picked,err)
        a['max_error']=err
        rows.append(a)
    return dict(rows=rows)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--results',type=Path,default=ROOT/'results')
    a=ap.parse_args()
    r=experiment(a.results)
    with a.out.open('x',encoding='utf8')as f:json.dump(r,f,allow_nan=False,separators=(',',':'))
