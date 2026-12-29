"""Why the largest Figure 12 sample delta matters for the reported mean."""
from pathlib import Path
import json
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from physics import channel, mobile, scenario


def compare(a,b,sc):
    A=channel(np.asarray(a),sc)
    B=channel(np.asarray(b),sc)
    x,p,h=mobile(A,1.,'ZF')
    y,q,k=mobile(B,1.,'ZF')
    for power,leak in ((p,h),(q,k)):
        assert abs(power-1).max()<1e-8 and leak.max()<1e-9
    change=abs(x-y)
    i=int(change.argmax())
    return dict(index=i,coordinate=float(abs(np.asarray(a)-b).max()),rates=[float(x[i]),float(y[i])],
                condition=[float(np.linalg.cond(W[i])) for W in (A,B)],worst=float(change[i]),
                signed_mean=float((x-y).mean()),mean_absolute=float(change.mean()),
                above_1e_6=int((change>1.e-6).sum()))


def check():
    case=json.loads((HERE/'gap-1147.json').read_text('utf8'))
    table=json.loads((HERE.parent/'fig12/area-1100.json').read_text('utf8'))[47]
    assert table[0]==1147 and case['ordinal']==1147
    for tag,x in zip(('python','matlab'),table[6],strict=True):
        assert case['terminal'][tag]==x[1]
    sc=scenario(8,7,47,6)
    for pair,result in case['pairs'].items():
        a,b=pair.split('/')
        new=compare(case['terminal'][a],case['terminal'][b],sc)
        for key in new:
            assert np.allclose(new[key],result[key],atol=1.e-9,rtol=1.e-10)
    assert abs(case['pairs']['python/matlab']['worst']-table[4][1])<1.e-9
    return case['pairs']


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
