"""Negative controls for the adjustable examples. Needs only standard Python."""
import argparse
from copy import deepcopy
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import run
from audit_run import require,metadata,grid,load,validate


def denied(action,name):
    try:
        action()
    except (ValueError,ArithmeticError):
        return 1
    raise AssertionError('accepted unexpected change: '+name)


def test(directory):
    saved=run.check(directory)
    require(set(saved)==set(run.ar.PAPERS),'run all six defaults first')
    count=0
    for key in saved:
        m=metadata(key)
        lo,hi=m.BOUNDS
        for xs in ((lo-1,), (hi+1,), (hi,lo), (lo,lo), (), (float('nan'),), tuple(range(6))):
            count+=denied(lambda:grid(m,xs),key+' invalid parameter')
        data=saved[key]
        for path in [('payload','rows',0,'best'),('dependencies','python_graphics_opens')]:
            t=deepcopy(data)
            dest=t
            for k in path[:-1]:
                dest=dest[k]
            dest[path[-1]]+=1
            count+=denied(lambda:validate(key,t),key+' changed result or input audit')
    for body in ['{"k":1,"k":2}','{"k":[NaN]}','{"k":1e400}']:
        count+=denied(lambda:load(body),'unsafe numeric JSON')
    # Leave the headline score unchanged while corrupting a physical value,
    # a search status or an inverse-SINR line. Use in-memory copies only.
    changes=[
        ('hotspot',('rows',0,'details','candidates',0,'per_user',0),-1.),
        ('coop',('rows',0,'details','choices',0,'power',0),51.),
        ('coop',('rows',1,'details','phase_rad',0,0),4.),
        ('ma',('rows',0,'details','best_fast'),-1.),
        ('isac',('rows',0,'details','best_nmse'),-1.),
        ('comm',('evidence','pool',0,'solver','trials',0,'smooth',0,'steps'),46),
        ('sense',('evidence','band','laws','archive','pieces',0,'slope'),0.),
        ('sense',('evidence','robust','final','proof','worst_db'),-99.)]
    for key,path,value in changes:
        t=deepcopy(saved[key])
        dest=t['payload']
        for k in path[:-1]:
            dest=dest[k]
        dest[path[-1]]=value
        count+=denied(lambda:validate(key,t),key+str(path))
    return count


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path,help='all six default output files')
    args=p.parse_args()
    if not __debug__:
        p.error('enable assertions')
    print('Rejected',test(args.folder.resolve()),'deliberate changes.')
