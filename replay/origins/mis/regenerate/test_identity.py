"""Check original follow-ups, then try mismatched continuation records."""
from pathlib import Path
from copy import deepcopy
import sys

SRC=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(SRC))
from main_communication import validate_native,validate,read,need


def check(root=SRC):
    bank=root/'independent'
    updates=read(bank/'metric/cases.json')
    old={tag:row for p in sorted((bank/'states').glob('*.json'))for tag,row in read(p).items()}
    need(len(old)==859 and len(updates)==38,'stored native follow-ups')
    used=0
    for code,entry in updates.items():
        base=old[code]
        validate_native(code,base,entry,validate(base))
        used+=int(not base['certificate']['passed'])
    missed=sum(not q['certificate']['passed']for q in old.values())
    need(used==missed==30,'all original residuals')
    # Equal per-user values make a one-element list accidentally broadcast
    # in an unchecked subtraction. The updated shape check rejects the list.
    code='1x2-0x0-4'
    current=old[code]
    before=validate(current)
    goods=updates[code]
    altered=[]
    def append(values,stops=before):
        altered.append((dict(deepcopy(goods),**values),stops))
    append(dict(code='2x1-0x0-4'))
    append(dict(first=[2,1]))
    append(dict(users=2))
    append(dict(second=[0,1]))
    append(dict(per_user=goods['per_user'][:1]))
    append(dict(screening=dict(count=1,best=current['score'])))
    append(dict(screening=dict(count=0,best=current['score']+.01)))
    append(dict(certificate=dict(goods['certificate'],passed=False)))
    append({},before+1)
    altered.append((next(t for k,t in updates.items() if k!=code),before))
    for bad,n in altered:
        try:
            validate_native(code,current,bad,n)
        except ValueError:
            continue
        raise AssertionError('accepted mismatched control')
    return dict(entries=len(updates),continued=used,passing_controls=len(updates)-used,
                rejections=len(altered))


if __name__=='__main__':
    print(check())
