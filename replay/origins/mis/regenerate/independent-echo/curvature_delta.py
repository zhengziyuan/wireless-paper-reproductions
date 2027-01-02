"""Separate a final dB rounding difference from an actual optimizer change."""
import copy
import csv
import io
import math

from batch_inputs import require
from inspect_run import LAWS,digest,records


def describe(new,reference,blocks):
    rows = list(csv.DictReader(io.StringIO(blocks)))
    require(len(rows)==188,'curvature block count')
    keys = {(i,t) for i in range(188) for t in LAWS}
    require(set(new)<=keys and set(reference)<=keys,'curvature indices')
    differences = []
    for i,line in enumerate(rows):
        require(i==int(line['block']),'ordered blocks')
        for tag,data in [('new',new),('reference',reference)]:
            require(digest([data.get((i,t)) for t in LAWS])==line['curvature_'+tag],
                    'unchanged curvature packet')
        for law in LAWS:
            a = new.get((i,law))
            b = reference.get((i,law))
            if digest(a)==digest(b):
                continue
            change = dict(block=i,law=law,rounding_only=False)
            if a is None or b is None:
                change['missing'] = 'new' if a is None else 'reference'
            else:
                fields = [k for k in sorted(a.keys()|b.keys())
                          if k not in a or k not in b or digest(a[k])!=digest(b[k])]
                change['fields'] = fields
                if fields==['after']:
                    x,y = a['after'],b['after']
                    natural = a['terminal']
                    expected = natural*(10./math.log(10.))
                    size = math.ulp(expected)
                    change.update(trial=a['seed'],natural_log=natural,new_db=x,reference_db=y,
                                  difference_db=x-y,last_place_units=abs(x-y)/size,
                                  rounding_only=max(abs(x-y),abs(x-expected),abs(y-expected))<=4*size)
            differences.append(change)
    return dict(new_records=len(new),reference_records=len(reference),changes=differences,
                identical_except_db_rounding=all(t['rounding_only'] for t in differences))


def compare(fresh,reference,blocks):
    return describe(records(fresh,'curvature'),records(reference,'curvature'),blocks)


def verify(reference,blocks,report):
    """Rebuild the new digest, replacing only the recorded dB scalar."""
    original = records(reference,'curvature')
    local = copy.deepcopy(original)
    require(report['identical_except_db_rounding'],'saved compact rounding comparison')
    for d in report['changes']:
        key = d['block'],d['law']
        require(d['fields']==['after'] and local[key]['after']==d['reference_db'],'one field only')
        local[key]['after'] = d['new_db']
    require(describe(local,original,blocks)==report,'all changed and unchanged records accounted for')
