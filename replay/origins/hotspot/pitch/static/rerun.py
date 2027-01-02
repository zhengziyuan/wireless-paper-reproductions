"""Rebuild the fixed-command spacing study directly from physical inputs."""
import argparse
import json
from pathlib import Path
from unknown import design,Field,width,COST_TESTS
from contrasts import controls
from audit_commands import review,tables,CENTRES
from robustness_plot import render


def solve():
    field=Field()
    designs=[]
    output={}
    for centre in CENTRES:
        items=[]
        for radius in COST_TESTS[centre]:
            fit=design(field,centre,radius)
            print(centre,radius,fit['status'],len(fit['history']),flush=True)
            items.append(fit)
        designs.extend(items)
        output[f'cost-{centre}.json']=items
        output[f'radius-{centre}.json']=width(field,centre)
    output['controls.json']=controls(field,designs)
    return output


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('destination',type=Path)
    args=cli.parse_args()
    out=args.destination
    out.mkdir(parents=True,exist_ok=False)
    for name,info in solve().items():
        with (out/name).open('x',encoding='utf8',newline='\n') as stream:
            json.dump(info,stream,separators=(',',':'),allow_nan=False)
            stream.write('\n')
    checked=review(out)
    for name,value in {**tables(checked),'fixed.svg':render(checked)}.items():
        with (out/name).open('x',encoding='utf8',newline='\n') as stream:
            stream.write(value)
    print('Independent Python checks passed. For a separate channel implementation use check_fixed.')


if __name__=='__main__':
    main()
