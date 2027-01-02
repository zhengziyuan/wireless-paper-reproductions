"""Draw only from the paired geometry means, with no chart or coordinates as input."""
import argparse
import csv
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from multi_charts import side_by_side,GREEN,BLUE,BROWN,RED,require


def charts(table):
    rows=list(csv.DictReader(table.splitlines()))
    require(len(rows)==22 and all(int(q['layouts'])==50 for q in rows),'matched groups')
    choices=side_by_side('How does one constructed start compare with 64 candidates?',
        'Mean difference from one starting array per surrogate, in bit/s/Hz. Each marker averages 50 matched layouts.',
        'The exchange rule uses a regularized inverse. Only its final array goes to the continuous physical-rate optimizer.',
        rows,[('Exchange only','raw_vs_one',BROWN,'dotted'),
              ('Then refine','single_vs_one',BLUE,False),
              ('64 then refine two',lambda r:float(r['multi'])-float(r['pair1']),RED,True),
              ('Best of both',lambda r:float(r['best_two'])-float(r['pair1']),GREEN,False)])
    gap=side_by_side('How much does a common aperture tighten the rate bound?',
        'Upper bound minus best measured feasible rate, in bit/s/Hz. Six antennas, five users, equal power and perfect zero forcing.',
        'Both comparisons use the same feasible reference. The gap includes looseness of the upper bound and any optimization loss.',
        rows,[('Pairwise geometry','previous_gap',RED,True),('Joint aperture test','unresolved',GREEN,False)])
    return {'selection.svg':choices,'gap.svg':gap}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--new',type=Path)
    args=p.parse_args()
    data=((args.new or HERE)/'means.csv').read_text('utf8')
    for name,text in charts(data).items():
        if args.new:
            with (args.new/name).open('xb')as f:f.write(text.encode())
        else:require((HERE/name).read_text('utf8')==text,'chart '+name)
    print('Compared two panels with eleven factors, all positions held fixed.')
