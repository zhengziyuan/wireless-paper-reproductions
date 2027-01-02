"""Optional full solution from program sources. No input files required.

The stored-protocol checks in mount_report.py are independent of this
entry point. --states also emits all physical controls in per-case files.
"""
from pathlib import Path
import argparse
from solve_mounts import run,store
from mount_report import ALL,analyze


def compute(folder=None):
    outputs={}
    for tag in ALL:
        bank={}
        for row in run(tag,0,120):
            if folder is not None:
                store(folder/tag,row)
            bank[row['key']]=row
        outputs[tag]=bank
        print(tag,len(bank),flush=True)
    return analyze(outputs)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('target',type=Path)
    ap.add_argument('--states',action='store_true')
    opt=ap.parse_args()
    opt.target.mkdir(parents=True)
    data=compute(opt.target/'arrays'if opt.states else None)
    for name,body in data.items():
        with (opt.target/name).open('xb')as out:out.write(body.encode())
        print(name)
