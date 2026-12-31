"""Run the optional transfer experiment or replay a public example.

The primary simulation is never overwritten. For a full rerun, first use
rebuild.py all STUDY --mat in the sibling isac directory. The script can
also rerun just one changed configuration from that same study.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from improve import (HERE,BASE,JOINT,PILOT,ORDER,packets,read_grid,one,apply_pass,
                     need,layout,render,exchange,evidence_packet)
from transfer_audit import source_sample,recalc,verify_tables
from dataclasses import asdict


def put(file,value):
    if not isinstance(value,str):
        value=json.dumps(value,ensure_ascii=False,allow_nan=False,separators=(',',':'))+'\n'
    file.parent.mkdir(parents=True,exist_ok=True)
    with file.open('x',encoding='utf8',newline='\n')as fd:
        fd.write(value)


def decode(a):
    return np.array(a[0])+1j*np.array(a[1])


def state(p,example,stage):
    row=example[stage]
    return (decode(row['beam']).reshape(1,p.m,p.m+p.k),decode(row['phase'])[None,:],
            np.asarray(row['angles'])[None,:])


def run_example(i,file=None):
    examples=source_sample()
    need(i in examples,'choose an ID with a recorded transfer')
    row=examples[i]
    p=layout()[0][i]
    seeds=np.array([row['seed']])
    first=state(p,row,'before')
    end,a,b,h,keep,attempt=apply_pass(p,seeds,first)
    print('Destination',i,'source',row['source'],'seed',row['seed'])
    print('Initial and final utility',a['utility'][0],b['utility'][0],
          'steps',h['steps'][0],'objective stop',bool(h['small_stop'][0]))
    if file:
        exchange(file,[evidence_packet(2000+i,p,first,a),evidence_packet(3000+i,p,end,b)])


def rebuild(primary,destination,selection,mat):
    raw,chosen=read_grid(primary)
    bank=packets(sorted(primary.glob('states-*.mat')))
    destination.mkdir(parents=True,exist_ok=False)
    put(destination/'policy.json',dict(joint=asdict(JOINT),settings=list(selection)))
    if mat:
        (destination/'exchange').mkdir()
    from rescan import components,signal_files,report
    count=0
    powers={}
    tested={}
    for first in range(0,len(selection),12):
        rows=[]
        before=[]
        after=[]
        samples=[]
        for i in selection[first:first+12]:
            result=one(i,raw,chosen,bank)
            if result is None:
                continue
            values,a,b,z=result
            rows.append(values)
            before.append(a)
            after.append(b)
            tested[i]=b
            signal=components(b)
            if signal:
                powers[signal[0]]=signal[1]
            samples.append(dict(**z['sample'],safeguards=z['safeguards']))
            count+=z['n']
            print(i,z['n'],'transfers, mean target gain',z['gain'],flush=True)
        if rows:
            put(destination/'scores'/f'changes-{first:03d}.csv',render(rows))
            put(destination/'examples'/f'sample-{first:03d}.json',samples)
            if mat:
                exchange(destination/'exchange'/f'before-{first:03d}.mat',before)
                exchange(destination/'exchange'/f'after-{first:03d}.mat',after)
    for name,data in signal_files(powers):
        put(destination/name,data)
    if set(selection)==set(range(390)):
        result=recalc(destination,primary)
        for label,table in result.items():
            put(destination/(label+('.json'if label=='summary'else '.csv')),table)
        verify_tables(destination,primary)
        extra=report(destination,primary)
        for name,value in extra.items():
            put(destination/name,value)
        from rescan_fields import files,summary
        for name,text in files(tested,extra['rescan-sources.csv']):
            put(destination/name,text)
        put(destination/'rescan-fields.json',summary(destination))
        from transfer_charts import export
        export(destination,destination)
    print('Total',count,'transferred starts')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='action',required=True)
    small=sub.add_parser('example',help='one public channel without a full rerun')
    small.add_argument('id',type=int,default=42,nargs='?')
    small.add_argument('--exchange',type=Path,help='optional fresh MAT file')
    all_runs=sub.add_parser('study',help='use new primary state files')
    all_runs.add_argument('primary',type=Path)
    all_runs.add_argument('destination',type=Path)
    all_runs.add_argument('--mat',action='store_true')
    choice=all_runs.add_mutually_exclusive_group()
    choice.add_argument('--id',type=int,choices=range(390))
    choice.add_argument('--pilot',action='store_true')
    args=parser.parse_args()
    if args.action=='example':
        run_example(args.id,args.exchange)
    else:
        work=(args.id,)if args.id is not None else PILOT if args.pilot else ORDER
        rebuild(args.primary,args.destination,work,args.mat)
