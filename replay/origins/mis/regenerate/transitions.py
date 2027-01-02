"""Physical follow-up shared by the new communication and echo runs."""
from pathlib import Path
import sys
import json
import numpy as np

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from aperture import need
from extend_steps import run
from curvature_records import previous,additional,model_of,audit


def regular(x):
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,np.ndarray):return x.tolist()
    raise TypeError(type(x).__name__)


def save(file,x):
    data=json.dumps(x,separators=(',',':'),allow_nan=False,default=regular)
    file.parent.mkdir(parents=True,exist_ok=True)
    with file.open('xb') as f:f.write((data+'\n').encode('utf8'))


def emit(folder,data):
    folder.mkdir(parents=True,exist_ok=True)
    for file,s in data.items():
        need(Path(file).name==file and file.endswith(('.svg','.csv')),'file name')
        with (folder/file).open('xb') as f:f.write(s.encode('utf8'))


def continued(group,directory,count,cap,**kwargs):
    values=run(group,0,count,directory,**kwargs)
    need(values['stop']==count,'complete refinement')
    for i in range(0,len(values['data']),8):
        save(directory/'continued'/f'{group}-{i:04d}.json',values['data'][i:i+8])
    outstanding=previous(group,directory)
    if outstanding:
        block=additional(group,0,len(outstanding),cap,directory)
        for i,(old,r) in enumerate(zip(outstanding,block['rows'],strict=True)):
            _,c=model_of(old)
            r.update(cap=cap,setting=old['setting'],seed=old['seed'],
                     before=old['after'],after=r['terminal']*c)
            save(directory/'curvature'/f'{group}-{i:04d}.json',[r])
    return audit(group,directory)
