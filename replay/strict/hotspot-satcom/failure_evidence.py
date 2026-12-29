"""Small, exclusive, non-recoverable observations of failed numerical steps."""
import base64
import json
import math
import struct
from pathlib import Path
import numpy as np
from final_ieee_exclusive_receipt import save_receipt_exclusive

MAX_FAILURE_BYTES=2*1024*1024
_RAW_LIMIT=1300*1024


def failure_value(value):
    """Encode arrays/scalars as exact bytes. Explicitly report any omission."""
    remaining=[_RAW_LIMIT];omissions=[]
    def encode(v,path):
        if isinstance(v,np.ndarray) or isinstance(v,np.generic):
            a=np.asarray(v)
            if a.dtype.hasobject or a.dtype.fields is not None:
                omissions.append(path+': unsupported array dtype')
                return {'unpreserved_dtype':str(a.dtype),'shape':list(a.shape)}
            if a.nbytes>remaining[0]:
                omissions.append(path+': raw size exceeds failure evidence allowance')
                return {'unpreserved_dtype':a.dtype.str,'shape':list(a.shape),'raw_nbytes':a.nbytes}
            raw=np.ascontiguousarray(a).tobytes()
            remaining[0]-=len(raw)
            return {'ndarray_raw_base64':base64.b64encode(raw).decode('ascii'),
                    'dtype':a.dtype.str,'shape':list(a.shape),'byte_order':'dtype',
                    'nonfinite_present':bool(not np.isfinite(a).all()) if a.dtype.kind in 'fc' else False}
        if v is None or type(v) in (bool,int):return v
        if type(v) is float:
            return v if math.isfinite(v) else {'nonfinite_binary64_be_hex':struct.pack('>d',v).hex()}
        if type(v) is complex:
            return {'complex_binary128_be_hex':struct.pack('>dd',v.real,v.imag).hex()}
        if type(v) is str:
            if len(v.encode('utf-8'))>16384:
                omissions.append(path+': string exceeds evidence allowance')
                return {'unpreserved_string_length':len(v)}
            return v
        if isinstance(v,dict):
            if not all(type(k) is str for k in v):
                omissions.append(path+': non-string dictionary key');return {'unpreserved_type':'dict'}
            return {k:encode(x,path+'.'+k) for k,x in v.items()}
        if isinstance(v,(list,tuple)):return [encode(x,path+'['+str(i)+']') for i,x in enumerate(v)]
        omissions.append(path+': unsupported '+type(v).__name__)
        return {'unpreserved_type':type(v).__name__}
    encoded=encode(value,'$')
    return encoded,omissions


def save_failure(path,context,stage,error,observed,budget):
    values,omissions=failure_value(observed)
    receipt={'schema':'case13-failure-evidence-v1','recoverable':False,'context':context,
             'stage':stage,'error_type':type(error).__name__,'error':str(error),
             'observed':values,'omissions':omissions,'complete_observation':not omissions}
    raw=(json.dumps(receipt,indent=2,allow_nan=False)+'\n').encode('utf-8')
    if len(raw)>MAX_FAILURE_BYTES:
        receipt={'schema':'case13-failure-evidence-v1','recoverable':False,'context':context,
                 'stage':stage,'error_type':type(error).__name__,'error':str(error)[:4096],
                 'observed':None,'omissions':['encoded observation exceeds 2 MiB'], 'complete_observation':False}
        raw=(json.dumps(receipt,indent=2,allow_nan=False)+'\n').encode('utf-8')
    if len(raw)>MAX_FAILURE_BYTES or budget['written']+len(raw)>8*1024*1024:
        raise ValueError('failure evidence cannot fit reserved batch allowance')
    save_receipt_exclusive(Path(path),receipt)
    budget['written']+=len(raw)
    return receipt
