"""Candidate declared-geometry snapshot and guard handshake, never author proof."""
import copy
import hashlib
import json
import math
import os
import sys
from pathlib import Path
import numpy as np
from final_ieee_exclusive_receipt import save_receipt_exclusive
from twostage_phase_checkpoint import geometry_digest,MAX_PHASE_BATCH_BYTES
from failure_evidence import MAX_FAILURE_BYTES

MAX_SNAPSHOT_BYTES=512*1024
MAX_PROPOSAL_BYTES=32*1024


def _pack(v):
    if isinstance(v,np.ndarray):
        if v.dtype.kind not in 'biufc' or not np.all(np.isfinite(v)):raise ValueError('invalid declared geometry array')
        return {'$array':{'dtype':v.dtype.str,'shape':list(v.shape),'bytes_hex':np.ascontiguousarray(v).tobytes().hex()}}
    if isinstance(v,np.generic):return _pack(v.item())
    if v is None or type(v) in (bool,int,str):return v
    if type(v) is float and math.isfinite(v):return v
    if isinstance(v,dict) and all(type(k) is str for k in v):return {k:_pack(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [_pack(x) for x in v]
    raise ValueError('unsupported or nonfinite declared geometry value')


def _unpack(v):
    if isinstance(v,dict) and set(v)=={'$array'}:
        a=v['$array']
        if not isinstance(a,dict) or set(a)!={'dtype','shape','bytes_hex'}:raise ValueError('invalid snapshot array')
        dtype=np.dtype(a['dtype']);shape=a['shape']
        if dtype.str!=a['dtype'] or dtype.kind not in 'biufc' or dtype.itemsize>16 or not isinstance(shape,list) or len(shape)>4:
            raise ValueError('unsupported snapshot dtype or shape')
        if any(type(x) is not int or x<0 for x in shape):raise ValueError('invalid snapshot shape')
        size=math.prod(shape)*dtype.itemsize
        if size>MAX_SNAPSHOT_BYTES or not isinstance(a['bytes_hex'],str) or len(a['bytes_hex'])!=2*size:
            raise ValueError('snapshot array size exceeds limit')
        result=np.frombuffer(bytes.fromhex(a['bytes_hex']),dtype=dtype).reshape(shape).copy()
        if not np.all(np.isfinite(result)):raise ValueError('nonfinite snapshot array')
        return result
    if isinstance(v,dict):return {k:_unpack(x) for k,x in v.items()}
    if isinstance(v,list):return [_unpack(x) for x in v]
    if v is None or type(v) in (bool,int,str):return v
    if type(v) is float and math.isfinite(v):return v
    raise ValueError('invalid snapshot scalar')


def _canonical(v):
    return json.dumps(v,sort_keys=True,separators=(',',':'),allow_nan=False).encode('utf-8')


def _summary(v):
    if isinstance(v,np.ndarray):
        a=np.ascontiguousarray(v)
        if a.dtype.kind not in 'biufc' or not np.all(np.isfinite(a)):raise ValueError('invalid manifest array')
        return {'dtype':a.dtype.str,'shape':list(v.shape),'sha256':hashlib.sha256(a.tobytes()).hexdigest()}
    if isinstance(v,np.generic):return _summary(v.item())
    if v is None or type(v) in (bool,int,str):return v
    if type(v) is float and math.isfinite(v):return v
    if isinstance(v,dict) and all(type(k) is str for k in v):return {k:_summary(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [_summary(x) for x in v]
    raise ValueError('unsupported manifest value')


class GeometryGate:
    def __init__(self,path,contract,runtime,case_u,case_beta,f,P,phases,rng_before,rng_after,snapshot_sha):
        self.path=Path(path);self.contract=copy.deepcopy(contract);self.runtime=copy.deepcopy(runtime);self.case_u=case_u;self.case_beta=case_beta
        self.f=f;self.P=P;self.phases=phases;self.rng_before=rng_before;self.rng_after=rng_after;self.snapshot_sha=snapshot_sha
        self.context_check=None
        self.manifest=copy.deepcopy(self._manifest());self.manifest_sha=hashlib.sha256(_canonical(self.manifest)).hexdigest()
    def _manifest(self):
        if not isinstance(self.f,dict) or not isinstance(self.f.get('mean_inputs'),dict):raise ValueError('declared moment inputs missing')
        if len(self.phases)!=self.case_u+1:raise ValueError('declared start ensemble count differs')
        starts=[geometry_digest(self.f['mean_inputs'],self.P,phase,self.f['noise'],self.f['power'],i)
                for i,phase in enumerate(self.phases)]
        return {'schema':'case13-declared-geometry-manifest-v1','case_U':self.case_u,'case_beta_db':self.case_beta,
                'contract_sha256':self.contract['sha256'],'runtime':self.runtime,'scenario':_summary(self.f),
                'projector':_summary(self.P),'start_phases':_summary(self.phases),'per_start_geometry_sha256':starts,
                'rng_before':_summary(self.rng_before),'rng_after':_summary(self.rng_after),
                'author_geometry_authenticated':False}
    def check(self):
        if self.context_check is not None and self.context_check() is not True:raise ValueError('authorized source/configuration/runtime changed')
        if self._manifest()!=self.manifest:raise ValueError('authorized in-memory geometry changed')
    def check_projector(self,projector):
        self.check()
        a=np.asarray(projector);b=np.asarray(self.P)
        if a.dtype!=b.dtype or a.shape!=b.shape or a.tobytes()!=b.tobytes():raise ValueError('authorized projector changed')
    def check_start(self,start_id,phi,projector=None):
        self.check()
        if type(start_id) is not int or not 0<=start_id<len(self.phases):raise ValueError('invalid authorized start')
        if projector is None:projector=self.P
        self.check_projector(projector)
        actual=geometry_digest(self.f['mean_inputs'],projector,phi,self.f['noise'],self.f['power'],start_id)
        if actual!=self.manifest['per_start_geometry_sha256'][start_id]:raise ValueError('authorized start geometry changed')
    def request_authorization(self,owner):
        proposal={'event':'case13-geometry-proposal-v1','snapshot_path':str(self.path.absolute()),
                  'snapshot_sha256':self.snapshot_sha,'manifest_sha256':self.manifest_sha,
                  'contract_sha256':self.contract['sha256'],'case_U':self.case_u,'case_beta_db':self.case_beta,
                  'manifest':self.manifest}
        wire=_canonical(proposal)
        if len(wire)+1>MAX_PROPOSAL_BYTES:raise ValueError('geometry proposal exceeds line limit')
        sys.stdout.buffer.write(wire+b'\n');sys.stdout.buffer.flush()
        raw=sys.stdin.buffer.readline(MAX_PROPOSAL_BYTES+1)
        if not raw or len(raw)>MAX_PROPOSAL_BYTES or not raw.endswith(b'\n'):raise ValueError('geometry authorization missing or oversized')
        try:ack=json.loads(raw)
        except (UnicodeDecodeError,ValueError) as error:raise ValueError('invalid geometry authorization') from error
        expected={'schema':'case13-geometry-authorized-v1','token':owner['token'],
                  'snapshot_sha256':self.snapshot_sha,'manifest_sha256':self.manifest_sha,
                  'contract_sha256':self.contract['sha256'],'case_U':self.case_u,'case_beta_db':self.case_beta}
        if ack!=expected:raise ValueError('geometry authorization mismatch')
        self.check()


def create_snapshot(path,contract,runtime,case_u,case_beta,f,P,phases,rng_before,rng_after,budget):
    path=Path(path)
    if path.parent.is_symlink() or path.parent.resolve()!=path.parent.absolute():raise ValueError('redirected geometry snapshot directory')
    snapshot={'schema':'case13-declared-geometry-snapshot-v1','contract':contract,'runtime':runtime,
              'case_U':case_u,'case_beta_db':case_beta,'scenario':_pack(f),'projector':_pack(P),
              'start_phases':_pack(phases),'rng_before':_pack(rng_before),'rng_after':_pack(rng_after),
              'author_geometry_authenticated':False}
    raw=(json.dumps(snapshot,indent=2,allow_nan=False)+'\n').encode('utf-8')
    if len(raw)>MAX_SNAPSHOT_BYTES or budget['written']+len(raw)>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES:
        raise ValueError('declared geometry snapshot exceeds reserved allowance')
    save_receipt_exclusive(path,snapshot);budget['written']+=len(raw)
    return GeometryGate(path,contract,runtime,case_u,case_beta,f,P,phases,rng_before,rng_after,hashlib.sha256(raw).hexdigest())


def load_snapshot(path,contract,runtime,case_u,case_beta):
    path=Path(path);partial=path.with_name(path.name+'.partial')
    if path.parent.is_symlink() or path.parent.resolve()!=path.parent.absolute() or path.is_symlink() or not path.is_file() or path.stat().st_size>MAX_SNAPSHOT_BYTES or partial.exists() or partial.is_symlink():
        raise ValueError('invalid retained declared geometry snapshot')
    raw=path.read_bytes();value=json.loads(raw.decode('utf-8'))
    if (not isinstance(value,dict) or value.get('schema')!='case13-declared-geometry-snapshot-v1' or
        value.get('contract')!=contract or value.get('runtime')!=runtime or value.get('case_U')!=case_u or
        value.get('case_beta_db')!=case_beta or value.get('author_geometry_authenticated') is not False):
        raise ValueError('retained declared geometry context mismatch')
    return GeometryGate(path,contract,runtime,case_u,case_beta,_unpack(value['scenario']),_unpack(value['projector']),
        _unpack(value['start_phases']),_unpack(value['rng_before']),_unpack(value['rng_after']),hashlib.sha256(raw).hexdigest())
