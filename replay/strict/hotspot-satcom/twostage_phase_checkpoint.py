"""Candidate TwoStage phase checkpoints; external Job/storage guard required.

One immutable initialization and append-only accepted-iteration segments
preserve only newly generated objective-history values. A retained lock or
partial receipt requires review; this file never resumes a running process.
"""
import copy
import hashlib
import importlib.metadata
import json
import os
import platform
import re
import sys
from pathlib import Path

import numpy as np
from failure_evidence import MAX_FAILURE_BYTES
from final_ieee_exclusive_receipt import save_receipt_exclusive
from final_ieee_receipt_values import receipt_envelope
from run_support import numerical_json

MAX_SEGMENT_BYTES=4*1024*1024
MAX_PHASE_BATCH_BYTES=8*1024*1024
MAX_INITIAL_BYTES=256*1024
_SEGMENT=re.compile(r'^phase-(\d{6})\.json$')


class PhaseCheckpointYield(BaseException):
    """A checkpoint was safely written; this is not an optimizer failure."""
    def __init__(self, scheme, start_id, iteration,checkpoint_path=None,checkpoint_sha256=None,context_sha256=None,
                 phase=None,outer_iteration=None):
        super().__init__(f'{scheme} start {start_id} checkpointed at accepted iteration {iteration}')
        self.scheme=scheme;self.start_id=start_id;self.iteration=iteration
        self.checkpoint_path=checkpoint_path;self.checkpoint_sha256=checkpoint_sha256;self.context_sha256=context_sha256
        self.phase=phase;self.outer_iteration=outer_iteration


class PhaseStorageFailure(BaseException):
    """Checkpoint I/O failure is not a scientific optimizer outcome."""


class PhaseDeadlineBeforeInitialization(BaseException):
    """A soft deadline stopped a fresh start before its initialization solver."""
    def __init__(self,scheme,start_id):
        super().__init__(f'{scheme} start {start_id} soft deadline before initialization')
        self.scheme=scheme;self.start_id=start_id


def runtime_binding():
    """Capture relevant installed package versions and fixed execution context."""
    packages={name:importlib.metadata.version(name) for name in ('numpy','scipy','cvxpy','clarabel','scs')}
    return {'python':sys.version,'executable':os.path.normcase(sys.executable),
            'platform':platform.platform(),'machine':platform.machine(),
            'packages':packages,'threads':{name:os.environ.get(name) for name in
                ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS')}}


def geometry_digest(inputs,P,phi,noise,power,start_id):
    """Bind the in-memory numerical inputs, not a filesystem or storage audit."""
    h=hashlib.sha256()
    def put(label,value):
        a=np.asarray(value)
        if a.dtype.kind not in 'fc' or not np.all(np.isfinite(a)):
            raise ValueError('nonfinite or unsupported checkpoint input')
        h.update(label.encode('utf-8')+b'\0'+a.dtype.str.encode('ascii')+b'\0')
        h.update(json.dumps(list(a.shape),separators=(',',':')).encode('ascii')+b'\0')
        h.update(a.tobytes(order='C'))
    if not isinstance(inputs,dict) or any(not isinstance(k,str) for k in inputs):
        raise ValueError('invalid moment input mapping')
    for key in sorted(inputs):put('input:'+key,inputs[key])
    put('P',P);put('phi',phi);put('noise',float(noise));put('power',float(power))
    h.update(('start:'+str(int(start_id))).encode('ascii'))
    return h.hexdigest()


def _pack_array(value):
    a=np.asarray(value)
    if a.dtype.kind not in 'fc' or not np.all(np.isfinite(a)):
        raise ValueError('nonfinite checkpoint array')
    return {'dtype':a.dtype.str,'shape':list(a.shape),'bytes_hex':a.tobytes(order='C').hex()}


def _unpack_array(value,shape):
    if not isinstance(value,dict) or value.get('shape') != list(shape):raise ValueError('checkpoint array shape mismatch')
    dtype_text=value.get('dtype')
    if not isinstance(dtype_text,str):raise ValueError('missing checkpoint dtype')
    dtype=np.dtype(dtype_text)
    if dtype.str!=dtype_text or dtype.kind not in 'fc' or dtype.itemsize>16:raise ValueError('unsupported checkpoint dtype')
    raw=bytes.fromhex(value.get('bytes_hex',''))
    expected=int(np.prod(shape))*dtype.itemsize
    if len(raw)!=expected:raise ValueError('checkpoint array bytes mismatch')
    a=np.frombuffer(raw,dtype=dtype).reshape(shape).copy()
    if not np.all(np.isfinite(a)):raise ValueError('nonfinite checkpoint array')
    return a


def _read(path):
    if path.is_symlink() or not path.is_file() or path.stat().st_size>MAX_SEGMENT_BYTES:
        raise ValueError('invalid or oversized checkpoint file')
    raw=path.read_bytes();data=json.loads(raw.decode('utf-8'))
    if 'nonfinite_value_encoding' in data:raise ValueError('nonfinite checkpoint requires review')
    return data,hashlib.sha256(raw).hexdigest()


def _write(path,value):
    encoded=receipt_envelope(value,default=numerical_json)
    payload=json.dumps(encoded,indent=2,allow_nan=False).encode('utf-8')
    if len(payload)>MAX_SEGMENT_BYTES:raise ValueError('checkpoint segment exceeds four MiB')
    save_receipt_exclusive(path,encoded)
    return len(payload)+1


class TwoStagePhaseStore:
    """One guarded start, one writer; old or partial artifacts are never removed."""
    def __init__(self,folder,contract,geometry,runtime,start_id,phi_shape,beam_shape,cap,*,batch_budget=None,source_check=None,guard_owner=None):
        self.root=Path(folder);self.context={'contract':contract,'geometry_sha256':geometry,
            'runtime':runtime,'scheme':'TwoStage','start_id':start_id,'phi_shape':list(phi_shape),
            'beam_shape':list(beam_shape),'iteration_cap':cap}
        self.history=[];self.seq=0;self.lock=None;self.previous_digest=None;self.finished=None
        self.batch_budget={'written':0} if batch_budget is None else batch_budget
        self.source_check=source_check;self.guard_owner=guard_owner;self.lock_text=None
        self.checkpoint_context=hashlib.sha256(json.dumps(self.context,sort_keys=True,separators=(',',':')).encode('utf-8')).hexdigest()

    def acquire(self):
        self.root.mkdir(parents=True,exist_ok=True)
        if self.root.is_symlink() or self.root.resolve()!=self.root.absolute():raise ValueError('redirected checkpoint directory')
        self.lock=self.root/'writer.lock'
        if self.guard_owner is None:self.lock_text='active TwoStage phase writer\n'
        else:
            from guard_owner import owned_lock_text
            self.lock_text=owned_lock_text(self.guard_owner,'TwoStage',self.context['start_id'])
        with self.lock.open('x',encoding='utf-8',newline='\n') as stream:
            stream.write(self.lock_text);stream.flush();os.fsync(stream.fileno())
        if self.guard_owner is not None:
            from guard_owner import await_authorization
            await_authorization(self.guard_owner,'TwoStage',self.context['start_id'],self.lock,self.checkpoint_context)

    def release(self):
        if self.lock is None:raise RuntimeError('checkpoint lock not acquired')
        if self.lock.is_symlink() or self.lock.read_text(encoding='utf-8')!=self.lock_text:
            raise ValueError('phase writer lock changed; retained for review')
        self.lock.unlink();self.lock=None

    def load(self,*,read_only=False):
        """Return stored initialization and latest complete state, or None."""
        if read_only:
            if self.lock is not None or (self.root/'writer.lock').exists() or (self.root/'writer.lock').is_symlink():
                raise ValueError('phase writer lock requires review before preflight')
        elif self.lock is None:raise RuntimeError('checkpoint lock not acquired')
        if self.source_check is not None and self.source_check() is not True:
            raise ValueError('executed phase sources changed before recovery')
        entries={p.name for p in self.root.iterdir()}
        if any(name.endswith('.partial') for name in entries):raise ValueError('partial checkpoint requires review')
        unknown=[name for name in entries if name not in ('writer.lock','initial.json','finished.json') and not _SEGMENT.fullmatch(name)]
        if unknown:raise ValueError('unexpected retained phase checkpoint artifact')
        segment_names=sorted(name for name in entries if _SEGMENT.fullmatch(name))
        if 'initial.json' not in entries:
            if segment_names or 'finished.json' in entries:raise ValueError('missing phase initialization')
            return None
        init,previous_digest=_read(self.root/'initial.json')
        if init.get('context')!=self.context:raise ValueError('phase initialization context mismatch')
        W0=_unpack_array(init.get('W0'),self.context['beam_shape']);proof=init.get('proof')
        if not isinstance(proof,dict):raise ValueError('invalid retained initialization proof')
        latest=None;history=[]
        for index,name in enumerate(segment_names,1):
            if name!=f'phase-{index:06d}.json':raise ValueError('phase checkpoint chain gap')
            segment,segment_digest=_read(self.root/name)
            if (segment.get('context')!=self.context or segment.get('sequence')!=index or
                    segment.get('predecessor_sha256')!=previous_digest):
                raise ValueError('phase checkpoint context or sequence mismatch')
            state=segment.get('state');delta=segment.get('history_delta');before=segment.get('history_before')
            if not isinstance(state,dict) or not isinstance(delta,list) or before!=len(history):
                raise ValueError('invalid phase checkpoint history chain')
            history.extend(delta)
            if state.get('next_iteration')!=len(history)-1 or len(history)>self.context['iteration_cap']+1:
                raise ValueError('phase checkpoint accepted-iteration mismatch')
            state['phi']=_unpack_array(state.get('phi'),self.context['phi_shape'])
            state['gradient']=_unpack_array(state.get('gradient'),self.context['phi_shape'])
            state['history']=list(history);latest=state;previous_digest=segment_digest
        self.seq=len(segment_names);self.history=list(history)
        self.previous_digest=previous_digest
        if 'finished.json' in entries:
            self.finished,_=_read(self.root/'finished.json')
            if (latest is None or self.finished.get('context')!=self.context or
                    self.finished.get('sequence')!=self.seq or
                    self.finished.get('last_segment_sha256')!=previous_digest or
                    not isinstance(self.finished.get('stop'),dict)):
                raise ValueError('finished phase state does not match checkpoint chain')
            from rgd_spectral_controls import _phase_stop
            settings={'rgd_max_iterations':self.context['iteration_cap'],
                      'gradient_tolerance':latest.get('gradient_tolerance')}
            expected_stop=_phase_stop(latest['gradient'],latest['history'],settings,latest.get('backtracks'))
            if self.finished['stop']!=expected_stop:
                raise ValueError('finished phase stop disagrees with retained gradient and history')
        return {'W0':W0,'proof':proof,'resume_state':latest,'finished':self.finished}

    def initialize(self,W0,proof):
        if self.lock is None:raise RuntimeError('checkpoint lock not acquired')
        value={'context':self.context,'W0':_pack_array(W0),'proof':proof}
        encoded=receipt_envelope(value,default=numerical_json)
        if len(json.dumps(encoded,indent=2,allow_nan=False).encode('utf-8'))+1>MAX_INITIAL_BYTES:
            raise ValueError('phase initialization checkpoint exceeds 256 KiB')
        self.previous_digest=self._commit(self.root/'initial.json',value)

    def _commit(self,path,value):
        if self.source_check is not None and self.source_check() is not True:
            raise ValueError('executed phase sources changed before checkpoint')
        encoded=receipt_envelope(value,default=numerical_json)
        payload=(json.dumps(encoded,indent=2,allow_nan=False)+'\n').encode('utf-8')
        size=len(payload)
        if self.batch_budget['written']+size>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES:
            raise ValueError('phase checkpoint batch write allowance exhausted')
        self.batch_budget['written']+=_write(path,value)
        return hashlib.sha256(payload).hexdigest()

    def save(self,state):
        if self.lock is None:raise RuntimeError('checkpoint lock not acquired')
        history=state.get('history')
        if not isinstance(history,list) or len(history)<len(self.history) or history[:len(self.history)]!=self.history:
            raise ValueError('checkpoint objective history is not an append-only successor')
        if state.get('next_iteration')!=len(history)-1 or state['next_iteration']>self.context['iteration_cap']:
            raise ValueError('checkpoint iteration is outside original cap')
        if len(history)==len(self.history):raise ValueError('checkpoint makes no accepted-iteration progress')
        newstate=copy.deepcopy(state);newstate.pop('history');newstate['phi']=_pack_array(state['phi']);newstate['gradient']=_pack_array(state['gradient'])
        if not isinstance(self.previous_digest,str):raise ValueError('phase initialization identity missing')
        record={'context':self.context,'sequence':self.seq+1,'predecessor_sha256':self.previous_digest,'history_before':len(self.history),
                'history_delta':history[len(self.history):],'state':newstate}
        path=self.root/f'phase-{self.seq+1:06d}.json'
        self.previous_digest=self._commit(path,record)
        self.seq+=1;self.history=list(history)
        return path,self.previous_digest

    def finish(self,stop):
        """Durably bind the original stop result to the final accepted state."""
        if self.lock is None or self.seq<1 or not isinstance(stop,dict):
            raise ValueError('completed phase needs a saved accepted state and stop')
        expected={'context':self.context,'sequence':self.seq,
                  'last_segment_sha256':self.previous_digest,'stop':stop}
        if self.finished is not None:
            if self.finished!=expected:raise ValueError('recomputed phase stop differs from retained finish')
            return
        self._commit(self.root/'finished.json',expected)
        self.finished=expected


def preflight_existing_phase(folder,contract,runtime,start_id,phi_shape,beam_shape,cap):
    """Read-only chain check before computing new geometry or invoking solvers.

    Geometry is *not* authenticated here: its stored digest is checked for
    form only and must later match the freshly generated inputs. An external
    guard must independently bind any previous trusted handoff.
    """
    root=Path(folder)
    if not root.exists() and not root.is_symlink():return
    if root.is_symlink() or not root.is_dir() or root.resolve()!=root.absolute():
        raise ValueError('redirected phase preflight directory')
    if (root/'writer.lock').exists() or (root/'writer.lock').is_symlink():
        raise ValueError('phase writer lock requires review before preflight')
    entries={p.name for p in root.iterdir()}
    if not entries:return
    initial=root/'initial.json'
    if not initial.exists() or initial.is_symlink():raise ValueError('phase initialization missing or redirected')
    record,_=_read(initial);context=record.get('context')
    if not isinstance(context,dict):raise ValueError('phase context missing')
    geometry=context.get('geometry_sha256')
    if not isinstance(geometry,str) or re.fullmatch(r'[0-9a-f]{64}',geometry) is None:
        raise ValueError('invalid stored geometry identity')
    store=TwoStagePhaseStore(root,contract,geometry,runtime,start_id,phi_shape,beam_shape,cap)
    if context!=store.context:raise ValueError('phase source/configuration/runtime context mismatch')
    store.load(read_only=True)
