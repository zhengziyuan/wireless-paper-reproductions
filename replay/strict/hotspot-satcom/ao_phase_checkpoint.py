"""Candidate append-only AO phase/parent state; not a runtime admission guard.

Events retain the initialized beam, each completed QT update, accepted inner
RGD state/history suffixes, and each completed AO iteration. The caller must
bind the original scene, source and runtime; hard-kill lock recovery remains
out of scope and is deliberately fail-closed.
"""
import copy
import hashlib
import json
import os
import re
from pathlib import Path

import numpy as np
from final_ieee_receipt_values import receipt_envelope
from run_support import numerical_json
from failure_evidence import MAX_FAILURE_BYTES,save_failure
from twostage_phase_checkpoint import (_pack_array,_unpack_array,_read,_write,
                                       MAX_PHASE_BATCH_BYTES,MAX_SEGMENT_BYTES)

_EVENT=re.compile(r'^event-(\d{8})\.json$')


class AOCheckpointStore:
    """Single-writer, source-bound event chain, with a per-process write cap."""
    def __init__(self,folder,contract,geometry,runtime,start_id,phi_shape,beam_shape,
                 ao_cap,rgd_cap,relative_tolerance,gradient_tolerance,*,batch_budget=None,source_check=None,guard_owner=None):
        self.root=Path(folder);self.context={'contract':contract,'geometry_sha256':geometry,'runtime':runtime,
            'scheme':'AO','start_id':start_id,'phi_shape':list(phi_shape),'beam_shape':list(beam_shape),
            'ao_iteration_cap':ao_cap,'rgd_iteration_cap':rgd_cap,'relative_tolerance':relative_tolerance,
            'gradient_tolerance':gradient_tolerance}
        self.context_sha256=hashlib.sha256(json.dumps(self.context,sort_keys=True,separators=(',',':')).encode('utf-8')).hexdigest()
        self.batch_budget={'written':0} if batch_budget is None else batch_budget
        self.source_check=source_check;self.guard_owner=guard_owner;self.lock_text=None;self.lock=None;self.seq=0;self.previous_digest=None
        self.phase='uninitialized';self.outer=0;self.W0=None;self.proof=None
        self.W=None;self.phi=None;self.history=[];self.records=[];self.stops=[]
        self.inner_state=None;self.inner_history=[];self.qt_digest=None;self.last_kind=None;self.last_outer=None

    def acquire(self):
        if self.batch_budget['written']>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES:
            raise ValueError('AO failure evidence allowance is unavailable')
        self.root.mkdir(parents=True,exist_ok=True)
        if self.root.is_symlink() or self.root.resolve()!=self.root.absolute():raise ValueError('redirected AO checkpoint directory')
        self.lock=self.root/'writer.lock'
        if self.guard_owner is None:self.lock_text='active AO writer\n'
        else:
            from guard_owner import owned_lock_text
            self.lock_text=owned_lock_text(self.guard_owner,'AO',self.context['start_id'])
        with self.lock.open('x',encoding='utf-8',newline='\n') as stream:
            stream.write(self.lock_text);stream.flush();os.fsync(stream.fileno())
        if self.guard_owner is not None:
            from guard_owner import await_authorization
            await_authorization(self.guard_owner,'AO',self.context['start_id'],self.lock,self.context_sha256)

    def release(self):
        if self.lock is None:raise RuntimeError('AO checkpoint lock not acquired')
        if self.lock.is_symlink() or self.lock.read_text(encoding='utf-8')!=self.lock_text:
            raise ValueError('AO writer lock changed; retained for review')
        self.lock.unlink();self.lock=None

    def _check_source(self):
        if self.source_check is not None and self.source_check() is not True:
            raise ValueError('executed AO sources or runtime changed')

    def _append(self,kind,payload):
        if self.lock is None:raise RuntimeError('AO checkpoint lock not acquired')
        self._check_source()
        event={'schema':'ao-accepted-event-v1','sequence':self.seq+1,
               'predecessor_sha256':self.previous_digest,'context_sha256':self.context_sha256,
               'kind':kind,'outer_iteration':self.outer,'payload':payload}
        encoded=receipt_envelope(event,default=numerical_json)
        if 'nonfinite_value_encoding' in encoded:raise ValueError('nonfinite AO event requires failure review')
        raw=(json.dumps(encoded,indent=2,allow_nan=False)+'\n').encode('utf-8')
        if len(raw)>MAX_SEGMENT_BYTES or self.batch_budget['written']+len(raw)>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES:
            raise ValueError('AO checkpoint write budget exhausted')
        path=self.root/f'event-{self.seq+1:08d}.json'
        self.batch_budget['written']+=_write(path,encoded)
        digest=hashlib.sha256(raw).hexdigest()
        self._apply(encoded,digest)
        return path,digest

    def save_failure(self,stage,error,observed):
        if self.lock is None:raise RuntimeError('AO failure evidence requires writer lock')
        path=self.root/f'failure-{self.seq+1:08d}.json'
        result=save_failure(path,self.context,stage,error,observed,self.batch_budget)
        return path,result

    def _apply(self,event,digest):
        if (not isinstance(event,dict) or event.get('schema')!='ao-accepted-event-v1' or
            event.get('sequence')!=self.seq+1 or event.get('predecessor_sha256')!=self.previous_digest or
            event.get('context_sha256')!=self.context_sha256 or event.get('outer_iteration')!=self.outer):
            raise ValueError('AO event context, predecessor or sequence mismatch')
        kind=event.get('kind');p=event.get('payload')
        if not isinstance(p,dict):raise ValueError('invalid AO event payload')
        if kind=='initial' and self.phase=='uninitialized':
            if self.seq!=0 or p.get('context')!=self.context:raise ValueError('AO initialization context mismatch')
            self.W0=_unpack_array(p.get('W0'),self.context['beam_shape'])
            self.W=self.W0.copy();self.phi=_unpack_array(p.get('phi'),self.context['phi_shape'])
            self.proof=p.get('proof');value=p.get('objective')
            if (not isinstance(self.proof,dict) or self.proof.get('physical_feasibility_pass') is not True or
                    type(value) not in (int,float) or not np.isfinite(value)):
                raise ValueError('invalid AO initialization')
            self.history=[value];self.phase='before_qt'
        elif kind=='qt_accepted' and self.phase=='before_qt':
            self.W=_unpack_array(p.get('W'),self.context['beam_shape']);record=p.get('solver_record')
            if not isinstance(record,dict):raise ValueError('invalid AO solver diagnostics')
            self.records.append(record);self.qt_digest=digest;self.phase='inside_rgd'
            self.inner_state=None;self.inner_history=[]
        elif kind=='rgd_accepted' and self.phase=='inside_rgd':
            state=p.get('state');delta=p.get('history_delta');before=p.get('history_before')
            if (not isinstance(state,dict) or not isinstance(delta,list) or before!=len(self.inner_history) or
                state.get('context')!=self.inner_context() or state.get('iteration_cap')!=self.context['rgd_iteration_cap']):
                raise ValueError('invalid AO inner RGD continuation')
            history=self.inner_history+delta
            if (state.get('next_iteration')!=len(history)-1 or len(history)<=len(self.inner_history) or
                    len(history)>self.context['rgd_iteration_cap']+1):raise ValueError('invalid AO inner history length')
            state=copy.deepcopy(state);state['phi']=_unpack_array(state.get('phi'),self.context['phi_shape'])
            state['gradient']=_unpack_array(state.get('gradient'),self.context['phi_shape'])
            state['history']=history
            from rgd_spectral_controls import _restore_iteration_state
            _restore_iteration_state(state,self.phi,{'rgd_max_iterations':self.context['rgd_iteration_cap'],
                'gradient_tolerance':self.context['gradient_tolerance']},self.inner_context())
            self.inner_state=state;self.inner_history=history
        elif kind=='outer_accepted' and self.phase=='inside_rgd':
            if self.inner_state is None:raise ValueError('AO outer result lacks inner state')
            from rgd_spectral_controls import _phase_stop
            stop=p.get('phase_stop');value=p.get('objective');stop_due=p.get('relative_stop')
            settings={'rgd_max_iterations':self.context['rgd_iteration_cap'],
                      'gradient_tolerance':self.inner_state.get('gradient_tolerance')}
            expected=_phase_stop(self.inner_state['gradient'],self.inner_history,settings,self.inner_state.get('backtracks'))
            if not expected['converged'] and self.inner_state['next_iteration']!=self.context['rgd_iteration_cap']:
                raise ValueError('AO phase is not finished at an original stopping boundary')
            if stop!=expected or type(value) not in (int,float) or not np.isfinite(value) or value<self.history[-1]-1e-6:
                raise ValueError('AO phase stop or objective invalid')
            ratio=(value-self.history[-1])/max(abs(self.history[-1]),1e-12)
            if type(stop_due) is not bool or stop_due!=(ratio<self.context['relative_tolerance']):
                raise ValueError('AO relative stop differs from original rule')
            self.phi=self.inner_state['phi'].copy();self.history.append(value);self.stops.append(stop)
            self.outer+=1;self.phase='done' if stop_due or self.outer>=self.context['ao_iteration_cap'] else 'before_qt'
            self.inner_state=None;self.inner_history=[];self.qt_digest=None
        else:raise ValueError('unexpected AO phase transition')
        self.seq+=1;self.previous_digest=digest;self.last_kind=kind;self.last_outer=event['outer_iteration']

    def load(self,*,read_only=False):
        if read_only:
            if self.lock is not None or (self.root/'writer.lock').exists() or (self.root/'writer.lock').is_symlink():
                raise ValueError('AO writer lock requires review before preflight')
        elif self.lock is None:raise RuntimeError('AO checkpoint lock not acquired')
        self._check_source();entries={p.name for p in self.root.iterdir()}
        if any(name.endswith('.partial') for name in entries):raise ValueError('partial AO event requires review')
        unknown=[name for name in entries if name!='writer.lock' and not _EVENT.fullmatch(name)]
        if unknown:raise ValueError('unexpected retained AO artifact')
        names=sorted(name for name in entries if _EVENT.fullmatch(name))
        for index,name in enumerate(names,1):
            if name!=f'event-{index:08d}.json':raise ValueError('AO event chain gap')
            event,digest=_read(self.root/name);self._apply(event,digest)
        return bool(names)

    def inner_context(self):
        if self.qt_digest is None:raise ValueError('AO QT state is missing')
        return hashlib.sha256((self.context_sha256+':'+str(self.outer)+':'+self.qt_digest).encode('ascii')).hexdigest()

    def initialize(self,W0,proof,phi,objective):
        return self._append('initial',{'context':self.context,'W0':_pack_array(W0),'proof':proof,
                                       'phi':_pack_array(phi),'objective':float(objective)})

    def save_qt(self,W,solver_record):
        return self._append('qt_accepted',{'W':_pack_array(W),'solver_record':solver_record})

    def save_rgd(self,state):
        history=state.get('history')
        if not isinstance(history,list) or history[:len(self.inner_history)]!=self.inner_history:
            raise ValueError('AO RGD history is not append-only')
        new=copy.deepcopy(state);new.pop('history');new['phi']=_pack_array(state['phi']);new['gradient']=_pack_array(state['gradient'])
        return self._append('rgd_accepted',{'state':new,'history_before':len(self.inner_history),
                                             'history_delta':history[len(self.inner_history):]})

    def save_outer(self,value,phase_stop,relative_stop):
        return self._append('outer_accepted',{'objective':float(value),'phase_stop':phase_stop,
                                                'relative_stop':bool(relative_stop)})


def preflight_existing_ao(folder,contract,runtime,start_id,phi_shape,beam_shape,ao_cap,rgd_cap,relative_tolerance,gradient_tolerance,*,enabled):
    """Check an existing AO chain before sampling; geometry is verified later."""
    root=Path(folder)
    if not root.exists() and not root.is_symlink():return
    if root.is_symlink() or not root.is_dir() or root.resolve()!=root.absolute():
        raise ValueError('redirected AO preflight directory')
    entries={p.name for p in root.iterdir()}
    if not entries:return
    if not enabled:raise ValueError('retained AO checkpoint requires the AO recovery mode')
    if (root/'writer.lock').exists() or (root/'writer.lock').is_symlink():
        raise ValueError('AO writer lock requires review before preflight')
    first=root/'event-00000001.json'
    if not first.exists() or first.is_symlink():raise ValueError('AO initialization event missing or redirected')
    event,_=_read(first);payload=event.get('payload');context=payload.get('context') if isinstance(payload,dict) else None
    if not isinstance(context,dict):raise ValueError('AO context missing')
    geometry=context.get('geometry_sha256')
    if not isinstance(geometry,str) or re.fullmatch(r'[0-9a-f]{64}',geometry) is None:
        raise ValueError('invalid stored AO geometry identity')
    store=AOCheckpointStore(root,contract,geometry,runtime,start_id,phi_shape,beam_shape,
                            ao_cap,rgd_cap,relative_tolerance,gradient_tolerance)
    if context!=store.context:raise ValueError('AO source/configuration/runtime context mismatch')
    store.load(read_only=True)
