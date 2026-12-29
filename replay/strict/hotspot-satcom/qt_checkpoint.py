"""Candidate NoRIS QT accepted-iteration chain; requires an external guard."""
import hashlib
import json
import os
import re
from pathlib import Path
import numpy as np
from failure_evidence import MAX_FAILURE_BYTES,save_failure
from final_ieee_receipt_values import receipt_envelope
from run_support import numerical_json
from twostage_phase_checkpoint import (_pack_array,_unpack_array,_read,_write,MAX_SEGMENT_BYTES,MAX_PHASE_BATCH_BYTES)

_EVENT=re.compile(r'^event-(\d{8})\.json$')


def parent_phase_identity(finished_path):
    value,digest=_read(Path(finished_path));context=value.get('context')
    sequence=value.get('sequence');segment=value.get('last_segment_sha256')
    if not isinstance(context,dict) or type(sequence) is not int or sequence<1 or not isinstance(segment,str) or re.fullmatch(r'[0-9a-f]{64}',segment) is None:
        raise ValueError('invalid completed parent phase identity')
    context_hash=hashlib.sha256(json.dumps(context,sort_keys=True,separators=(',',':')).encode('utf-8')).hexdigest()
    return {'phase_context_sha256':context_hash,'finished_sha256':digest,
            'last_segment_sha256':segment,'sequence':sequence}


class QTCheckpointStore:
    def __init__(self,folder,contract,geometry,runtime,start_id,phi_shape,beam_shape,cap,tolerance,*,batch_budget=None,source_check=None,guard_owner=None,scheme='NoRIS',parent_phase=None):
        if type(cap) is not int or cap<1 or not np.isfinite(tolerance) or tolerance<=0:raise ValueError('invalid QT stopping settings')
        if scheme not in ('NoRIS','TwoStage') or (scheme=='NoRIS' and parent_phase is not None) or (scheme=='TwoStage' and not isinstance(parent_phase,dict)):
            raise ValueError('invalid QT parent phase binding')
        self.root=Path(folder);self.context={'contract':contract,'geometry_sha256':geometry,'runtime':runtime,
            'scheme':scheme,'parent_phase':parent_phase,'start_id':start_id,'phi_shape':list(phi_shape),'beam_shape':list(beam_shape),
            'iteration_cap':cap,'relative_tolerance':tolerance}
        self.context_sha256=hashlib.sha256(json.dumps(self.context,sort_keys=True,separators=(',',':')).encode('utf-8')).hexdigest()
        self.batch_budget={'written':0} if batch_budget is None else batch_budget
        self.source_check=source_check;self.guard_owner=guard_owner;self.lock=None;self.lock_text=None
        self.seq=0;self.previous_digest=None;self.W0=None;self.W=None;self.phi=None;self.proof=None
        self.history=[];self.records=[];self.done=False

    def acquire(self):
        if self.batch_budget['written']>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES:raise ValueError('QT failure evidence allowance unavailable')
        self.root.mkdir(parents=True,exist_ok=True)
        if self.root.is_symlink() or self.root.resolve()!=self.root.absolute():raise ValueError('redirected QT checkpoint directory')
        self.lock=self.root/'writer.lock'
        if self.guard_owner is None:self.lock_text='active '+self.context['scheme']+' QT writer\n'
        else:
            from guard_owner import owned_lock_text
            self.lock_text=owned_lock_text(self.guard_owner,self.context['scheme']+'-QT',self.context['start_id'])
        with self.lock.open('x',encoding='utf-8',newline='\n') as stream:
            stream.write(self.lock_text);stream.flush();os.fsync(stream.fileno())
        if self.guard_owner is not None:
            from guard_owner import await_authorization
            await_authorization(self.guard_owner,self.context['scheme']+'-QT',self.context['start_id'],self.lock,self.context_sha256)

    def release(self):
        if self.lock is None:raise RuntimeError('QT checkpoint lock not acquired')
        if self.lock.is_symlink() or self.lock.read_text(encoding='utf-8')!=self.lock_text:
            raise ValueError('QT writer lock changed; retained for review')
        self.lock.unlink();self.lock=None

    def _check_source(self):
        if self.source_check is not None and self.source_check() is not True:raise ValueError('executed QT sources or runtime changed')

    def _apply(self,event,digest):
        if (not isinstance(event,dict) or event.get('schema')!='qt-accepted-event-v1' or
            event.get('sequence')!=self.seq+1 or event.get('predecessor_sha256')!=self.previous_digest or
            event.get('context_sha256')!=self.context_sha256):raise ValueError('QT event chain mismatch')
        p=event.get('payload')
        if not isinstance(p,dict):raise ValueError('QT event payload missing')
        if event.get('kind')=='initial' and self.seq==0:
            if p.get('context')!=self.context:raise ValueError('QT initial context mismatch')
            self.W0=_unpack_array(p.get('W0'),self.context['beam_shape']);self.W=self.W0.copy()
            self.phi=_unpack_array(p.get('phi'),self.context['phi_shape']);self.proof=p.get('proof');value=p.get('objective')
            if not isinstance(self.proof,dict) or self.proof.get('physical_feasibility_pass') is not True:
                raise ValueError('QT initial feasibility proof invalid')
            if type(value) not in (int,float) or not np.isfinite(value):raise ValueError('QT initial objective invalid')
            self.history=[value]
        elif event.get('kind')=='qt_accepted' and self.seq>0 and not self.done:
            W=_unpack_array(p.get('W'),self.context['beam_shape']);value=p.get('objective');record=p.get('solver_record')
            if (type(value) not in (int,float) or not np.isfinite(value) or value<self.history[-1]-1e-6 or
                not isinstance(record,dict) or p.get('iteration')!=len(self.history)):raise ValueError('invalid QT accepted state')
            ratio=(value-self.history[-1])/max(abs(self.history[-1]),1e-12)
            stop=ratio<self.context['relative_tolerance']
            if type(p.get('relative_stop')) is not bool or p['relative_stop']!=stop:raise ValueError('QT stop mismatch')
            self.W=W;self.history.append(value);self.records.append(record)
            self.done=stop or len(self.records)>=self.context['iteration_cap']
        else:raise ValueError('unexpected QT event transition')
        self.seq+=1;self.previous_digest=digest

    def _append(self,kind,payload):
        if self.lock is None:raise RuntimeError('QT checkpoint lock not acquired')
        self._check_source()
        event={'schema':'qt-accepted-event-v1','sequence':self.seq+1,'predecessor_sha256':self.previous_digest,
               'context_sha256':self.context_sha256,'kind':kind,'payload':payload}
        encoded=receipt_envelope(event,default=numerical_json)
        if 'nonfinite_value_encoding' in encoded:raise ValueError('nonfinite QT event requires failure review')
        raw=(json.dumps(encoded,indent=2,allow_nan=False)+'\n').encode('utf-8')
        if len(raw)>MAX_SEGMENT_BYTES or self.batch_budget['written']+len(raw)>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES:
            raise ValueError('QT checkpoint write budget exhausted')
        path=self.root/f'event-{self.seq+1:08d}.json';self.batch_budget['written']+=_write(path,encoded)
        digest=hashlib.sha256(raw).hexdigest();self._apply(encoded,digest)
        return path,digest

    def load(self,*,read_only=False):
        if read_only:
            if self.lock is not None or (self.root/'writer.lock').exists() or (self.root/'writer.lock').is_symlink():
                raise ValueError('QT writer lock requires review before preflight')
        elif self.lock is None:raise RuntimeError('QT checkpoint lock not acquired')
        self._check_source();entries={p.name for p in self.root.iterdir()}
        if any(name.endswith('.partial') for name in entries):raise ValueError('partial QT event requires review')
        if any(name!='writer.lock' and not _EVENT.fullmatch(name) for name in entries):raise ValueError('unexpected retained QT artifact')
        names=sorted(name for name in entries if _EVENT.fullmatch(name))
        for index,name in enumerate(names,1):
            if name!=f'event-{index:08d}.json':raise ValueError('QT event chain gap')
            event,digest=_read(self.root/name);self._apply(event,digest)
        return bool(names)

    def initialize(self,W0,proof,phi,objective):
        return self._append('initial',{'context':self.context,'W0':_pack_array(W0),'proof':proof,
                                       'phi':_pack_array(phi),'objective':float(objective)})
    def save_qt(self,W,objective,record,stop):
        return self._append('qt_accepted',{'W':_pack_array(W),'objective':float(objective),
                    'solver_record':record,'relative_stop':bool(stop),'iteration':len(self.history)})
    def save_failure(self,stage,error,observed):
        if self.lock is None:raise RuntimeError('QT failure evidence requires writer lock')
        path=self.root/f'failure-{self.seq+1:08d}.json'
        return path,save_failure(path,self.context,stage,error,observed,self.batch_budget)


def preflight_existing_qt(folder,contract,runtime,start_id,phi_shape,beam_shape,cap,tolerance,*,enabled,scheme='NoRIS',parent_phase=None):
    root=Path(folder)
    if not root.exists() and not root.is_symlink():return
    if root.is_symlink() or not root.is_dir() or root.resolve()!=root.absolute():raise ValueError('redirected QT preflight directory')
    entries={p.name for p in root.iterdir()}
    if not entries:return
    if not enabled:raise ValueError('retained QT checkpoint requires QT recovery mode')
    if (root/'writer.lock').exists() or (root/'writer.lock').is_symlink():raise ValueError('QT writer lock requires review')
    first=root/'event-00000001.json'
    if not first.exists() or first.is_symlink():raise ValueError('QT initialization event missing')
    event,_=_read(first);p=event.get('payload');context=p.get('context') if isinstance(p,dict) else None
    if not isinstance(context,dict):raise ValueError('QT context missing')
    geometry=context.get('geometry_sha256')
    if not isinstance(geometry,str) or re.fullmatch(r'[0-9a-f]{64}',geometry) is None:raise ValueError('QT geometry identity invalid')
    store=QTCheckpointStore(root,contract,geometry,runtime,start_id,phi_shape,beam_shape,cap,tolerance,
                            scheme=scheme,parent_phase=parent_phase)
    if context!=store.context:raise ValueError('QT source/configuration/runtime context mismatch')
    store.load(read_only=True)
