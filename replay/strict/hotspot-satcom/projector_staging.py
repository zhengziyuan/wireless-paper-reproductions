"""Candidate staged input/projector persistence; not admitted for science.

An external guard must authenticate the scenario and each accepted segment,
hold immutable handles and bind its owner/ACK to this chain before continuation.
A hard stop inside one normalized_projector call cannot resume that call.
"""
import hashlib
import json
import os
import re
from pathlib import Path
import numpy as np
from geometry_authorization import _pack,_unpack
from failure_evidence import MAX_FAILURE_BYTES,save_failure
from twostage_phase_checkpoint import (_pack_array,_unpack_array,_read,_write,
                                       MAX_PHASE_BATCH_BYTES,PhaseStorageFailure)

MAX_SCENARIO_BYTES=512*1024
MAX_PROJECTOR_BYTES=64*1024
_SEGMENT=re.compile(r'^projector-(\d{4})\.json$')


class ProjectorStageYield(BaseException):
    """One closed stage is saved; an external guard must authenticate it."""
    def __init__(self,kind,index,path,digest,context_sha256):
        super().__init__('projector staging saved '+kind)
        self.kind=kind;self.index=index;self.path=str(path);self.digest=digest;self.context_sha256=context_sha256


class ProjectorStageDeadline(BaseException):
    """No new stage was accepted before the soft time limit."""
    def __init__(self,kind,index):
        super().__init__('soft deadline before '+kind)
        self.kind=kind;self.index=index


def _input_digest(mean,variance):
    h=hashlib.sha256()
    for label,v in (('mean',mean),('variance',variance)):
        a=np.asarray(v)
        if a.dtype.kind not in 'fc' or not np.all(np.isfinite(a)):raise ValueError('invalid projector input')
        h.update(label.encode('ascii')+b'\0'+a.dtype.str.encode('ascii')+b'\0')
        h.update(json.dumps(list(a.shape),separators=(',',':')).encode('ascii')+b'\0')
        h.update(a.tobytes(order='C'))
    return h.hexdigest()


def _validate_projector_diagnostic(value,variance):
    keys={'method','quad_vec_error_estimate','quad_vec_epsabs','quad_vec_epsrel','quad_vec_status',
          'original_trace_check_applied','original_trace_tolerance','original_trace_residual',
          'original_trace_check_passed','scientific_acceptance'}
    if not isinstance(value,dict) or set(value)!=keys or value.get('scientific_acceptance') is not False:
        raise ValueError('projector diagnostic schema mismatch')
    if np.max(variance)==0:
        if (value.get('method')!='zero_variance_closed_form' or value.get('quad_vec_status')!='not_applicable' or
            value.get('original_trace_check_applied') is not False or
            any(value.get(k) is not None for k in ('quad_vec_error_estimate','quad_vec_epsabs','quad_vec_epsrel',
                                                  'original_trace_tolerance','original_trace_residual','original_trace_check_passed'))):
            raise ValueError('closed-form projector diagnostic mismatch')
    else:
        estimate=value.get('quad_vec_error_estimate');residual=value.get('original_trace_residual')
        if (value.get('method')!='quad_vec' or value.get('quad_vec_status')!='not_exposed_by_original_call' or
            value.get('quad_vec_epsabs')!=1e-11 or value.get('quad_vec_epsrel')!=1e-11 or
            value.get('original_trace_check_applied') is not True or value.get('original_trace_check_passed') is not True or
            value.get('original_trace_tolerance')!=1e-8 or type(estimate) not in (int,float) or
            not np.isfinite(estimate) or estimate<0 or type(residual) not in (int,float) or
            not np.isfinite(residual) or residual<0 or residual>1e-8):
            raise ValueError('quadrature projector diagnostic mismatch')


class ProjectorStageStore:
    def __init__(self,folder,contract,runtime,case_u,case_beta,n,k,*,budget=None,source_check=None,guard_owner=None):
        if type(n) is not int or n<1 or type(k) is not int or k<1:raise ValueError('invalid projector dimensions')
        self.root=Path(folder);self.context={'schema':'scenario-projector-context-v1','contract':contract,
             'runtime':runtime,'case_U':case_u,'case_beta_db':case_beta,'N':n,'K':k}
        self.context_sha256=hashlib.sha256(json.dumps(self.context,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        self.budget={'written':0} if budget is None else budget
        self.source_check=source_check;self.guard_owner=guard_owner;self.lock=None;self.lock_text=None
        self.f=None;self.rng_before=None;self.rng_after=None;self.scenario_sha=None;self.previous_digest=None;self.projectors=[]
    def acquire(self):
        self.root.mkdir(parents=True,exist_ok=True)
        if self.root.is_symlink() or self.root.resolve()!=self.root.absolute():raise ValueError('redirected projector staging root')
        self.lock=self.root/'writer.lock'
        if self.guard_owner is None:self.lock_text='synthetic projector stage writer\n'
        else:
            from guard_owner import owned_lock_text
            self.lock_text=owned_lock_text(self.guard_owner,'Geometry-Projector',0)
        with self.lock.open('x',encoding='utf-8',newline='\n') as stream:
            stream.write(self.lock_text);stream.flush();os.fsync(stream.fileno())
        if self.guard_owner is not None:
            from guard_owner import await_authorization
            await_authorization(self.guard_owner,'Geometry-Projector',0,self.lock,self.context_sha256)
    def release(self):
        if self.lock is None:raise RuntimeError('projector writer lock missing')
        if self.lock.is_symlink() or self.lock.read_text(encoding='utf-8')!=self.lock_text:
            raise ValueError('projector writer lock changed; retained for review')
        self.lock.unlink();self.lock=None
    def _check(self):
        if self.source_check is not None and self.source_check() is not True:raise ValueError('projector source or runtime changed')
    def _write(self,path,value,limit):
        self._check()
        raw=(json.dumps(value,indent=2,allow_nan=False)+'\n').encode('utf-8')
        if len(raw)>limit or self.budget['written']+len(raw)>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES:
            raise ValueError('projector stage write allowance exceeded')
        self.budget['written']+=_write(path,value)
        return hashlib.sha256(raw).hexdigest()
    def _inputs(self):
        if not isinstance(self.f,dict) or not isinstance(self.f.get('mean_inputs'),dict):raise ValueError('scenario mean inputs missing')
        x=self.f['mean_inputs'];means=np.asarray(x['nhu_mean']);variances=np.asarray(x['nhu_variance'])
        expected=(self.context['K'],self.context['N'])
        if means.shape!=expected or variances.shape!=expected:raise ValueError('projector input shape mismatch')
        if (means.dtype.kind not in 'fc' or variances.dtype.kind!='f' or not np.all(np.isfinite(means)) or
            not np.all(np.isfinite(variances)) or np.any(variances<0)):
            raise ValueError('invalid projector input values')
        return means,variances
    def load(self):
        if self.lock is None:raise RuntimeError('projector writer lock missing')
        self._check();entries={p.name for p in self.root.iterdir()}
        if any(name.endswith('.partial') for name in entries):raise ValueError('partial projector stage requires review')
        if any(name not in ('writer.lock','scenario.json') and not _SEGMENT.fullmatch(name) for name in entries):
            raise ValueError('unexpected retained projector artifact')
        names=sorted(name for name in entries if _SEGMENT.fullmatch(name))
        if 'scenario.json' not in entries:
            if names:raise ValueError('projector segment without scenario')
            return False
        if (self.root/'scenario.json').stat().st_size>MAX_SCENARIO_BYTES:raise ValueError('scenario stage exceeds size limit')
        event,digest=_read(self.root/'scenario.json')
        if (event.get('schema')!='scenario-input-v1' or event.get('context')!=self.context or
                event.get('author_geometry_authenticated') is not False):raise ValueError('scenario context mismatch')
        self.f=_unpack(event['scenario']);self.rng_before=_unpack(event['rng_before']);self.rng_after=_unpack(event['rng_after'])
        means,variances=self._inputs();self.scenario_sha=digest;self.previous_digest=digest
        if len(names)>self.context['K']:raise ValueError('projector count exceeds declared K')
        for index,name in enumerate(names):
            if name!=f'projector-{index:04d}.json':raise ValueError('projector sequence gap')
            if (self.root/name).stat().st_size>MAX_PROJECTOR_BYTES:raise ValueError('projector segment exceeds size limit')
            item,digest=_read(self.root/name)
            if (item.get('schema')!='nhu-projector-v2' or item.get('context_sha256')!=self.context_sha256 or
                item.get('scenario_sha256')!=self.scenario_sha or item.get('predecessor_sha256')!=self.previous_digest or
                type(item.get('index')) is not int or item.get('index')!=index or
                item.get('input_sha256')!=_input_digest(np.conj(means[index]),variances[index])):
                raise ValueError('projector stage context or predecessor mismatch')
            _validate_projector_diagnostic(item.get('diagnostic'),variances[index])
            self.projectors.append(_unpack_array(item.get('projector'),(self.context['N'],self.context['N'])))
            self.previous_digest=digest
        return True
    def save_scenario(self,f,rng_before,rng_after):
        if self.lock is None or self.f is not None:raise RuntimeError('scenario stage already initialized or unlocked')
        value={'schema':'scenario-input-v1','context':self.context,'scenario':_pack(f),
               'rng_before':_pack(rng_before),'rng_after':_pack(rng_after),'author_geometry_authenticated':False}
        path=self.root/'scenario.json';digest=self._write(path,value,MAX_SCENARIO_BYTES)
        self.f=f;self.rng_before=rng_before;self.rng_after=rng_after;self._inputs()
        self.scenario_sha=digest;self.previous_digest=digest;return path,digest
    def save_projector(self,projector,diagnostic):
        if self.lock is None or self.f is None:raise RuntimeError('projector scenario not initialized')
        index=len(self.projectors)
        if index>=self.context['K']:raise ValueError('all projectors already completed')
        means,variances=self._inputs()
        _validate_projector_diagnostic(diagnostic,variances[index])
        array=np.asarray(projector)
        if array.shape!=(self.context['N'],self.context['N']):raise ValueError('projector shape mismatch')
        value={'schema':'nhu-projector-v2','context_sha256':self.context_sha256,'scenario_sha256':self.scenario_sha,
               'predecessor_sha256':self.previous_digest,'index':index,
               'input_sha256':_input_digest(np.conj(means[index]),variances[index]),'projector':_pack_array(array),
               'diagnostic':diagnostic}
        path=self.root/f'projector-{index:04d}.json';digest=self._write(path,value,MAX_PROJECTOR_BYTES)
        self.projectors.append(array.copy());self.previous_digest=digest;return path,digest
    def save_failure(self,stage,error,observed):
        return save_failure(self.root/f'failure-{len(self.projectors):04d}.json',self.context,stage,error,observed,self.budget)


def advance_projector_stage(store,sample_factory,*,deadline=None,allow_unguarded_synthetic=False):
    """Run one stage, yield after each immutable artifact; external guard is mandatory."""
    if store.guard_owner is None and not allow_unguarded_synthetic:raise ValueError('unguarded projector stage is disabled')
    try:store.acquire();initialized=store.load()
    except Exception as error:raise PhaseStorageFailure('projector stage preflight failed') from error
    def yield_saved(kind,index,path,digest):
        try:store.release()
        except Exception as error:raise PhaseStorageFailure('projector writer lock release failed') from error
        raise ProjectorStageYield(kind,index,path,digest,store.context_sha256)
    if not initialized:
        if deadline is not None and deadline():
            try:store.release()
            except Exception as error:raise PhaseStorageFailure('projector writer lock release failed') from error
            raise ProjectorStageDeadline('scenario',None)
        try:f,before,after=sample_factory()
        except Exception as error:
            try:result=store.save_failure('scenario_sampling',error,{'scenario_not_completed':True})
            except Exception as evidence_error:raise PhaseStorageFailure('scenario sampling evidence could not be retained') from evidence_error
            raise PhaseStorageFailure('scenario sampling failure retained; complete_observation='+str(result['complete_observation'])) from error
        try:path,digest=store.save_scenario(f,before,after)
        except Exception as error:
            try:result=store.save_failure('scenario_save',error,{'scenario':f,'rng_before':before,'rng_after':after})
            except Exception as evidence_error:raise PhaseStorageFailure('scenario save evidence could not be retained') from evidence_error
            raise PhaseStorageFailure('scenario save failure retained; complete_observation='+str(result['complete_observation'])) from error
        yield_saved('scenario',None,path,digest)
    index=len(store.projectors)
    if index<store.context['K']:
        if deadline is not None and deadline():
            try:store.release()
            except Exception as error:raise PhaseStorageFailure('projector writer lock release failed') from error
            raise ProjectorStageDeadline('projector',index)
        means,variances=store._inputs()
        P=None;diagnostic=None
        try:
            # This is the unchanged original call, with its original quad_vec tolerances.
            from statistical import normalized_projector
            store._check()
            P,diagnostic=normalized_projector(np.conj(means[index]),variances[index],return_diagnostics=True)
            path,digest=store.save_projector(P,diagnostic)
        except Exception as error:
            try:result=store.save_failure('normalized_projector',error,
                           {'index':index,'mean':means[index],'variance':variances[index],'projector_observed':P,
                            'diagnostic':diagnostic,'exception_diagnostic':getattr(error,'projector_diagnostic',None)})
            except Exception as evidence_error:raise PhaseStorageFailure('projector failure evidence could not be retained') from evidence_error
            raise PhaseStorageFailure('projector failure evidence retained; complete_observation='+str(result['complete_observation'])) from error
        yield_saved('projector',index,path,digest)
    # Preserve the exact original Python sum and matrix multiplication order.
    N=store.context['N'];B=np.eye(N,dtype=complex)-sum(store.projectors)
    for k,P in enumerate(store.projectors):
        for j,R in enumerate(store.projectors):
            if k!=j:B+=P@R
    result=(B+B.conj().T)/2
    try:store.release()
    except Exception as error:raise PhaseStorageFailure('projector writer lock release failed') from error
    return {'f':store.f,'rng_before':store.rng_before,'rng_after':store.rng_after,
            'P':result,'scenario_sha256':store.scenario_sha,'last_projector_sha256':store.previous_digest}
