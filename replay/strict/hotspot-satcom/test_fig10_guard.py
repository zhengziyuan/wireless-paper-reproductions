"""Negative cases for a single-shot Windows Job and its checkpoint boundary."""
import os
import json
import sys
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from types import SimpleNamespace
from unittest import mock
import numpy as np

from fixture_paths import fixture_root
from fig10_independent import check_close, quadrature, validate_projector, square

if os.name=='nt':
    import fig10_guard as g
    from bounded_job import (EARLY_FREE, WRITE_STOP, Slot, emit, sha, strict_json,
                             decide, encode, local)
    from case13_windows import HeldFiles


class TestIndependentProjector(unittest.TestCase):
    def test_isotropic(self):
        for n in (2,16):
            m=np.zeros(n,dtype=complex)
            v=np.ones(n)*4.5
            matrix,tail=quadrature(m,v,40)
            self.assertLess(tail,2e-15)
            check_close(matrix,np.eye(n)/n,'isotropic',1e-13,0.)
            check_close(square([matrix]*3),np.eye(n)*(1-3/n+6/n**2),'square',5e-13,0.)

    def test_los_and_phase(self):
        mean=np.array([1+2j, 3-1j, -.2j])
        v=np.zeros(mean.size)
        want=np.outer(mean,mean.conj())/(np.vdot(mean,mean).real)
        data=validate_projector(mean,v,want,{})
        self.assertLess(data['independent_max_abs'],1e-13)
        for other in (want.conj(),want*.99,want+1j*np.eye(3),np.diag([2,-1,0])):
            with self.assertRaises(ValueError):
                validate_projector(mean,v,other,{})

    def test_general_rician(self):
        from statistical import normalized_projector
        v=np.array([.3,.2,.01])
        m=np.array([.1j,-.5,1.+.03j])
        p,diag=normalized_projector(m,v,return_diagnostics=True)
        self.assertLess(validate_projector(m,v,p,diag)['independent_max_abs'],2e-12)
        with self.assertRaises(ValueError):
            validate_projector(m,v,p,dict(diag,quad_vec_error_estimate=.3))


@unittest.skipUnless(os.name=='nt','Windows Job test')
class TestWindowsAdmission(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(dir=fixture_root())
        self.addCleanup(tmp.cleanup)
        self.home=Path(tmp.name)
        self.case=self.home/'case'
        self.case.mkdir()
        self.runs=self.home/'history'
        self.runs.mkdir()
        self.run=self.runs/('7'*32)
        self.run.mkdir()

    def test_two_owners_and_unknown_tree(self):
        slot=Slot(self.home,self.run,'fixture')
        try:
            with self.assertRaises(FileExistsError):
                Slot(self.home,self.run,'duplicate')
            t=dict(returncode=75,stop_reason=None,all_job_processes_stopped=False,job_closed=True)
            emit(self.run/'terminal.json',t)
            with self.assertRaises(RuntimeError):
                slot.release(t,{75},True)
        finally:
            slot.retain()
        with self.assertRaises(FileExistsError):
            Slot(self.home,self.run,'stale PID')

    def test_files_reacquired_on_fresh_review(self):
        file=self.case/'fixture.json'
        file.write_bytes(b'{"id":1}')
        with ExitStack() as stack:
            arc=g.Archive(stack,self.home,self.case)
            with self.assertRaises(PermissionError):
                file.write_bytes(b'{}')
            term=emit(self.run/'terminal.json',dict(returncode=75,job_closed=True,
                       all_job_processes_stopped=True,stop_reason=None))
            out=emit(self.run/'out.json',{'saved':True})
            digest=emit(self.run/'handoff.json',dict(schema='fig10-reviewed-stage-v2',terminal=term,
                output=out,state=arc.digest(),runtime_and_source='source',run=self.run.name))
            emit(self.run/'released-owner.json',{'synthetic':True})
            after=self.run.name+':'+digest
        with ExitStack() as stack:
            arc=g.Archive(stack,self.home,self.case)
            g.predecessors(arc,self.home,self.runs,'source',after,stack)
            for pin,link in [('other',after),('source','NEW'),('source',self.run.name+':'+'0'*64)]:
                with self.assertRaises(ValueError):
                    g.predecessors(arc,self.home,self.runs,pin,link,stack)
        file.write_bytes(b'{"id":2}')
        with ExitStack() as stack:
            arc=g.Archive(stack,self.home,self.case)
            with self.assertRaises(ValueError):
                g.predecessors(arc,self.home,self.runs,'source',after,stack)

    def test_guard_crash_lock_partial_and_failure(self):
        for key in ('writer.lock','out.json.partial','AO-start0-failure.json','unknown'):
            with tempfile.TemporaryDirectory(dir=self.case) as folder:
                directory=Path(folder)
                (directory/key).write_bytes(b'{"short":')
                with ExitStack() as stack, self.assertRaises(ValueError):
                    g.Archive(stack,self.home,directory)

    def test_bad_dimensions_and_budget(self):
        config=strict_json((g.HERE/g.CONFIG).read_bytes())
        for k,v in [('M',24),('kappa_ground_db',20),('nhu_statistical_sinr_db',-3),
                    ('qt_max_iterations',5),('monte_carlo_realizations',999),('rgd_max_iterations',20000)]:
            section='reported' if k in config['reported'] else 'tuned_not_reported'
            with mock.patch.dict(config[section],{k:v}):
                with self.assertRaises(ValueError):
                    g.make_configuration(config,1,20,{})
        self.assertIs(type(g.make_configuration(config,1,20,{})['reported']['kappa_satellite_db']),float)

    def test_missing_predecessor_and_unknown_stage(self):
        keys=[g.PROJ+'/scenario.json',g.PROJ+'/projector-0001.json']
        for subset in [keys,keys[1:],['AO-start0.json'],['complete-case.json']]:
            with self.assertRaises(ValueError):
                g.expected_step(SimpleNamespace(values=dict.fromkeys(subset)),1)

    def test_no_resume_for_unknown_or_wrong_status(self):
        obj=object.__new__(g.Review)
        for code,stopped,reason in [(76,True,None),(75,False,None),(75,True,'time_limit'),(71,True,None)]:
            with self.assertRaises(ValueError):
                obj.verify(self.run,dict(returncode=code,stop_reason=reason,
                           all_job_processes_stopped=stopped,job_closed=True),set(),1.)

    def test_clock_and_space(self):
        self.assertEqual(decide(free=EARLY_FREE,written=0,elapsed=0),'low_space')
        self.assertEqual(decide(free=EARLY_FREE+1,written=WRITE_STOP,elapsed=0),'job_write_limit')
        self.assertEqual(decide(free=EARLY_FREE+1,written=0,elapsed=600),'time_limit')
        self.assertIsNone(decide(free=EARLY_FREE+1,written=0,elapsed=599.99))
        with self.assertRaises(ValueError):
            decide(free=-1,written=0,elapsed=0)

    def test_avoid_redirect_and_duplicates(self):
        for p in [self.home.parent, self.home, self.case/'..'/'other',Path('relative')]:
            with self.assertRaises(ValueError):
                local(p,self.home)
        for raw in [b'{"x":0,"x":2}',b'{"x":NaN}',b'{"x":Infinity}']:
            with self.assertRaises(ValueError):
                strict_json(raw)
