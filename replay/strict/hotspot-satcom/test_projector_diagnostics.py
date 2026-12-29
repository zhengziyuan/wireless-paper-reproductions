"""Synthetic tests of optional projector diagnostics; no actual integration."""
import unittest
from unittest.mock import patch
import numpy as np
import statistical
from projector_staging import _validate_projector_diagnostic


class ProjectorDiagnosticsTests(unittest.TestCase):
    def test_optional_diagnostic_does_not_change_default_matrix_or_quadrature(self):
        calls=[]
        def quad(fun,a,b,**kwargs):
            calls.append((a,b,kwargs));return fun(0.),0.01
        mean=np.array([1+2j,2-1j]);variance=np.array([.2,.5])
        with patch.object(statistical,'quad_vec',quad):
            default=statistical.normalized_projector(mean,variance)
            observed,diagnostic=statistical.normalized_projector(mean,variance,return_diagnostics=True)
        self.assertEqual(default.dtype,observed.dtype);self.assertEqual(default.tobytes(),observed.tobytes())
        self.assertEqual(calls,[(0,1,{'epsabs':1e-11,'epsrel':1e-11})]*2)
        self.assertEqual(diagnostic['quad_vec_error_estimate'],0.01)
        self.assertEqual(diagnostic['quad_vec_status'],'not_exposed_by_original_call')
        self.assertTrue(diagnostic['original_trace_check_passed'])
        self.assertFalse(diagnostic['scientific_acceptance'])
        _validate_projector_diagnostic(diagnostic,variance)
    def test_zero_variance_does_not_invoke_integrator(self):
        mean=np.array([1+1j,2-1j]);variance=np.zeros(2)
        with patch.object(statistical,'quad_vec',side_effect=AssertionError('integrator called')):
            default=statistical.normalized_projector(mean,variance)
            observed,diagnostic=statistical.normalized_projector(mean,variance,return_diagnostics=True)
        self.assertEqual(default.tobytes(),observed.tobytes())
        self.assertEqual(diagnostic['method'],'zero_variance_closed_form')
        self.assertIsNone(diagnostic['quad_vec_error_estimate'])
        self.assertFalse(diagnostic['original_trace_check_applied'])
        _validate_projector_diagnostic(diagnostic,variance)
    def test_failed_original_trace_keeps_error_diagnostic_on_exception(self):
        def quad(fun,a,b,**kwargs):return np.zeros((2,2),complex),0.125
        with patch.object(statistical,'quad_vec',quad):
            with self.assertRaisesRegex(RuntimeError,'did not converge') as caught:
                statistical.normalized_projector(np.ones(2),np.ones(2),return_diagnostics=True)
        diagnostic=caught.exception.projector_diagnostic
        self.assertEqual(diagnostic['quad_vec_error_estimate'],0.125)
        self.assertFalse(diagnostic['original_trace_check_passed'])
        self.assertFalse(diagnostic['scientific_acceptance'])
    def test_invalid_diagnostic_never_becomes_an_accepted_segment(self):
        bad={'method':'quad_vec','quad_vec_error_estimate':float('nan'),'quad_vec_epsabs':1e-11,
             'quad_vec_epsrel':1e-11,'quad_vec_status':'not_exposed_by_original_call',
             'original_trace_check_applied':True,'original_trace_tolerance':1e-8,'original_trace_residual':0.,
             'original_trace_check_passed':True,'scientific_acceptance':False}
        with self.assertRaisesRegex(ValueError,'diagnostic mismatch'):_validate_projector_diagnostic(bad,np.ones(2))
