"""Negative checks for the drawing input and comparison boundary."""
import unittest
from pathlib import Path
import os

import redraw


class Inputs(unittest.TestCase):
    def test_isac_imports_do_not_leak(self):
        import sys
        from refinements import _isolated
        from unittest.mock import patch
        original=list(sys.path)
        first,second=object(),object()
        with patch.dict(sys.modules,{'scope':first,'records':second}):
            with _isolated('scope'):
                self.assertNotIn('scope',sys.modules)
                sys.modules['scope']=object()
                with self.assertRaisesRegex(ValueError,'abort'),_isolated('records'):
                    self.assertNotIn('records',sys.modules)
                    sys.modules['records']=object()
                    sys.path.insert(0,'coupled')
                    raise ValueError('abort')
                self.assertIs(sys.modules['records'],second)
                self.assertEqual(sys.path,original)
            self.assertIs(sys.modules['scope'],first)

    def test_stored_and_missing_art(self):
        image=redraw.ROOT/'origins/hotspot/figures/fig10.svg'
        for f in [image,'missing.FIG','missing.SvG','missing.eps',b'missing.pdf','missing.png']:
            with self.assertRaises(PermissionError), redraw.numerical_build():
                with open(f,'rb'):
                    self.fail('opened artwork')
        # The comparison stage runs outside the numeric builder.
        self.assertIn(b'<svg',image.read_bytes()[:240])

    def test_caught_exception_still_fails(self):
        with self.assertRaisesRegex(RuntimeError,'unexpected graphics read'):
            with redraw.numerical_build():
                try:
                    os.open('missing.svgz',os.O_RDONLY)
                except OSError:
                    pass

    def test_data_allowed_and_scope_restored(self):
        src=redraw.ROOT/'origins/hotspot/figures/fig10.csv'
        with redraw.numerical_build() as denied:
            self.assertTrue(src.read_bytes())
        self.assertEqual(denied,[])
        with self.assertRaises(ValueError), redraw.numerical_build():
            raise ValueError('simulated drawing failure')
        with redraw.numerical_build():
            self.assertTrue(Path(__file__).read_text(encoding='utf8'))


class ExampleFiles(unittest.TestCase):
    def test_registered_inputs(self):
        import independent_examples as demos
        import example_geometry
        spec=demos.files()
        self.assertTrue(all(r['python_sources'] for r in spec.values()))
        self.assertEqual(spec['cooperative-satcom']['numerical_inputs'],{})
        self.assertEqual(spec['mis-communications']['numerical_inputs'],{})
        example_geometry.compare()

    def test_result_rejected(self):
        import example_inputs as x
        denied=redraw.ROOT/'origins/hotspot/figures/fig10.csv'
        with self.assertRaises(PermissionError), x.inputs(x.HOT):
            denied.read_bytes()
        with self.assertRaisesRegex(RuntimeError,'unlisted example input'):
            with x.inputs(x.COOP):
                try:
                    denied.read_bytes()
                except PermissionError:
                    pass
        with x.inputs(x.MA) as seen:
            (redraw.ROOT/'origins/ma/inputs/geometry.json').read_bytes()
            with self.assertRaises(RuntimeError),x.inputs(x.ISAC):
                self.fail('nested trials')
        self.assertEqual(seen,{'origins/ma/inputs/geometry.json'})
        self.assertTrue(denied.read_bytes())


if __name__=='__main__':
    unittest.main()
