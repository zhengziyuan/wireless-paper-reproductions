"""Block test writes outside an explicit scratch root or the local temp directory."""
import os
import tempfile
from pathlib import Path

def fixture_root():
    value = os.environ.get('WIRELESS_REPRO_TEST_HOME')
    if not value:
        value = tempfile.mkdtemp(prefix='hotspot-fixtures-')
        os.environ['WIRELESS_REPRO_TEST_HOME'] = value
    root = Path(value)
    if not root.is_absolute() or root.resolve() != root or '..' in root.parts:
        raise ValueError('absolute test root without redirects required')
    root.mkdir(exist_ok=True, parents=True)
    (root/'synthetic-tests').mkdir(exist_ok=True)
    return root

def fixture_deps():
    import scipy
    return Path(os.environ.get('WIRELESS_REPRO_DEPS', Path(scipy.__file__).resolve().parents[1]))
