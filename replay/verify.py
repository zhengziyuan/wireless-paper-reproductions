"""Verify file identities before evaluating the compact numerical evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CASE13 = ROOT / 'strict/validation/hotspot-fig10-case13-20261229'
GRID = ROOT / 'strict/validation/hotspot-fig10-grid-20261229'
SENSING = ROOT / 'strict/validation/mis-sensing-fig3-20261229'
CLOSED = ROOT / 'strict/validation/mis-sensing-closed-20261229'
COOPERATIVE = ROOT / 'strict/validation/cooperative-figures-20261229'
ISAC = ROOT / 'strict/validation/rotatable-isac-20261229'
MA = ROOT / 'strict/validation/two-timescale-ma-20261229'
COMM = ROOT / 'strict/validation/mis-communications-20261229'


def inspect_files():
    manifest = json.loads((ROOT / 'MANIFEST.json').read_text('utf8'))
    if not manifest.get('files') or manifest['schema'] != 'wireless-replay-files-v1':
        raise ValueError('invalid inventory')
    for name, item in manifest['files'].items():
        p = ROOT / name
        if (ROOT not in p.resolve(strict=True).parents or p.is_symlink()
                or p.stat().st_size != item['bytes']
                or hashlib.sha256(p.read_bytes()).hexdigest() != item['sha256']):
            raise ValueError('file differs from manifest: ' + name)
    print(f"Checked {len(manifest['files'])} recorded files.", flush=True)


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--files-only', action='store_true', help='check bytes only, no third-party dependencies')
    args = arg.parse_args()
    inspect_files()
    if args.files_only:
        return
    if not __debug__:
        raise RuntimeError('Use standard Python so that scientific assertions remain enabled.')
    for script in [ROOT / 'tables' / 'satellite.py', CASE13 / 'verify_case13.py', CASE13 / 'test_case13.py',
                   GRID / 'verify_grid.py', GRID / 'grid_totals.py', GRID / 'test_grid.py',
                   SENSING / 'census.py', SENSING / 'subgates.py',
                   SENSING / 'measure.py', SENSING / 'profiles.py', SENSING / 'test_sensing.py',
                   CLOSED / 'test_closed.py', CLOSED / 'panels.py',
                   COOPERATIVE / 'identities.py', COOPERATIVE / 'compare.py',
                   COOPERATIVE / 'links.py', COOPERATIVE / 'test_cooperative.py',
                   ISAC / 'fields.py', ISAC / 'stops.py', ISAC / 'test_isac.py',
                   MA / 'test_ma.py', MA / 'charts.py', MA / 'test_regimes.py', MA / 'regime_charts.py',
                   COMM / 'test_communications.py', COMM / 'charts.py']:
        subprocess.run([sys.executable, '-B', str(script)], cwd=ROOT, check=True)


if __name__ == '__main__':
    main()
