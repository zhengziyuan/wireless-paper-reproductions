"""Verify file identities before evaluating the compact numerical evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
INSTANT = ROOT / 'strict/validation/hotspot-fig9-20261229'
CHAPTER = ROOT / 'strict/validation/hotspot-instantaneous-20261229'
CASE13 = ROOT / 'strict/validation/hotspot-fig10-case13-20261229'
GRID = ROOT / 'strict/validation/hotspot-fig10-grid-20261229'
SENSING = ROOT / 'strict/validation/mis-sensing-fig3-20261229'
CLOSED = ROOT / 'strict/validation/mis-sensing-closed-20261229'
COOPERATIVE = ROOT / 'strict/validation/cooperative-figures-20261229'
ISAC = ROOT / 'strict/validation/rotatable-isac-20261229'
MA = ROOT / 'strict/validation/two-timescale-ma-20261229'
COMM = ROOT / 'strict/validation/mis-communications-20261229'


ORIGINS = ROOT / 'origins'
HOTSPOT = ORIGINS / 'hotspot'


CHECKS = {
    'hotspot-satcom': [
        ROOT / 'tables' / 'satellite.py', INSTANT / 'test_instant.py', INSTANT / 'completed.py',
        INSTANT / 'aperture/check_restart.py', INSTANT / 'aperture/paired.py',
        INSTANT / 'aperture/test_aperture.py', INSTANT / 'aperture/results.py',
        INSTANT / 'aperture/twister_limits.py', INSTANT / 'aperture/junction.py',
        INSTANT / 'aperture/compare_plot.py',
        CHAPTER / 'factor-ten/test_ten.py', CHAPTER / 'factor-ten/contrast.py',
        CHAPTER / 'test_chapter.py', CHAPTER / 'figures.py',
        CHAPTER / 'test_native.py', CHAPTER / 'native_figure.py',
        CHAPTER / 'test_bounds.py', CHAPTER / 'draw_bound.py',
        CHAPTER / 'axes/test_axis.py', CHAPTER / 'axes/axis_figure.py',
        CHAPTER / 'population/test_population.py', CHAPTER / 'population/plot_evidence.py',
        CASE13 / 'verify_case13.py', CASE13 / 'test_case13.py',
        GRID / 'verify_grid.py', GRID / 'grid_totals.py', GRID / 'test_grid.py',
        HOTSPOT / 'test_statistical.py', HOTSPOT / 'diagnostic.py',
        HOTSPOT / 'audit.py', HOTSPOT / 'plots.py',
    ],
    'mis-sensing': [
        SENSING / 'census.py', SENSING / 'subgates.py', SENSING / 'measure.py',
        SENSING / 'profiles.py', SENSING / 'test_sensing.py',
        CLOSED / 'test_closed.py', CLOSED / 'panels.py',
        CLOSED / 'preprint/test_v1.py', CLOSED / 'preprint/show_readings.py',
        CLOSED / 'pairs/test_pairs.py', CLOSED / 'pairs/placements.py',
        CLOSED / 'ris/test_ris.py',
        CLOSED / 'pslr/test_sidelobes.py', CLOSED / 'pslr/plot_schedule.py',
    ],
    'cooperative-satcom': [
        ROOT / 'tables' / 'satellite.py', COOPERATIVE / 'identities.py', COOPERATIVE / 'compare.py',
        COOPERATIVE / 'links.py', COOPERATIVE / 'test_cooperative.py',
        ORIGINS / 'coop/test_design.py', ORIGINS / 'coop/test_release.py',
        ORIGINS / 'coop/updated/test_clean.py', ORIGINS / 'coop/updated/render.py',
        ORIGINS / 'coop/updated/continuation.py',
    ],
    'rotatable-isac': [
        ISAC / 'fields.py', ISAC / 'stops.py', ISAC / 'test_isac.py',
        ISAC / 'curves' / 'test_panels.py', ISAC / 'fixed' / 'test_controls.py',
        ISAC / 'gates' / 'test_gates.py', ISAC / 'weights' / 'test_weights.py',
        ORIGINS / 'isac/test_isac_origin.py', ORIGINS / 'isac/revised.py',
        ORIGINS / 'isac-polish/test_polish_origin.py',
    ],
    'two-timescale-ma': [
        MA / 'test_ma.py', MA / 'charts.py', MA / 'test_regimes.py', MA / 'regime_charts.py',
        MA / 'test_area.py', MA / 'area_charts.py', MA / 'models' / 'test_reference.py',
        MA / 'models' / 'gap_example.py', MA / 'models' / 'test_models.py', MA / 'models' / 'differences.py',
        MA / 'models' / 'test_users.py', MA / 'models' / 'test_stress.py',
        MA / 'lattice' / 'test_lattice.py', MA / 'lattice' / 'chart.py',
        MA / 'six-antenna' / 'test_six.py', MA / 'sets' / 'test_sets.py',
        ORIGINS / 'ma/test_ma_origin.py',
        MA / 'finite' / 'test_order.py', MA / 'sets' / 'symmetries.py',
    ],
    'mis-communications': [
        COMM / 'test_communications.py', COMM / 'charts.py', COMM / 'preprint' / 'test_panels.py',
    ],
}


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
    arg.add_argument('--paper', choices=sorted(CHECKS), help='limit the numerical checks to one paper')
    args = arg.parse_args()
    inspect_files()
    if args.files_only:
        return
    if not __debug__:
        raise RuntimeError('Use standard Python so that scientific assertions remain enabled.')
    groups = [CHECKS[args.paper]] if args.paper else CHECKS.values()
    scripts = dict.fromkeys(script for group in groups for script in group)
    scripts[ROOT / 'coverage' / 'test_inventory.py'] = None
    for script in scripts:
        subprocess.run([sys.executable, '-B', str(script)], cwd=ROOT, check=True)
    if args.paper is None or args.paper in ('two-timescale-ma', 'rotatable-isac', 'cooperative-satcom'):
        extra = ['--paper', args.paper] if args.paper else []
        subprocess.run([sys.executable, '-B', str(ROOT / 'coverage' / 'proof_geometry.py'), *extra],
                       cwd=ROOT, check=True)
    print(f'Completed {len(scripts)} scripts for {args.paper or "all six papers"} and applicable plot checks.', flush=True)


if __name__ == '__main__':
    main()
