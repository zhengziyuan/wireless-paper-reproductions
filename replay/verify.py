"""Verify file identities before evaluating the compact numerical evidence."""
import argparse
import base64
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
MIS = ORIGINS / 'mis'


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
        HOTSPOT / 'receiver_keys.py',
        HOTSPOT / 'audit.py', HOTSPOT / 'plots.py',
        HOTSPOT / 'test_instant.py', HOTSPOT / 'source_grid.py', HOTSPOT / 'diagonal_chart.py',
        HOTSPOT / 'diagonal_report.py', HOTSPOT / 'sixth_history.py',
        HOTSPOT / 'staged_report.py', HOTSPOT / 'balance_report.py', HOTSPOT / 'qt_check.py',
        HOTSPOT / 'protected_frontier.py', HOTSPOT / 'group_report.py',
        HOTSPOT / 'check_bank.py', HOTSPOT / 'check_finish.py', HOTSPOT / 'channel_tables.py',
        HOTSPOT / 'native_tables.py', HOTSPOT / 'channel_charts.py', HOTSPOT / 'transfer_check.py', HOTSPOT / 'transfer_report.py',
        HOTSPOT / 'transfer_audit.py', HOTSPOT / 'phase_finish.py', HOTSPOT / 'tiny_steps.py', HOTSPOT / 'transfer_charts.py', HOTSPOT / 'corrected_figures.py',
        HOTSPOT / 'check_fields.py', HOTSPOT / 'frame_report.py', HOTSPOT / 'coverage_probability.py',
        HOTSPOT / 'tail_report.py', HOTSPOT / 'frame_outage.py', HOTSPOT / 'captions.py', HOTSPOT / 'focused_report.py',
        HOTSPOT / 'risk-target/risk_power.py', HOTSPOT / 'risk-target/risk_report.py',
        HOTSPOT / 'geometry_control.py', HOTSPOT / 'orthogonal/test_orthogonal.py',
        HOTSPOT / 'nullspace/test_nullspace.py', HOTSPOT / 'rounding/verify_qt.py',
        HOTSPOT / 'rounding/draw_qt.py', HOTSPOT / 'rounding/portfolio.py',
        HOTSPOT / 'ceilings/test_ceilings.py', HOTSPOT / 'ceilings/ceiling_report.py', HOTSPOT / 'ceilings/ceiling_plot.py',
        HOTSPOT / 'minimum/service_rates.py', HOTSPOT / 'apertures/compare_sums.py',
        HOTSPOT / 'continuation/budget.py', HOTSPOT / 'refinement/refine_controls.py',
        HOTSPOT / 'branches/branch_check.py',
        HOTSPOT / 'qrcontrast/verify.py', HOTSPOT / 'qrcontrast/figures.py',
        HOTSPOT / 'fairness/fair_report.py', HOTSPOT / 'fairness/menu.py',
        HOTSPOT / 'fairness/menu_plot.py', HOTSPOT / 'theory/example.py', HOTSPOT / 'theory/check_bounds.py',
        HOTSPOT / 'pitch/intervals.py', HOTSPOT / 'pitch/grating.py', HOTSPOT / 'pitch/pitch_report.py', HOTSPOT / 'replicate/test_replicate.py',
        HOTSPOT / 'replicate/independent/check.py',
        HOTSPOT / 'pitch/static/audit_commands.py', HOTSPOT / 'pitch/static/robustness_plot.py',
        HOTSPOT / 'precision/rebuild_limits.py', HOTSPOT / 'corrected_rows.py',
    ],
    'mis-sensing': [
        SENSING / 'census.py', SENSING / 'subgates.py', SENSING / 'measure.py',
        SENSING / 'profiles.py', SENSING / 'test_sensing.py',
        CLOSED / 'test_closed.py', CLOSED / 'panels.py',
        CLOSED / 'preprint/test_v1.py', CLOSED / 'preprint/show_readings.py',
        CLOSED / 'pairs/test_pairs.py', CLOSED / 'pairs/placements.py',
        CLOSED / 'ris/test_ris.py',
        CLOSED / 'pslr/test_sidelobes.py', CLOSED / 'pslr/plot_schedule.py',
        MIS / 'test_aperture.py', MIS / 'curved.py', MIS / 'off_grid.py', MIS / 'sense_report.py', MIS / 'ensemble_report.py',
        MIS / 'trace_twin.py', MIS / 'allstarts/selection.py', MIS / 'allstarts/terminal.py', MIS / 'extend_report.py', MIS / 'curvature_records.py', MIS / 'main_echo_figures.py',
        MIS / 'echo_companions.py', MIS / 'echo_plots.py', MIS / 'echo_maps.py',
        MIS / 'peaks/verify_peaks.py',
        MIS / 'sensing-theory/phase_offset.py', MIS / 'sensing-theory/example.py',
        MIS / 'sensing-theory/offset_chart.py', MIS / 'geometry-fields/fields.py',
        MIS / 'regenerate/independent-echo/compare_paths.py',
        ORIGINS / 'mis/regenerate/audit_sweeps.py',
        ORIGINS / 'mis/regenerate/check_seed.py',
        MIS / 'illumination/alphabet.py', MIS / 'illumination/projected.py',
        MIS / 'illumination/offset_search.py', MIS / 'illumination/echo_tables.py',
        MIS / 'illumination/illumination_plots.py',
        ORIGINS / 'mis/illumination/ceiling/certify.py',
        ORIGINS / 'mis/illumination/ceiling/reverse.py',
        ORIGINS / 'mis/illumination/ceiling/priced/prove.py',
        ORIGINS / 'mis/illumination/ceiling/priced/actual.py',
        ORIGINS / 'mis/illumination/ceiling/comparison/joint_evidence.py',
    ],
    'cooperative-satcom': [
        ROOT / 'tables' / 'satellite.py', COOPERATIVE / 'identities.py', COOPERATIVE / 'compare.py',
        COOPERATIVE / 'links.py', COOPERATIVE / 'test_cooperative.py',
        ORIGINS / 'coop/test_design.py', ORIGINS / 'coop/test_release.py',
        ORIGINS / 'coop/updated/test_clean.py', ORIGINS / 'coop/updated/render.py',
        ORIGINS / 'coop/updated/continuation.py', ORIGINS / 'coop/continuation/plot_continuation.py',
        ORIGINS / 'coop/propagation/test_wave.py', ORIGINS / 'coop/clock9/test_timing9.py',
        ORIGINS / 'coop/regeneration/check.py', ORIGINS / 'coop/guarded/check_prices.py',
        ORIGINS / 'coop/mount/mount_report.py', ORIGINS / 'coop/mount/power_margin.py',
        ORIGINS / 'coop/mount/stage_report.py',
        ORIGINS / 'coop/spherical/test_exact.py', ORIGINS / 'coop/spherical/exact_tables.py',
        ORIGINS / 'coop/spherical/pool/audit.py', ORIGINS / 'coop/spherical/pool/score.py',
        ORIGINS / 'coop/spherical/pool/matched_report.py', ORIGINS / 'coop/spherical/pool/certificates.py',
        ORIGINS / 'coop/spherical/pool/matched/finish/pair_report.py',
        ORIGINS / 'coop/spherical/pool/derivatives.py',
        ORIGINS / 'coop/spherical/pool/finish/global/assess.py',
        ORIGINS / 'coop/spherical/pool/finish/global/price_chart.py',
        ORIGINS / 'coop/spherical/pool/finish/global/interval/certify.py',
        ORIGINS / 'coop/spherical/pool/finish/global/interval/compare_fields.py',
        ORIGINS / 'coop/spherical/pool/finish/global/interval/test_integer.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/verify_bound.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/verify_refined.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/chart.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/gain_figure.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/compare.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/interval/ratios.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/interval/test_mr.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/continuation/test_sign_resume.py',
        ORIGINS / 'coop/spherical/pool/finish/matching-bound/continuation/analyze_stop.py',
        ORIGINS / 'coop/spherical/pool/finish/curves_finish.py', ORIGINS / 'coop/spherical/pool/finish/supply.py',
        ORIGINS / 'coop/spherical/differences.py', ORIGINS / 'coop/elevated/check.py',
        ORIGINS / 'coop/theory/example.py', ORIGINS / 'coop/polish/test_polish.py',
        ORIGINS / 'coop/polish/judge.py', ORIGINS / 'coop/polish-figures/check.py',
    ],
    'rotatable-isac': [
        ISAC / 'fields.py', ISAC / 'stops.py', ISAC / 'test_isac.py',
        ISAC / 'curves' / 'test_panels.py', ISAC / 'fixed' / 'test_controls.py',
        ISAC / 'gates' / 'test_gates.py', ISAC / 'weights' / 'test_weights.py',
        ORIGINS / 'isac/test_isac_origin.py', ORIGINS / 'isac/revised.py',
        ORIGINS / 'isac-polish/test_polish_origin.py', ORIGINS / 'isac/rescanned.py',
        ORIGINS / 'isac-kkt/test_curvature.py', ORIGINS / 'isac-kkt/joint_status.py',
        ORIGINS / 'isac-kkt/joint_figures.py', ORIGINS / 'isac-kkt/service/service_report.py',
        ORIGINS / 'isac-kkt/commands/feedback.py', ORIGINS / 'isac-kkt/selected/probes.py',
        ORIGINS / 'isac-kkt/service/nested.py', ORIGINS / 'isac-kkt/service/finish.py',
        ORIGINS / 'isac-kkt/sector/sector_report.py', ORIGINS / 'isac-kkt/theory/example.py',
        ORIGINS / 'isac-kkt/sector/feasible.py', ORIGINS / 'isac-kkt/sector/brackets.py', ORIGINS / 'isac-kkt/extension/review.py',
        ORIGINS / 'isac-kkt/receiving/review_reception.py', ORIGINS / 'isac-kkt/receiving/report_receive.py',
        ORIGINS / 'isac-kkt/receiving/rounds/summary_rounds.py',
        ORIGINS / 'isac-kkt/receiving/corners/inspect_angles.py',
        ORIGINS / 'isac-kkt/receiving/corners/recheck.py',
        ORIGINS / 'isac-kkt/receiving/corners/box_report.py',
        ORIGINS / 'isac-kkt/receiving/final/settle.py',
        ORIGINS / 'isac-kkt/receiving/active/self_test.py',
        ORIGINS / 'isac-kkt/receiving/corners/independent/verify_all.py',
        ORIGINS / 'isac-kkt/receiving/coupled/verify.py',
        ORIGINS / 'isac-kkt/regeneration/combined/verify.py',
        ORIGINS / 'isac-kkt/bridge/test_bridge.py',
        ORIGINS / 'isac-kkt/bridge/bridge_results.py',
        ORIGINS / 'isac-kkt/bridge/bridge_sensitivity.py',
        ORIGINS / 'isac-kkt/bridge/continuation/test_follow.py',
        ORIGINS / 'isac-kkt/bridge/continuation/replay_follow.py',
        ORIGINS / 'isac-kkt/bridge/continuation/guard_sensitivity.py',
        ORIGINS / 'isac-kkt/bridge/continuation/gains.py',
    ],
    'two-timescale-ma': [
        MA / 'test_ma.py', MA / 'charts.py', MA / 'test_regimes.py', MA / 'regime_charts.py',
        MA / 'test_area.py', MA / 'area_charts.py', MA / 'models' / 'test_reference.py',
        MA / 'models' / 'gap_example.py', MA / 'models' / 'test_models.py', MA / 'models' / 'differences.py',
        MA / 'models' / 'test_users.py', MA / 'models' / 'test_stress.py',
        MA / 'lattice' / 'test_lattice.py', MA / 'lattice' / 'chart.py',
        MA / 'six-antenna' / 'test_six.py', MA / 'sets' / 'test_sets.py',
        ORIGINS / 'ma/test_ma_origin.py', ORIGINS / 'ma/user_policy.py', ORIGINS / 'ma/loading_controls.py',
        ORIGINS / 'ma/regeneration/test_regeneration.py', ORIGINS / 'ma/theory/verify_example.py',
        ORIGINS / 'ma/fullgrid/test_fullgrid.py', ORIGINS / 'ma/fullgrid/fullgrid_plot.py',
        ORIGINS / 'ma/restart/test_restart.py', ORIGINS / 'ma/restart/restart_report.py',
        ORIGINS / 'ma/restart/restart_plot.py',
        ORIGINS / 'ma/controls/matched_fast.py', ORIGINS / 'ma/robust/uncertainty.py',
        ORIGINS / 'ma/robust/crossover/blocks.py',
        ORIGINS / 'ma/inverse/validate.py', ORIGINS / 'ma/inverse/validate_rates.py',
        ORIGINS / 'ma/inverse/validate_gradient.py', ORIGINS / 'ma/inverse/validate_contour.py',
        ORIGINS / 'ma/inverse/limits.py', ORIGINS / 'ma/inverse/strong.py',
        ORIGINS / 'ma/inverse/comparison.py', ORIGINS / 'ma/inverse/gains.py',
        ORIGINS / 'ma/inverse/validate_orthogonal.py', ORIGINS / 'ma/inverse/multi_report.py',
        ORIGINS / 'ma/inverse/multi_charts.py',
        ORIGINS / 'ma/inverse/check_edges.py', ORIGINS / 'ma/inverse/aperture/checks.py',
        ORIGINS / 'ma/inverse/aperture/compare_designs.py',
        ORIGINS / 'ma/inverse/aperture/aperture_charts.py', ORIGINS / 'ma/inverse/aperture/exchange_limit.py',
        MA / 'finite' / 'test_order.py', MA / 'sets' / 'symmetries.py',
    ],
    'mis-communications': [
        COMM / 'test_communications.py', COMM / 'charts.py', COMM / 'preprint' / 'test_panels.py',
        MIS / 'test_aperture.py', MIS / 'curved.py', MIS / 'independent/test_independent.py', MIS / 'probability_results.py',
        MIS / 'two_rays.py', MIS / 'certify_static.py', MIS / 'comm_report.py', MIS / 'soft_min.py', MIS / 'both_links.py', MIS / 'main_communication.py',
        MIS / 'main_link_figures.py', MIS / 'travel/distances.py', MIS / 'comm_plots.py', MIS / 'bound_figure.py',
        MIS / 'communication-theory/example.py', MIS / 'communication-theory/four_cells.py',
        MIS / 'travel/joint/schedule.py', MIS / 'travel/joint/visit_products.py', MIS / 'travel/joint/visit_charts.py',
        MIS / 'regenerate/test_identity.py',
        ORIGINS / 'mis/travel/joint/interval/test_certificates.py',
    ],
}


def unique(fields):
    result = dict(fields)
    if len(result) != len(fields):
        raise ValueError('duplicate inventory key')
    return result


def inspect_files():
    manifest = json.loads((ROOT / 'MANIFEST.json').read_text('utf8'), object_pairs_hook=unique)
    if (manifest.get('schema') != 'wireless-replay-files-v3'
            or manifest.get('order') != ['bytes', 'sha256_base64'] or not manifest.get('directories')):
        raise ValueError('invalid inventory')
    checked = set()
    for folder, entries in manifest['directories'].items():
        parent = ROOT / folder
        if (parent.resolve(strict=True) != parent or not parent.is_relative_to(ROOT)
                or parent.relative_to(ROOT).as_posix() != folder or not entries):
            raise ValueError('invalid directory ' + folder)
        for name, (size, sha256) in entries.items():
            p = parent / name
            if (p.name != name or p.parent != parent or p in checked or p.is_symlink()
                    or not p.is_file() or p.stat().st_size != size
                    or base64.b64encode(hashlib.sha256(p.read_bytes()).digest()).decode('ascii') != sha256):
                raise ValueError('file differs from manifest: ' + str(p))
            checked.add(p)
    if len(checked) != manifest['count']:
        raise ValueError('wrong file count')
    print(f"Checked {len(checked)} recorded files.", flush=True)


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
    scripts[ROOT / 'coverage' / 'gallery.py'] = None
    scripts[ROOT / 'coverage' / 'findings.py'] = None
    scripts[ROOT / 'coverage' / 'rebuilds.py'] = None
    if not args.paper:
        scripts[ROOT / 'coverage' / 'test_graphics.py'] = None
        scripts[ROOT / 'test_redraw_inputs.py'] = None
        scripts[ROOT / 'value_table.py'] = None
    for script in scripts:
        subprocess.run([sys.executable, '-B', str(script)], cwd=ROOT, check=True)
    extra = ['--paper', args.paper] if args.paper else []
    subprocess.run([sys.executable, '-B', str(ROOT / 'compare_versions.py'), *extra],
                   cwd=ROOT, check=True)
    subprocess.run([sys.executable, '-B', str(ROOT / 'coverage' / 'proof_geometry.py'), *extra],
                   cwd=ROOT, check=True)
    print(f'Completed {len(scripts)} scripts for {args.paper or "all six papers"} and applicable plot checks.', flush=True)


if __name__ == '__main__':
    main()
