"""Combine three satellite factors without mixing diagnostic definitions."""
from statistics import fmean
from comparison import HERE, SINGLE, SCHEMES, LANGS, read, require, match, verify


def totals(panels):
    require(sorted(panels) == [0, 10, 20], 'three different factors')
    rows = [r for report, block in panels.values() for r in block]
    require(len({(r['case'], r['scheme']) for r in rows}) == len(rows) == 54, 'unique coordinates')
    reports = [report for report, block in panels.values()]
    out = dict(coordinates=18, designs_per_language=54,
               rates=sum(q['scalar_rates'] for q in reports),
               different_selected_ids=sum(q['selected_start_disagreements'] for q in reports),
               same_design_max_abs=max(q['max_same_design_mc_error'] for q in reports),
               separate_design_max_abs_mean=max(q['max_language_gap']['sample_mean'] for q in reports),
               paper_pass=False)
    for language in LANGS:
        group = {k: sum(r[language][k] for r in reports)
                 for k in ('passed', 'starts', 'warnings', 'qt_steps', 'phase_endpoints')}
        require(group['starts'] == 243 and out['rates'] == 108000, 'campaign dimensions')
        key = language + '_sample_mean_minus_reading'
        group['within'] = [[r['case'], r['scheme']] for r in rows if abs(r[key]) <= r['allowance']]
        group['mean_absolute_error'] = fmean(abs(r[key]) for r in rows)
        group['by_scheme'] = {}
        for scheme in SCHEMES:
            subset = [r for r in rows if r['scheme'] == scheme]
            require(len(subset) == 18, 'scheme size')
            group['by_scheme'][scheme] = dict(mean_absolute_error=fmean(abs(r[key]) for r in subset),
                                                signed_average=fmean(r[key] for r in subset),
                                                within=sum(abs(r[key]) <= r['allowance'] for r in subset))
        out[language] = group
    # A relative dual-gap diagnostic in the older one-user archive has
    # a different denominator from every compact tangent-plane record.
    separate = read(SINGLE / 'independent-check.json')['starts']
    require(len(separate) == 12, 'case 13 starts')
    out['case13_max_relative_dual_gap'] = max(z['max_abs_relative_qt_dual_gap'] for z in separate)
    gaps = []
    for i in range(1, 19):
        if i == 13:
            continue
        p = HERE / f'case-{i:02d}'
        subset = [(z['diagnostics']['max_abs_tangent_dual_gap'], i, l, z['scheme'], z['start_id'])
                  for l in LANGS for z in read(p / f'{l}.json')['records']]
        match(max(subset)[0], read(p / 'summary.json')['raw_checks']['max_gap'])
        gaps.extend(subset)
    require(len(gaps) + len(separate) == 486, 'dual diagnostic coverage')
    gap, i, lang, scheme, start = max(gaps)
    out['absolute_tangent_gap'] = dict(starts=len(gaps), max_gap=gap, case=i, language=lang, scheme=scheme, start=start)
    return out


if __name__ == '__main__':
    result = totals({db: verify(db) for db in (0, 10, 20)})
    match(result, read(HERE / 'totals.json'))
    print('Fig. 10 checked across two implementations and 18 cases,', result['rates'], 'rates')

