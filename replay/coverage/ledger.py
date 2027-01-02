"""Derive the scope of each check from its actual public evidence."""
from functools import lru_cache
from from_origins import attach
from pathlib import Path

from scope import COLUMNS, HERE, LANGUAGES, PAPERS, expected, ids, need, read, validate_isac, verify_index
from labels import COMM, SENSE, ISAC, MA, COOP, HOT
from gallery import title

FILES = {
    'cm': 'mis-communications', 'sf': 'mis-sensing-fig3', 'sc': 'mis-sensing-closed',
    'is': 'rotatable-isac', 'ma': 'two-timescale-ma', 'cp': 'cooperative-figures',
    'hi': 'hotspot-instantaneous', 'h9': 'hotspot-fig9', 'h10': 'hotspot-fig10-grid',
}
LABELS = {'K': 'checked', 'P': 'partial', 'D': 'difference', 'C': 'conditional',
          'U': 'unverified', '-': 'not applicable'}


def location(folder, name):
    if folder in FILES:
        return f'strict/validation/{FILES[folder]}-20261229/{name}'
    return f'{folder}/{name}'


class Evidence:
    def __init__(self, root):
        self.root = Path(root)
        self.read = lru_cache(None)(lambda folder, name: read(self.root / location(folder, name+'.json')))

    def rows(self):
        index = read(HERE/'sources.json')
        expected_ids = verify_index(index)
        plan = read(HERE/'isac-plan.json')
        validate_isac(plan)
        rows = []
        for key in expected():
            p, kind, n = key
            for code, language in zip(ids(key), LANGUAGES, strict=True):
                if kind == 'table':
                    result = self.table(p, language)
                else:
                    run = {COMM: self.radio, SENSE: self.sensing, ISAC: self.rotatable,
                           MA: self.movable, COOP: self.cooperative, HOT: self.hotspot}[p]
                    result = run(n, language)
                roles, metric, achieved, target, gates, note, todo, files = attach(self,key,language,result)
                need(len(gates) == len(COLUMNS) and all(c in LABELS for c in gates), code)
                need(achieved is None or isinstance(achieved, int) and achieved >= 0, 'observed')
                need(target is None or isinstance(target, int) and target > 0, 'target')
                if achieved is not None and target is not None:
                    need(achieved <= target, 'population')
                need(all([roles, metric, note, todo]) and len(files) > 0, 'metadata')
                paths = [location(*item) for item in files]
                for path in paths:
                    full = (self.root/path).resolve()
                    need(self.root.resolve() in full.parents and full.is_file(), path)
                row = dict(id=code, paper=p, kind=kind, number=n, title=title(*key),
                           language=language, evidence_type=roles, unit=metric,
                           observed=achieved, target=target,
                           **dict(zip(COLUMNS, [LABELS[c] for c in gates], strict=True)),
                           finding=note, remaining=todo, evidence=paths)
                rows.append(row)
        need([t['id'] for t in rows] == expected_ids, 'sequence')
        return rows

    def radio(self, n, l):
        native = l == 'matlab'
        counts = self.read('cm', 'checks')['groups']
        historical = self.read('cm', 'record-checks')
        other = self.read('cm','preprint/assessment')
        pages = [('cm','preprint/README.md'), ('cm','preprint/assessment.json')]
        need(len(other['rows']) == 756 and len(other['two_users']) == 9
             and sum(q['pairs'] for q in other['two_users']) == 17033, 'preprint scan')
        if n in (7, 8):
            group = str(n) + ('mat' if native else 'py')
            parts = [counts[group+'-'+method] for method in ('MIS', 'SMS')]
            starts = sum(p['starts'] for p in parts)
            need(starts == 12000 and all(t['passed'] == 6000 for t in parts), 'start count')
            need(counts['8legacy-MIS']['passed'] == 5808, 'preserve early cap')
            evidence = [('cm','checks.json'), ('cm','record-checks.json'), ('cm','README.md')]
            baseline = ('Two-element orientation is a disclosed repair. ' if n == 7 else
                        'The first Python cap left 192 misses. The extended run retains the original thresholds. ')
            note = baseline + ('All 115,200 MIS stages miss the printed row-mean criterion. '
                               if native else 'The recorded projected criterion passes. ')
            if n == 8:
                note += 'The four MIS lines differ from the figure.'
            elif not native:
                note += 'The maximum EPS difference is below 2.58e-7.'
            else:
                note += 'Same-input field checks do not establish original orientation.'
            measured = other['angles'][str(n-1)][l]
            note += f" Preprint v1 Fig. {n-1}, {measured['above']} of {measured['count']} angular values miss 1e-5."
            return ('start records', 'starts', starts, 12000, 'CKP'+('D' if native else 'C')+'K'+
                    ('D' if n == 8 else 'P'), note,
                    'Resolve the printed stopping rule and identify the original scene and element ordering.', evidence+pages)
        dims = self.read('cm','dimensions')[str(n)]
        subset = [v for v in other['rows'] if v['v1']==n-1]
        need(len(subset)==dims['configurations'], 'cross-version mapping')
        exceeded = sum(t.get('model',{}).get('excluded',False) for t in subset)
        note = (f" Preprint v1 Fig. {n-1}, {exceeded} of {len(subset)} readings exceed bounds under the stated axes."
                if n != 9 else ' Preprint v1 has 600 normalized gains. The six ratios inferred from two other plots fall outside their label intervals.')
        todo = 'Evaluate all starts per configuration and compare the published ordinate.'
        if n == 11:
            status = historical['paused']
            need(status['recorded_count'] == 15452 and status['expected'] == 576000, 'paused scope')
            return ('partial results' if not native else 'selected replay', 'starts', None if native else status['recorded_count'],
                    status['expected'], 'CPPPPU' if not native else 'CPPU'+'PU',
                    ('MATLAB re-evaluates selected designs only.' if native else
                     'One complete configuration and the prefix of the next are recorded. Processing remains paused.')
                    + note + ' Exact two-user controls are separate from the start count.',
                    'Preserve all 29 placements. Resolve the interruption before considering continuation.',
                    [('cm','record-checks.json'),('cm','matlab-f11.json'),('cm','README.md')]+pages)
        number = {9: 600, 10: 108}[n]
        need(dims['configurations'] == number and dims['starts_per_language'] == 12000*number,
             'MIS configuration budget')
        return ('configuration and bound checks', 'configurations with complete optimization', None, number,
                'CPPUKU', 'The aperture dimensions and index mapping are checked.'+note, todo,
                [('cm','dimensions.json'),('cm','configurations.json'),('cm','README.md')]+pages)

    def sensing(self, n, l):
        sc = self.read('sc', 'verification')
        plan = self.read('sc', 'settings')
        group = [i for f, _, i in plan['lookup'] if f == n]
        need(len(sc['jobs']) == len(plan['points']) == 92, 'closed forms')
        ok = sum(bool(sc['jobs'][i]['defined']) for i in group)
        closed = [('sc', 'verification.json'), ('sc', 'settings.json'), ('sc', 'README.md')]
        edition = self.read('sc','preprint/check')
        pairs = self.read('sc','pairs/summary')
        need(sum(t['now'] for t in pairs['panels'].values())==145 and pairs['revised']['coupled']==77,
             'sensing assignment checks')
        supplement = [('sc','preprint/README.md'),('sc','preprint/check.json')]
        position_files = [('sc','pairs/README.md'),('sc','pairs/summary.json')]
        need(len(edition['rows']) == 212 and len(edition['lower_envelopes']) == 17, 'v1 coordinates')
        text = ''
        if n in (2,3) or 7 <= n <= 14:
            closed += supplement
            if n in (2,3):
                beam = edition['beams']
                z = beam['closed'] if n == 2 else beam['selected']['851' if l == 'python' else '3072']
                text = f" Against preprint v1, {z['sinr_matches']} of 9 SINR labels match and the maximum gap is {z['max_sinr']:.4f} dB."
            else:
                v1 = edition['summary'][str(n-3)]
                chart = pairs['panels'][str(n-3)]
                closed += position_files
                text = (f" Preprint v1 Fig. {n-3} shares {v1['matched_designs']} settings. "
                        f"{chart['now']} of its {chart['count']} readings exceed the single-PRI limit with common positions.")
                if n in (11,12):
                    text += ' Its equal-size point exceeds the single-pattern interference bound.'
        if n == 2:
            return ('field evaluation', 'angular maps', 9, 9, 'CKK-KP',
                    'Nine closed-form patterns use provisional single-PRI noise.'+text,
                    'Bind the original angular surface and confirm receiver units.', closed)
        if n in (3, 5, 6):
            counts = self.read('sf', 'summary')[l]
            total = counts['population']
            misses = total-counts['combined_pass']
            need(total == 6000 and misses == (749 if l == 'python' else 720), 'RALM starts')
            msg = (f'{misses} starts miss a requirement or lack a certificate. ' +
                   ('The selected MATLAB design reached an inner cap.' if l == 'matlab' else
                    'The selected Python run passes its stored tests.'))
            if n in (5, 6):
                msg += ' The shared Figure 3 run is counted once.'
            return ('stored residuals', 'starts', total, 6000, 'CPPDPP' if n == 3 else 'CPPDPU', msg+text,
                    'Verify unarchived intermediate states and the original plotted values.',
                    [('sf','summary.json'), ('sf','subgates.json'), ('sf','averages.json'), ('sf','README.md')]
                    + (supplement if n == 3 else []))
        if n == 4:
            need(len(sc['pslr'][l]['peak']) == 9, 'sidelobes')
            x = self.read('sc','pslr/summary')
            need(x['starts'] == 6000 and x['probes'] == 70 and x['placement_scores_per_language'] == 18900000 and
                 x['largest_difference'] < 1e-8 and x['optimized_starts_claimed'] == 0, 'placement certificate')
            return ('fixed-phase schedules', 'optimized patterns', None, 9, 'CPPUKU',
                    'All 6,000 initial phase pairs, 25 positions and 14 smoothing levels. '
                    '70 gradient controls. Placement is optimal for each fixed input.',
                    'Run the full phase and scheduling updates with their exclusion region and regularization.',
                    closed+[('sc','pslr/summary.json'),('sc','pslr/README.md')])
        if n in (8, 10, 12, 14):
            need(len(group)-ok == int(n == 12), 'equal apertures')
            if n == 12:
                return ('earlier closed-form control', 'defined closed-form controls', ok, len(group),
                        'CDP-KU', 'The earlier single-PRI control is singular at equal widths. '
                        'The released plot uses numerical optimization for all 18 points at each gain.'+text,
                        'Retain the equal-size numerical result. No closed-form value is assigned there.', closed)
            return ('closed form', 'defined closed forms', ok, len(group),
                    'CKK-KU',
                    'Single-PRI noise. The geometry permits the closed form.' + text,
                    'Complete the optimized baseline and compare the original figure.', closed)
        note = 'The closed-form comparator is available at '+str(ok)+' of '+str(len(group))+' labels.'
        if n>=15:
            controls = self.read('sc','ris/summary')
            target_rows=[v for v in controls['rows'] if v['figure']==n]
            need(len(target_rows)==18 and controls['fine_error']<1.e-9, 'quantized RIS controls')
            closed += [('sc','ris/README.md'), ('sc','ris/bounds.csv')]
            note += ' Independent per-target phase bounds cover 18 RIS labels including finite 1-bit and 2-bit optima.'
        if n == 15:
            need(min(x['excess']for x in target_rows)>18.21, 'RIS readings')
            note += ' The 24 readouts exceed the conditional coherent bound by 11.54 to 19.91 dB.'
            note += ' The MIS limit also accounts for common positions. Static RIS limits only apply to a single shared vector.'
            closed.insert(0, ('sc','figure15.json'))
            closed += position_files
        return ('conditional calculation', 'optimized configurations', None, len(group),
                'CPPUKC' if n == 15 else 'CPPUKU', note+text,
                ('Confirm normalization and check the original RALM starts and their direct quantization.' if n >= 15 else
                 'Verify all optimization starts and their individual stopping records.'), closed)


    def rotatable(self, n, l):
        family, = (g for g in read(HERE/'isac-plan.json') if n in g['source_figures'])
        total = family['original_full_AO_jobs_per_language']
        tests = self.read('is','curves/relationships')
        limits = self.read('is','curves/limits')
        native = self.read('is','curves/matlab')
        groups = self.read('is','curves/arrays')
        need(groups['total'] == 11200 and groups['matched'] == 500 and native['geometry']['rate_count'] == 2000,
             'ISAC regenerated plan')
        need(native['identity']['misses'] == [t['misses'] for t in tests['totals']] == [0,0,0,0,16],
             'utility comparisons')
        refs = [('is','curves/README.md'), ('is','curves/readings.json'), ('is','curves/relationships.json'),
                ('is','curves/limits.json'), ('is','curves/matlab.json'), ('coverage','isac-plan.json')]
        flag = 'P'
        if n == 17:
            profiles = list(tests['tradeoff'].values())
            need(sum(t['vertices'] for t in profiles) == 106 and
                 sum(t['unsupported'] for t in profiles) == 63, 'tradeoff support')
            note = ('106 v2 markers on four curves. Under a common feasible set, 63 cannot be global maxima '
                    'at any of the 37 weights among the observed points. Local optima remain possible.')
        elif n >= 14:
            note = '16 of 66 v2 rotation triples miss the utility identity. Three shared settings also differ in utility.'
            flag = 'D'
        else:
            first = family['source_figures'][0]
            pts = [t for t in limits['fixed'] if t['first'] == first]
            need(len(pts) == 5, 'fixed BS power/size sweep')
            note = 'All 30 v2 utility identities hold within chart precision.'
            if n in (6,7,10,13):
                misses = sum(t['bridge_off_shortfall'] > 0 for t in pts)
                note += f' {misses} of five fixed-BS No-RIS readings fall below the reconstructed bridge-off NMSE bound.'
                flag = 'D'
                if n == 10:
                    note += ' The 7-antenna fixed BS with rotating RIS is also below a bank-specific lower bound.'
        gates = self.read('is','gates/summary')
        family_key=family['family']
        data=gates['panel'][family_key]
        indexed={(100*v['setting']+g,int(s)) for v in gates['indices'][family_key]
                 for s,grid in v['ids'].items() for g in grid}
        need(len(indexed)==data['slots'] and gates['new_beam_optimizations']==0 and
             max(gates['matrix_errors'])<1e-8 and gates['terminal_error']<1e-7,'equivalent designs')
        refs += [('is','gates/README.md'),('is','gates/summary.json'),('is','fixed/summary.json')]
        reused=(f" Including equivalent settings, {data['slots']} slots trace to {data['unique_states']} "
                f"direct-link endpoints, of which {data['full_distinct_states'][l]} have all stopping flags.")
        if n==17:
            q=self.read('is','weights/summary')
            v=q['total'][l]
            need(len(indexed)==212 and q['reused']==100 and q['fresh']==3600 and
                 len(q['points'])==37 and q['weights']==tests['weights'] and
                 not q['direct_curve_published'] and not q['paper_pass'],'weight endpoints')
            need(all(x[l]['blocked']==56 and x['index']==j and x['reused']==(j==18)
                     and x[l]['full']+len(x[l]['missing_full'])==100 for j,x in enumerate(q['points'])),
                 'shared channels')
            count=100*37+2*56*37
            need(count==v['slots'] and total==22200 and v['full']+2*v['blocked_full']==v['full_slots']
                 and v['full']==sum(x[l]['full'] for x in q['points']),'equivalent slots')
            refs+=[('is','weights/README.md'),('is','weights/summary.json'),('is','weights/weights.csv')]
            return ('linked settings', 'scheme-channel solutions', count, total, 'CPPDPP',
                    note+f" The extra direct baseline gives {v['full']} full stops in 3,700 returns. "
                    f"With 56 blocked channels per weight, {v['full_slots']} linked slots meet all tests.",
                    'Solve the remaining reflecting and free-BS cases. The direct baseline has no plotted trace.', refs)
        fx = self.read('is','fixed/summary')
        refs += [('is','fixed/README.md'),('is','fixed/comparisons.csv')]
        scores = [t for t in fx['scores'] if t['figure']==n]
        need(len(scores)==(1 if n>=14 else 5) and total in (3000,33000), 'fixed series coverage')
        passed=sum(t[l]['full'] for t in scores)
        matches=sum(t[l]['within'] for t in scores)
        note+=f' Fixed BS without reflection has {passed} full stops in {100*len(scores)} returns and {matches} of {len(scores)} means match.'
        if n>=14:
            return ('linked settings', 'scheme-channel solutions', len(indexed), total, 'CPPDPD',
                    note+reused+' Empty links leave the free RIS at its initial angles.',
                    'Solve the remaining rotation settings. Keep the extra BS/no RIS label separate from the five original sweep axes.', refs)
        observed={(i,6)for i in range(500)}
        if n in (3,5,7):
            states = self.read('is','diagnostics')['endpoints']
            need(len(states)==30 and sum(not r['returned']for r in states)==3,'unavailable states')
            if l=='python':
                earlier=self.read('is','earlier/summary')
                saved={(t['index'],i) for start in range(0,60,3)
                       for t in self.read('is',f'earlier/prefix-{start:02d}')
                       for i,v in enumerate(t['schemes'],1)if v['returned']}
                need(len(saved)==earlier['available_states']==285,'earlier records')
                observed.update(saved)
                refs.append(('is','earlier/summary.json'))
            observed.update((int(t['case']),t['ordinal'])for t in states if t['returned']and t['lane']==l)
            need(len(observed)==(737 if l=='python'else 505),'de-duplicate states')
            note+=f' Also includes {len(observed)-500} unique returns in the other five schemes, including retained discrepancies.'
            refs+=[('is','diagnostics.json'),('is','matlab-check.json'),('is','README.md')]
        additional=len(indexed-observed)
        observed.update(indexed)
        note+=f' The blocked paths imply {additional} more slots from fixed BS designs. These share earlier beam solves.'
        return ('returned or linked states', 'scheme-channel solutions', len(observed), total,
                'CPPDP'+('D' if matches<len(scores) else flag), note,
                'Resolve reflected paths and sectors. Verify the five remaining schemes including failed and unavailable states.', refs)

    def table(self, p, l):
        records = [r for r in self.read('tables','parameters')['source_rows'] if r['paper'] == p]
        trace = self.read('tables','comparison')[l]
        need(len(records) > 0 and trace['source_rows'] == 36 and trace['bindings'] == 39, 'satellite tables')
        return ('parameter binding', 'traced source rows', len(records), len(records), 'CKP-KP',
                'Chapter and journal parameters have distinct bindings. The two tables share a 39-value test.',
                'Obtain the external directional pattern and verify its calibration.',
                [('tables','parameters.json'), ('tables','comparison.json'), ('tables','README.md')])

    def cooperative(self, n, l):
        s = self.read('cp','summary')
        base = [('cp','summary.json'), ('cp','README.md')]
        if n == 13:
            return ('published measurements', 'historical timing bars', s['historical_timing_readings'], 36,
                    'U-U-U'+'K', 'The timing bars are transcribed from the journal.',
                    'A new platform requires its own complete timing series.', base)
        group = s['groups'][str(n)]
        count = group['points']
        need(count == [88,104,96,96,72,72,120,120,120,144,96][n-2], 'journal denominator')
        if n in (4, 5):
            need(group['users'] == 6, 'confirmed user count')
        peak = group[l+'_minus_journal']['max_abs']
        note = f'Maximum source difference {peak:.6g} in {group["quantity"].replace("_"," ")}.'
        if n in (4,5):
            note += ' Six users are confirmed.'
        if n in (11,12):
            note += ' The six-user comparison is a separate diagnostic.'
        return ('endpoint replay', 'plotted coordinates', count, count, 'CKPPKD', note,
                'Identify missing parameter or aggregation choices and recover full optimization histories.',
                [('cp','per-user.json'), *base])

    def hotspot(self, n, l):
        prior = self.hotspot_records(n, l)
        if n not in (4,8,9):
            return prior
        population = self.read('hi','population/report')
        labels = {4: ('4a','4b'), 8: ('8a','8b'), 9: ('9',)}[n]
        scope = [r for r in population['rows'] if r['panel'] in labels]
        count = len(scope)
        exceptions = sum(r['above']['simultaneous_95'] for r in scope)
        need(count == {4:60,8:85,9:35}[n] and exceptions == {4:13,8:35,9:10}[n]
             and sum(r['above']['simultaneous_95'] for r in population['rows']) == 58,
             'channel-law simultaneous bound')
        text = (f" Under the reconstructed law {exceptions} of {count} marks exceed the joint 95% "
                "ceilings for full means of 1000 independent draws, even with cooperating receivers.")
        proof = [('hi','population/README.md'),('hi','population/report.json'),('hi','population/PROOF.md')]
        return (*prior[:5],prior[5]+text,prior[6],prior[7]+proof)

    def hotspot_records(self, n, l):
        if 2 <= n <= 7:
            h = 'comparison' if l == 'python' else 'native-comparison'
            q = self.read('hi', h)
            results = q['primary']
            count = results['executed']
            limits = len(results['nonpasses'])
            need(count == 1000 and not results['physical_misses'] and not results['solver_misses'], '20 dB channel')
            need(results['limits'] == {'RGD':limits}, 'chapter cap classification')
            src = [('hi', h+'.json'), ('hi','README.md'), ('hi','reference.json')]
            if n in (4,5):
                src += [('hi','bounds.json'),('hi','BOUNDS.md')]
            mode = 'independent solves'
            todo = 'Resolve coordinates and other unreported numerical choices with the original inputs.'
            if n == 2:
                dif = max(t['maximum'] for t in q['figure2'].values())
                return (mode,'channel realizations', count, 1000, 'CKKKKD',
                        f'All three signed stops checked. Last values held for display. Largest gap {dif:.5f} bit/s/Hz.',
                        todo, src)
            if n == 3:
                timed = sum(t['N'] for t in q['figure3']['groups'].values())
                return ('elapsed time','channel realizations timed',timed,6000,'CPPPPU',
                        'Six users only. Wall time and chapter CPU time differ in scope. Separate solver environments.',
                        'Recover timing definitions and measure the five smaller user counts.',src)
            note = f'Original RGD caps at {limits} of {count} channels. The longer runs are separate. '
            ep = q['endpoints']
            if n == 4:
                z = self.read('hi','axes/results')['axes']
                panels = [z[k] for k in ('4a','4b')]
                ruled = sum(t['infeasible'] for v in panels for t in v['points'])
                matched = sum(v['comparable']for v in panels)
                above = sum(v['above']for v in panels)
                need(ruled == 1 and matched == 55, 'Figure 4 power constraints')
                ten = self.read('hi','factor-ten/summary')
                other = ten['py' if l == 'python' else 'mt']
                need(ten['samples'] == 1000 and ten['db'] == 10 and other['full'] + len(other['failed']) == 1000,'paired 10')
                matches = sum(v.get('within',False) for v in other['figure4a'].values())
                return (mode,'channel realizations',count+1000,12000,'CPPDPD',
                        note+f"Six users at both factors. At 10 dB {other['full']} full stops and {matches}/5 matching means. "
                        f'On shared PCG64 inputs {above} of {matched} comparable readings exceed bounds. One 10 dB draw at U=3 is infeasible.',
                        'Resolve the infeasible point and complete the other user settings.',
                        src+[('hi','axes/results.json'),('hi','axes/README.md'),('hi','factor-ten/summary.json'),('hi','factor-ten/README.md')])
            if n == 5:
                matches = sum(z['decision']=='overlap' for t in ep['figure5'].values() for z in t)
                return (mode,'channel realizations',count,1000,'CKKDKD',
                        note+f'{matches} of 15 sum-rate quantiles overlap the reading intervals. Fourteen readings exceed the Python sample bounds.',todo,src)
            labels = self.read('hi','factor-ten/labels')
            delta = labels['bars']['TwoStage']['to_total']['separation']
            need(labels['consistent'] == {'file':6,'caption':0} and 0.573 < delta < 0.574,'six-user sum test')
            src += [('hi','factor-ten/labels.json'),('hi','factor-ten/native-source.json'),('hi','factor-ten/README.md')]
            if n == 6:
                nbar = sum(d['within'] for d in ep['figure6']['bars'])
                return (mode,'channel realizations',count,1000,'CKKDKD',
                        note+f'{nbar} of 30 HU means within plot intervals. The two-stage bar sum is {delta:.5f} above the Figure 4b interval after both allowances.',todo,src)
            ten = self.read('hi','factor-ten/summary')
            other = ten['py' if l == 'python' else 'mt']
            need(ten['confidence']['tails'] == 192 and ten['samples'] == 1000 and
                 ten['evaluations_per_method'] == 6000 and other['full'] + len(other['failed']) == 1000,'clustered rates')
            turns = {'caption':[0,0], 'file':[0,0]}
            for label,panel in other['figure7'].items():
                need(label in ('7a','7b') and set(panel)=={'10','20'}, 'labels')
                for value in panel.values():
                    need(sum(len(r) for r in value['cdf'].values()) == 12, 'quantile readings')
                    nums = turns[value['assignment']]
                    nums[0] += value['overlap']
                    nums[1] += value['excluded']['population']
            c,f = turns['caption'],turns['file']
            return (mode,'channel realizations',count+1000,2000,'CKKDKD',
                    f"All stops pass on {other['full']} draws at 10 dB and {count-limits} at 20 dB. "
                    f"By caption and file name {c[0]} and {f[0]} of 24 quantiles overlap. "
                    f"Simultaneous 95% bounds exclude {c[1]} and {f[1]} population readings with channels as clusters. "
                    "Six of six legend means match Figure 4 by file label, zero by subcaption.",
                    'Resolve the labels and source inputs, including the handling of capped runs.',
                    src+[('hi','factor-ten/controls.json'),('hi','factor-ten/summary.json'),('hi','user-readings.json'),('hi','axes/results.json')])
        if n == 8:
            z = self.read('hi','axes/results')['axes']
            panels = [z[k] for k in ('8a','8b')]
            count = sum(len(v['points'])for v in panels)*1000
            ruled = sum(t['infeasible']for v in panels for t in v['points'])
            above = sum(v['above']for v in panels)
            eligible = sum(v['comparable']for v in panels)
            need(ruled==517 and eligible==55, 'Figure 8 power constraints')
            shared = self.read('h9','aperture/shared12')
            lane = 'py' if l == 'python' else 'mt'
            need((shared['users'],shared['db'],shared['elements']) == (6,12,28000) and
                 shared['returned_per_language'] == 1000 and len(shared['distinct_readings']) == 3 and
                 shared['fresh_solves'] == 0, 'shared 12 dB setting')
            return ('rate bounds','shared channels tested',count,17000,'CKDPKD',
                    f"{ruled} shared draws exceed the protected power budget. {above} of {eligible} comparable readings exceed upper bounds. "
                    f"Panel a uses the 1000 Figure 9 results at 12 dB, {shared['matches'][lane]} of 5 agree. Panel b repeats AO20.",
                    'Resolve infeasible samples and compare the other optimizer settings.',
                    [('hi','axes/results.json'),('hi','axes/README.md'),('hi','reference.json'),
                     ('h9','aperture/shared12.json'),('h9','aperture/README.md')])
        if n == 10:
            rows = self.read('h10','totals')
            item = rows[l]
            need(rows['coordinates'] == 18 and item['starts'] == item['passed'] == 243, 'journal grid')
            need(rows['designs_per_language'] == 54 and rows['rates'] == 2*54*1000,'paired rates')
            note = (f"54 designs with 1000 rates each. {item['warnings']} solver precision warnings. {len(item['within'])} of 54 means fall "
                    'within reading allowances for the +3 dB / terrestrial 0 dB control. Table I also lists −3 dB / terrestrial 20 dB for LoS. See fig10/ for that comparison.')
            return ('independent solves', 'starts', item['starts'], 243, 'CKKCKD', note,
                    'Resolve reference discrepancies and the external antenna and channel assumptions.',
                    [('h10','totals.json'), ('h10','README.md'), ('h10','METHODS.md')])
        if n == 9:
            legacy = self.read('h9','completed')
            prefix = self.read('h9','results-8000')['summary']
            data = self.read('h9','aperture/summary')
            lane = 'py' if l == 'python' else 'mt'
            now = data[lane]
            series = now['series']
            need(legacy['completed'] == 1000 and prefix['saved'] == 279 and
                 now['new_rows'] == 7000 - (1279 if lane == 'py' else 0), 'prior aperture controls')
            need([r['elements'] for r in series] == list(range(4000,28001,4000)) and
                 all(r['completed'] == 1000 and r['passed'] + len(r['nonpasses']) == 1000 for r in series)
                 and now['completed'] == sum(r['completed'] for r in series) == 7000 and
                 now['passed'] == sum(r['passed'] for r in series) and
                 now['matches'] == sum(r['matches'] for r in series), 'element sweep')
            upper = self.read('hi','bounds')['report']['figures']['12']
            count = sum(s['outside'] for panel in upper for s in panel['methods'].values())
            native = self.read('h9','aperture/native-ceilings')
            need(count == 35 and native['samples'] == 1000 and len(native['panels']) == 7
                 and native['outside'] == sum(m.get('beyond',False)
                       for r in native['panels'] for m in r['methods'].values()), 'aperture bounds')
            return ('independent solves','channel realizations',now['completed'],7000,
                    'CKKDKD' if now['passed'] < 7000 else 'CKKKKD',
                    f"{now['passed']} of 7000 satisfy stopping tests. {now['matches']} of 35 readings agree. "
                    f"{count} exceed PCG64 ceilings and {native['outside']} exceed Twister ceilings. "
                    "The two independent streams are paired across aperture sizes within each language.",
                    'Resolve discrepancies in the chapter inputs, sample population and capped runs.',
                    [('h9','aperture/summary.json'), ('h9','aperture/README.md'), ('h9','aperture/SOLVERS.md'),
                     ('h9','aperture/native-ceilings.json'), ('h9','aperture/shared12.json'), ('h9','completed.json'),
                     ('h9','matlab-replay.json'), ('h9','README.md'), ('hi','BOUNDS.md'), ('hi','bounds.json')])
        return ('source record', 'complete figures', None, 1, 'CUUUUU',
                'No complete result for the full setting is established here.',
                'Bind the full original workload and verify intermediate states and reference values.',
                [('coverage','sources.json')])


    def movable(self, n, l):
        todo = 'Identify original geometry and scattering inputs and compare under the original averaging convention.'
        docs = ('ma','README.md')
        if n in (3,4):
            entries = self.read('ma','trajectories')['comparison']
            scope = [e for e in entries if e['lane'] == l and e['figure'] == n and e['shift'] == 0]
            need(len(scope) == 4, 'MRT/ZF trajectories')
            return ('saved histories', 'geometries', 200, 200, 'CKPKKD',
                    'Two Rician factors. The initial state and accepted-sweep alignment are separate comparisons.',
                    todo, [('ma','trajectories.json'), docs])
        if n in (5,6):
            points = [z for z in self.read('ma','power-rows') if z['lane'] == l and z['figure'] == n]
            need(len(points) == 45, 'power points')
            peak = max(abs(z['signed']) for z in points)
            slots = 100*len(set(z['dbm'] for z in points))
            need(slots == 900, 'power counts')
            return ('saved results', 'geometries', slots, 900, 'CKKKKD',
                    f'Five schemes at nine powers. The largest source error is {peak:.6f} bit/s/Hz.',
                    todo, [('ma','power-rows.json'), docs])
        if n <= 12:
            count = {7:1100,8:1100,9:1800,10:1800,11:1200,12:1200}[n]
            prefix = f'fig{n:02d}/'
            custom = n in (9,10,12)
            stem = prefix + ('area-checks' if custom else 'checks')
            if not (self.root/location('ma', stem+'.json')).is_file():
                if n == 10:
                    return ('single geometry', 'geometries', 1, count, 'CPPPPU',
                            'A full-length paired example is available.', 'Complete the remaining labels.',
                            [('ma',prefix+'first-summary.json'), docs])
                return ('source record', 'geometries', None, count, 'CUUUUU',
                        'A complete sweep is not yet in this release.', 'Verify all labels and both languages.',
                        [('coverage','sources.json')])
            s = self.read('ma',stem)
            if custom:
                need(not s['numerical_misses'] and s['fixed_caps'] == 0, 'area exits')
                observed = s['paired_geometries']
                docs = ('ma','AREA.md')
            else:
                observed = s['historical'] + s['fresh']
            need(count == observed, 'MA geometry count')
            stats = s['graphic_errors'][l]
            peak = stats['maximum_absolute_error']
            files = [('ma', stem+'.json'), docs]
            detail = f"{stats['count']} published ordinates. Peak difference {peak:.6f} bit/s/Hz."
            if n == 10 and l == 'matlab':
                z = self.read('ma', prefix+'recovery')
                recovery = z['independent_verification']
                need(not z['producer_success'] and z['producer']['stop_reason'] == 'time_limit'
                     and len(recovery['records']) == 100 and not recovery['misses'], 'independent recovery')
                files.append(('ma', prefix+'recovery.json'))
                detail += ' The process for 100–199 timed out after output. All 100 rows passed a separate audit.'
            if n == 12 and l == 'matlab':
                z, = self.read('ma',prefix+'recovery')
                rec = z['independent_verification']
                need(not z['producer_success'] and z['producer']['exception'] == '0xc0000374'
                     and (rec['begin'],rec['end']) == (930,958) and len(rec['records']) == 28
                     and not rec['misses'] and rec['total_coordinates'] == 92616, 'preserved MATLAB failure')
                files.append(('ma', prefix+'recovery.json'))
                fpa, = self.read('ma',prefix+'fixed-recovery')
                need(not fpa['producer_success'] and not fpa['misses'] and fpa['matlab_samples'] == 177000
                     and (fpa['begin'],fpa['end']) == (900,959),'fixed-array recovery')
                files.append(('ma',prefix+'fixed-recovery.json'))
                detail += (' Two MATLAB exits failed. Independent checks cover 28 mobile rows (930–957)'
                           ' and 59 fixed-array rows (900–958).')
            if n == 12:
                outlier = self.read('ma', 'models/gap-1147')
                row = outlier['pairs']['python/matlab']
                need(row['worst'] > 2.e-5 and row['index'] == 773 and row['above_1e_6'] == 687
                     and outlier['stats']['sweeps'] == 601, 'largest ZF sample difference')
                files.append(('ma','models/gap-1147.json'))
                detail += (' At geometry 47, eight antennas and seven users, 687 ZF samples differ'
                           ' by more than 1e-6 bit/s/Hz. A third scalar run is reported separately.')
            return ('matched designs', 'geometries', observed, count, 'CKKKDD' if n == 12 else 'CKKKKD',
                    detail, todo, files)
        return self.later_antenna(n, l)

    def later_antenna(self, n, l):
        count = 300 if n < 17 else 10200 if n <= 18 else 1600 if n == 19 else 1000
        files = [('coverage','sources.json')]
        if (self.root/location('ma', 'models/vectors.json')).is_file():
            files.insert(0,('ma','models/vectors.json'))
        if n in (19,20):
            folder = f'sets/fig{n}'
            grid = self.read('ma',folder+'/summary')
            antennas = 4 if n == 19 else 6
            control = f'finite/summary-{antennas}'
            bank = self.read('ma',control)['comparison']
            axes = list(range(3,19 if n == 19 else 13))
            modes = ('MRT','ZF')
            need(grid['N'] == bank['N'] == antennas and grid['axes'] == axes and
                 grid['geometries'] == count == len(axes)*100 and grid['draws_per_lane'] == count*2000
                 and grid['covered_per_mode'] == 100*sum(grid['feasible']), 'grid coverage')
            need(bank['geometry'] == 0 and bank['grid'] == 3 and bank['maximum_mean_gap'] < 1e-8 and
                 bank['permutations'] == (3024 if n == 19 else 60480)
                 and bank['draws'] == bank['permutations']*2000, 'ordered sample comparison')
            kinds = self.read('ma','sets/symmetries')[str(antennas)]
            if n == 20:
                six = self.read('ma','six-antenna/summary')
                need(six['continuous_samples_per_lane'] == 2*100*1000 and
                     six[l]['movement'] == grid['continuous'][l], 'six-antenna continuous benchmark')
                files.append(('ma','six-antenna/summary.json'))
            choices = []
            for m in modes:
                both = grid['comparison'][m]
                row = grid[l][m]
                agree = sum(both['matches'])
                need(sum(kinds[m]['counts'].values()) == count and kinds[m]['counts']['same'] == agree,
                     'grid symmetry classification')
                need(len(row['points']) == len(both['matches']) == len(axes) and
                     0 < agree < count and 0 <= both['max_aligned_gap'] < 1e-8 and
                     0 <= both['max_statistical_cost'] < 1e-8 and 0 <= row['maximum_sample_error'] < 1e-8
                     and (n == 20 or grid['continuous'][l][m]['geometries'] == 100) and
                     row['maximum_plot_gap'] > .1, 'grid comparison')
                choices.append(f"{m} {agree}/{count} sets agree, largest grid discrepancy "
                               f"{row['maximum_plot_gap']:.6f} bit/s/Hz")
            return ('statistical ranking','geometries',count,count,'CKKKDD',
                    '. '.join(choices) + f". At D = 3, geometry 0, {bank['permutations']:,} "
                    "ordered placements are also ranked by their mean on the same 1,000 realized draws.",
                    'Identify the original selection objective, tie policy and input bank. Only one grid and geometry '
                    'have a complete ordered sample comparison.',
                    [('ma',folder+'/summary.json'),('ma','sets/README.md'),('ma','sets/PROOF.md'),
                     ('ma',control+'.json'),('ma','finite/README.md'),('ma','sets/symmetries.json')]+files)
        if n <= 16:
            base = n + n % 2
            folder = f'models/pair{base}'
            if (self.root/location('ma', folder+'/summary.json')).is_file():
                data = self.read('ma', folder+'/summary')
                mode = 'MRT' if n % 2 else 'ZF'
                rec = data['decisions'][l][mode]
                need(data['base'] == base and rec['geometries'] == count
                     and rec['evaluations'] == 2000*rec['states'] and len(rec['worst']) == 2
                     and 0 <= data['max_equivalence'] < 1e-8 and 0 <= data['max_cross_mean'],
                     'correlated channel evaluation')
                worst = [v['maximum'] for v in rec['worst']]
                need(min(worst) > .1, 'unresolved reference discrepancy')
                extra = []
                changes = ''
                cross = 'K'
                if base == 14:
                    records = [folder+f'/differences-{v}' for v in (5,10,15)]
                    details = [t for path in records for t in self.read('ma',path)['examples'] if t['mode'] == mode]
                    if details:
                        cross = 'D'
                        changes = f' {len(details)} cases exceed 1e-6 on a terminal draw. Scalar controls are separate.'
                        extra = [('ma', path+'.json') for path in records]
                return ('paired scattering models', 'geometries', rec['geometries'], count, 'CKKK'+cross+'D',
                        f"{mode}, {rec['states']:,} states and {rec['evaluations']:,} rates for two models. "
                        f"With initialization at tick 1 the maximum difference is {worst[0]:.6f} bit/s/Hz. "
                        f"With the first completed sweep it is {worst[1]:.6f}. Stopped designs are held fixed."+changes,
                        'Identify the original input bank and averaging convention.' +
                        (' Resolve the dimension mismatch in the analytical ZF expression.' if mode == 'ZF' else ''),
                        [('ma', folder+'/summary.json'), ('ma', folder+'/README.md'),
                         ('ma','models/SCATTERING.md')]+files+extra)
            item = 'Evaluate both channel models on every accepted position.'
        elif n <= 18:
            name = 'users' if n == 17 else 'stress'
            data = self.read('ma', 'models/'+name)
            groups = data['arrays']
            need(data['figure'] == n and [t['N'] for t in groups] == [4,6] and len(data['levels']) == 51 and
                 sum(t['coordinates'] for t in groups) == count and not data['paper_pass'], 'position error coverage')
            rows = [r for t in groups for r in t['curves'][l].values()]
            draws = sum(t['draws_per_language'] for t in groups)
            need(draws == 20400000 and len(rows) == 4 and all(len(r['mean']) == 51 for r in rows), 'rate samples')
            peak = max(r['largest_difference'] for r in rows)
            need(peak > 0.1, 'reference comparison')
            if n == 17:
                checks = [r['checks_over_positive_levels'] for r in rows]
                need(all(c['max_gap_ratio'] <= 1 and c['max_primal_ratio'] <= 1 and
                         c['sample_error'] < 1e-8 and c['sweeps'] <= 10000 for c in checks), 'redesign audit')
                moves = sum(c['total_moves'] for c in checks)
                paired = max(t['positive_level_draw_gap_bound'] for t in groups)
                kind = 'estimated user positions'
                gaps = self.read('ma','models/user-gaps')['rows']
                need(all(t['maximum_same_position'] < 1e-8 for t in gaps), 'matched terminal controls')
                changed = [t for t in gaps if t['between'] > 1e-6]
                gates = 'CKKK' + ('D' if changed else 'K' if paired <= 1e-6 else 'P') + 'D'
                note = (f'{moves:,} coordinate updates for positive levels, evaluated on true channels. '
                        f'{sum(t["count"] for t in changed)} paired draws exceed 1e-6 across '
                        f'{len(changed)} independently optimized terminal pairs. ')
                files.extend([('ma','models/user-gaps.json'),('ma','models/user_gap.py')])
                todo = 'Check the original location-error distribution and geometry bank.'
            else:
                need(all(t['same_position_rate_error'] < 1e-8 for t in groups), 'disturbed receivers')
                paired = max(t['paired_draw_gap'] for t in groups)
                outside = sum(sum(r['either']) for r in rows)
                need(outside > 0, 'post-motion stress')
                kind = 'antenna offsets'
                gaps = self.read('ma','models/motion-gaps')['rows']
                need(all(t['same_location']<1e-8 for t in gaps), 'same disturbed position')
                gates = 'CKD-' + ('D' if gaps else 'K' if paired <= 1e-6 else 'P') + 'D'
                note = (f'{outside:,} of 20,400 realized arrays violate a box or separation limit. No clipping. '
                        f'{sum(t["count"] for t in gaps)} paired draw differences exceed 1e-6. ')
                files.extend([('ma','models/motion-gaps.json'),('ma','models/motion_gap.py')])
                todo = 'Check the original handling of boundary violations and the commanded versus realized positions.'
            return (kind, 'geometries', count, count, gates,
                    note + f'{draws:,} rates including shared zero. Largest reference difference {peak:.6f} bit/s/Hz.',
                    todo, [('ma','models/'+name+'.json'), ('ma','models/POSITIONS.md')]+files)
        return ('source record', 'geometries', None, count, 'CUUUUU',
                'The full numerical population is unverified here.', item, files)

