"""Add separate source-based studies while preserving every original population."""
from labels import HOT,COMM,SENSE,MA,ISAC,COOP
from scope import need


def attach(db,key,language,row):
    p,kind,n=key
    mode,unit,count,total,gates,note,todo,files=row
    paths=[]
    extra=[]
    if p==HOT and kind=='figure':
        folder='origins/hotspot'
        if n==10:
            a=db.read(folder,'statistical')['totals']
            b=db.read(folder,'checks')
            need(sum(r['match']for r in a.values())==50 and sum(r['available']for r in a.values())==51,
                 'recovered scoring')
            need(b['python']['attempts']==4950 and b['python']['passes']==4948
                 and b['matlab']['states']==165 and b['matlab']['trials']==165000,'corrected downlink')
            mode_extra=('4948 of 4950 starts met the revised stops.' if language=='python'else
                        'Independently evaluated 165 designs on 165000 channel trials.')
            extra.append('On the recovered layouts, 50 of 54 historical scores agree including 18 new direct controls. '+mode_extra)
            paths.extend(['README.md','historical.svg','corrected.svg','checks.json'])
            todo='Keep the three missing AO returns and the unresolved U=3 zero-dB reading separate from the receiver correction.'
        elif n in (2,4,5,8,9):
            a=db.read(folder,'instant')
            need(a['files']==174 and a['beams']['linked']==148 and a['numeric_matches']==47,'instantaneous archive')
            tag,chart={
                2:('7 of 10 available archive iteration readings agree.','cdf'),
                4:('The separate saved layouts use Rician ratios 15 and 99. Distinct history means match 47/48 readings.','users'),
                5:('The historical samples give 4/12 matching quantiles with different sample counts per method.','cdf'),
                8:('Recovered powers of two give 35/36 and 7/18 matching means on the available series.','sweeps'),
                9:('A separate 20-cell archive counts elements over the whole surface. Only ordinal comparisons are shown.','sweeps')
            }[n]
            extra.append(tag)
            paths.extend(['HISTORY.md',chart+'.svg'])
    if p==COOP and kind=='figure':
        folder='origins/coop'
        a=db.read(folder,'summary')
        b=db.read(folder,'matlab-standalone')
        need(a['ordinate_count']==1128 and sum(g['base']['n'] for g in a['differences'].values())==1128,
             'cooperative readings')
        need(b['points']==314 and b['methods']==3724 and b['aspect']['points']==96 and
             b['aspect']['methods']==192,'six-user downlink')
        new='updated/'
        u=db.read(folder+'/updated','audit')['groups']
        native=db.read(folder+'/updated','native')
        for tag,size in [('multi',960),('single',192)]:
            t=u[tag]
            need(t['endpoints']==native[tag]['methods']==size and not t['unresolved_selections']
                 and max(t['largest_power_fraction'],t['largest_gt_fraction'])<=1.000001
                 and max(native[tag]['standalone'])<5.e-4,'independent signed-angle controls')
        paths.extend([new+f'figure-{n:02d}.svg',new+'README.md',new+'audit.json',new+'native.json',
                      new+('clock-summary.csv' if n==13 else 'curves.csv'),
                      f'figure-{n:02d}.svg','README.md'])
        if n in (2,3,4,5):paths.extend([new+'continuation.csv',f'continuation/figure-{n:02d}.svg','continuation/README.md'])
        if n!=13:
            extra.append('Revised figures use signed directions and new six-terminal solutions. '
                         'MATLAB evaluated 1152 designs independently.')
        else:extra.append('The revised timing study adds 120 groups of calls on the current host.')
        if n==13:
            g=db.read(folder,'grouped')
            reps=[z for q in g['measurements'] for v in q['methods'].values() for z in v['groups']]
            need(len(reps)==90 and min(min(z['wall_s'],z['cpu_s'])for z in reps)>=.5,'timer resolution')
            extra.append('The six-user Python study adds 90 groups, each spanning at least 0.5 s on both clocks. The results describe this host.')
            paths.extend(['grouped.json','timings.json'])
            todo='Keep grouped wall and CPU times separate from the historical host timings.'
        else:
            paths.extend(['comparison.csv','summary.json','SOURCES.md'])
            if language=='python':
                u=a['differences'][str(n)]
                units='bit/s/Hz'if n==12 else 'linear SINR'
                extra.append(f"The six-user study covers {u['base']['n']} readings. Mean absolute errors in {units} "
                             f"are {u['base']['mean']:.5g} on recovered angles and {u['signed']['mean']:.5g} on signed angles.")
            else:
                paths.append('matlab-standalone.json')
                extra.append('A separate six-user MATLAB replay evaluates 3,724 designs on 314 settings and 192 alternative single-satellite controls.')
            if n in (11,12):
                checks=a['aspect']['single_only'][str(n)]['AP-AO base_wide']
                need(checks['n']==(48 if n==11 else 24) and checks['peak']<.001,'aperture ablation')
                extra.append(f"With a 4 by 12 single-satellite array, all {checks['n']} adaptive readings agree within 0.001.")
                paths.append('aperture.svg')
                todo='Keep both aspect ratios. The recovered four-row sweep is evidence for a candidate layout.'
            elif n not in (4,5):
                todo='The six-user interpretation is confirmed for Figures 4 and 5. Other panels are conditional on retaining that layout.'
    if p==MA and kind=='figure':
        folder='origins/ma'
        chart=('convergence','power','factor','area','users','spatial','spatial','position','grid')[(n-3)//2]
        paths.extend([f'plots/{chart}.svg',f'curves/fig{n:02d}.csv',f'tables/fig{n:02d}.csv','GUIDE.zh.md','PROVENANCE.md'])
        extra.append('The separate revised series uses computed rates. The comparison table preserves the earlier estimator and labels each reference.')
        summary=db.read(folder,'comparisons')[str(n)]['all']
        need(summary['data']>=summary['count']>0 and summary['maximum']>=summary['mean_absolute']>=0,
            'movable-array readings')
        if language=='python':
            q=summary
            extra.append(f"The recovered-input experiment has {q['data']} numerical entries. "
                f"On the {q['count']} with readings, mean absolute error is {q['mean_absolute']:.5g} "
                f"and the maximum is {q['maximum']:.5g} bit/s/Hz.")
            paths.append('comparisons.json')
        else:
            a=db.read(folder+'/checks','matlab-historical')
            b=db.read(folder+'/checks','matlab-refined')
            c=db.read(folder+'/checks','matlab-controls')
            need(a['n']==136 and b['n']==100 and c['grid_scores']==26000 and c['grid_error']<1.e-9,
                 'movable-array controls')
            if n<13:
                extra.append('The MATLAB audit of the recovered arrays covers 136 historical and 100 revised designs across settings, separately from these original counts.')
                paths.extend(['checks/matlab-historical.json','checks/matlab-refined.json'])
            elif n>=19:
                extra.append('The additional MATLAB test covers 26,000 grid scores across both antenna counts.')
                paths.append('checks/matlab-controls.json')
            else:
                extra.append('Separate numerical controls check the channel law, position constraints and power. Each control has its own scope.')
                paths.extend(['checks/matlab-law.json','checks/matlab-controls.json'])
        if n in (3,4,5,6,11,12):
            paths.append('plots/validation.svg')
            todo='Keep the recovered 50 by 10 estimator separate from held-out layouts and 1,000 new slots per geometry.'
        if n in (19,20):
            paths[:0]=[f'fullgrid/fig{n}.svg',f'fullgrid/fig{n}.csv','fullgrid/README.md',
                        'fullgrid/METHOD.md','fullgrid/ordering.csv','fullgrid/ordering.svg']
            extra.append('The new primary grid series searches all feasible unordered site sets on 50 layouts per resolution, '
                         'ranking the statistical objective. It evaluates 10 original and 1,000 fresh draws per layout. '
                         'The reference differences above belong to the earlier series.')
            todo='Keep statistical grid optima distinct from the best realized rates on a finite set of labeled channels.'
    if p==ISAC and kind=='figure':
        folder='origins/isac'
        paths.extend([f'charts/revised-{n:02d}.svg','revised.csv','REVISED.md',f'charts/paper-{n:02d}.svg',f'charts/reuse-{n:02d}.svg',
             'weights.csv' if n==17 else 'panels.csv','RESULTS.md','METHOD.md'])
        extra.append('The revised curves add a search through feasible designs on the same channel, scored under the receiving utility.')
        extended='origins/isac-polish'
        fresh=db.read(extended,'summary')['all']
        need(fresh['n']==16210==fresh['stops']+fresh['caps']+fresh['stalls'] and fresh['stops']==15609,
             'added search budget')
        files=[*files,*[(extended,s)for s in ('RESULTS.md','axes.csv','rescan-axes.csv','summary.json')]]
        extra.append('Additional tests refine all 16,210 transferred states and rescore feasible candidates after refinement.')
        a=db.read(folder,'statistics')['stops']['main']
        b=db.read(folder,'matlab')['main']
        need(a['n']==39000==a['joint_stop']+a['joint_cap']+a['joint_stall'] and
             b['checked']==450 and b['count']==45000,'ISAC study populations')
        if language=='matlab':
            extra.append('In a separate experiment MATLAB independently re-evaluates all 45,000 main and rear-response designs. A portable subset covers one draw per configuration.')
            paths.extend(['matlab.json','native_review.m'])
        else:
            if n==17:
                extra.append('The new trade-off sweep covers 37 weights for each of six designs, with and without sharing feasible candidates.')
            else:
                v,=[x for x in db.read(folder,'agreement')if x['figure']==n]
                need(v['figure']==n and v['n']>0,'reference order')
                extra.append(f"On {v['n']} preprint readings, the new independent means have absolute error {v['mae'][1]:.5g} on average. "
                    f"{v['in_reading_band'][1]} fall in the narrow digitization bands.")
                paths.append('agreement.json')
            if n in (8,9,10):
                extra.append('The archived fixed-array, fixed-RIS values reproduce five separate readings here using the first 100 draws.')
                paths.append('historical.json')
        todo='Keep the independent designs, feasible transfers and archived fixed-array results distinct. A residual stop alone cannot validate an ordinate.'
    if p==ISAC and kind=='figure':
        paths.extend([f'charts/final-{n:02d}.svg','rescanned.csv','FINAL.md'])
        summary=db.read('origins/isac-polish','rescan')
        need(summary['other_after']==7121 and summary['comparisons']==1086151,'compatible solutions')
        extra.append('The fourth stage adds a comparison of compatible designs after refinement. Search effort depends on the setting.')
    if p==HOT and kind=='figure':
        folder='origins/hotspot'
        paths.extend([f'figures/fig{n:02}.svg',f'figures/fig{n:02}.csv','INSTANT.md'])
        if n==10:
            limits=[r for d in (0,10,20)for r in db.read(folder,'common-limit-'+str(d))]
            need([(t['db'],t['U'])for t in limits if t['profiles']['requested']['feasible']]==[(20,6)],'simultaneous service')
            need(len(limits)==18 and all(t['profiles']['common']['feasible']for t in limits),'threshold control')
            w=db.read(folder,'case13-geometry')
            need(len(w)==8 and w['AAA']['lower']>10**.3>w['BBB']['upper'],'case 13 geometry control')
            paths.extend(['figures/statistical-pairs.csv','focused.svg','focused.csv','CASE13.md',
                          'case13-geometry.csv','frame-rates.svg','frame-rates.csv','reliable.svg','reliable.csv',
                          'network.svg','network.csv','statistical.csv','RELIABILITY.md','SERVICE.md','PHASES.md',
                          'orthogonal/README.md','diagonal.svg','diagonal-effects.csv','sixth-paired.csv'])
            extra.append('The new 100 W service test admits 1/18 for simultaneous +3 dB on the recovered array. '
                         'The separate beam-centre reconstruction admits 18/18. Scheduling changes the service obligation.')
            todo='Separate the channel geometries, active time, average-power ratios and outage criteria. Keep the unresolved historical points visible.'
        else:
            paths.append('CHANNELS.md')
            if n in (4,8,9):paths.append('figures/instant-pairs.csv')
            if n==3:
                extra.append('Current timings compare implementations on one host. They cannot recover the original hardware and solver timings.')
                todo='Compare the measured costs per update as well as the achieved rate and stopping condition.'
            else:
                extra.append('The new curves use 1,000 paired instantaneous channels per setting in a 100 W model. '
                             'Recovered 25 W layouts and archive returns remain separate.')
                if n==9:paths.append('plate-labels.csv')
            if n in (4,8,9):
                paths.append('nullspace/README-zh.md')
                for tag in {4:['4a','4b'],8:['8a','8b'],9:['9']}[n]:
                    paths.append('nullspace/projection-'+tag+'.svg')
            if n==4:
                paths.extend(['nullspace/README.md','rounding/README.md','rounding/portfolio.svg','rounding/portfolio.csv'])
            if n==2:
                paths.extend(['rounding/README.md','rounding/selector.svg','rounding/trajectory.csv','rounding/paired.csv'])

    if p in (COMM,SENSE) and kind=='figure':
        folder='origins/mis'
        stem='comm'if p==COMM else 'echo'
        paths.extend([f'figures/{stem}-{n:02}.svg',f'figures/{stem}-{n:02}.csv','MODEL.md'])
        if p==COMM:
            paths.extend(['LINKS.md','LINK_MODEL.md'])
            if n==10:paths.append('PROBABILITY.md')
            extra.append('The revised aperture study uses the recovered steering convention and linear SNR. '
                         'For each physical configuration it compares feasible outcomes of two solvers and re-evaluates every discrete position.')
            if n==9:todo='Use rectangular positions consistently. A stationary-aperture bound compares the effect of motion at fixed aperture geometry.'
            if n==11:todo='Retain all admissible positions and distinguish additional solver effort from a change of steering convention.'
        else:
            paths.extend(['ECHO.md','ECHO_MODEL.md'])
            if n in (2,3):paths.append(f'figures/echo-{n:02}-recovered.svg')
            if n>=7:paths.append('power-summary.csv')
            if n==4:
                extra.append('A separate peak-sidelobe study checks the 60 by 60 grid and the continuous angular domain.')
                todo='Distinguish the sampled objective, smooth surrogate and certified interval for continuous sidelobe power.'
            else:
                extra.append('The new physical comparison separates the single-PRI convention from a recovered coefficient 20 dB larger.')
                if n in (3,5,6):todo='Keep individual endpoints, ensemble averages and the retained trajectory distinct. Single-PRI normalization remains provisional.'
                if n>=7:todo='Report both normalizations and retain the fixed-aperture controls. Distinguish numerical simulations from unavailable measurements.'

    if p==COOP and kind=='figure':
        primary='propagation/'
        check=db.read('origins/coop/propagation','audit')
        native=db.read('origins/coop/propagation','native')
        transfer=db.read('origins/coop/propagation','transfer')
        need(check['profile']=='sphere'and check['rows']==1360 and
             all(not h['uncertified_power']and max(h['max_power_ratio'],h['max_gt_ratio'])<=1.000001
                 for h in check['groups'].values()),'forward wave model')
        need(all(native[tag]['endpoints']==1152 and max(native[tag]['maxima'])<1.e-6
                 for tag in ('sphere','scalar','center')),'Cartesian propagation')
        need(transfer['wins']=={'held':0,'active_update':264,'fresh':360},'phase transfer controls')
        wave=[f'figure-{n:02d}.svg','REPORT.zh.md','README.md','MODEL.md','audit.json','native.json']
        if n==13:
            wave.extend(['clock-summary.csv','clock-pairs.csv','three-starts.svg'])
            paths.extend('clock9/'+f for f in ('README.md','figure-13.svg','clock-summary.csv','clock-pairs.csv','three-starts.svg'))
            extra.append('The 10/9 dB timing trial follows the caption. The earlier 10/10 dB trial is a separate control. Both interleave one and three starts and record CPU and wall time.')
        else:
            wave.extend(['curves.csv','transfer.svg','transfer.csv','impact.svg','orbit-weights.csv'])
            extra.append('The primary comparison solves the forward propagation model from scratch with a spherical terminal hop. '
                         'Independent path and fixed-control comparisons quantify geometric sensitivity.')
            if n in (2,3,4,5):
                wave.extend(['adjacent.csv',f'adjacent-{n:02d}.svg',f'retained-{n:02d}.svg'])
        if n in (4,5):
            paths.extend(['polish/README.md','polish/results.csv','polish/paths.csv','polish/summary.json',
                          'polish-figures/README.md',f'polish-figures/figure-{n:02d}.svg',
                          f'polish-figures/figure-{n:02d}.csv','polish-figures/audit.json'])
            extra.append('A separate experiment refines the phases from several designs, solves the power problem at each step and compares the attained value with fixed-phase upper bounds for all inputs.')
        paths.extend(primary+f for f in wave)
    if p==ISAC and kind=='figure':
        final='origins/isac-kkt'
        z=db.read(final,'audit')
        stats=z['statistics']['all']
        need(sum(stats['termination'].values())==39000 and z['native']['checked']==39000,
             'joint physical replay')
        here=['README.md',f'charts/joint-{n:02d}.svg','coordinates.csv','audit.json',
              'settings.csv','selection.csv','selected/probes.csv','selected/README.md','selected/probes.json',
              'extension/figure_comparison.csv','extension/challenge.json','extension/README.md','extension/progress.svg']
        if n in (3,5,7,17):
            here+=['service/service.svg','service/service.csv','service/README.md','service/nested.csv',
                   'service/margin.csv','service/margin.svg','service/margin.json','service/margin-check.json',
                   'sector/protected.svg','sector/protected.csv','sector/widths.csv','sector/checked.csv',
                   'sector/windows.svg','sector/policies.csv','sector/designs.csv','sector/README.md','sector/METHOD.md',
                   'sector/certificates/bounds.csv','sector/check_interval.m','sector/feasible.py']
        if n in (2,3,4,5,6,7,14,15,16):
            here+=['commands/ticks.svg','commands/resolution.csv','commands/README.md']
        files=[*files,*[(final,g)for g in here]]
        extra.append('The main figures apply a coupled second-order step budget to all 39,000 main designs before a final feasible comparison. '
                     'The 39,000 choices are evaluated again at the receiving settings. The fixed-branch residual at a grazing ray is a separate diagnostic. An additional search on 245 smooth unfinished cases is tabulated separately.')
        if n in (3,5,7,17):
            verified=db.read(final+'/service','margin-check')
            need(verified['cases']==400 and verified['references']==100 and
                 max(verified['errors'])<1.e-7,'independent fixed-service scores')
            extra.append('A matched service experiment protects two target powers and the normalized error on 100 channels. '
                         'The two-start and selective continuation searches have separate plots.')
    if p==SENSE and kind=='figure':
        if n in (8,10,14):
            paths.extend('geometry-fields/'+v for v in ('README.md','settings.csv','targets.csv','fields.py','summary.json'))
            extra.append('The solid curve uses the geometric schedule. The separate fields table reports geometry, free reassignment and the optimized phases side by side. Counts and stopping residuals in the earlier mixed table refer to the numerical optimizer.')
        if n in (15,16):
            paths.extend('illumination/'+name for name in
                [f'physical-{n}.svg','comparison.csv','effect.csv','improvements.svg','margins.svg',
                 'phase.svg','spread.svg','distances.csv','plane-controls.csv','plane-mis.csv',
                 'sphere-controls.csv','README.md','DERIVATION.zh.md','check_illumination.m'])
            paths.extend('illumination/ceiling/'+k for k in ['README.md','ceilings.csv','nearby.csv','opposite.csv',
                         'comparison/README.md','comparison/hardware.svg','comparison/winners.csv'])
            if n==16:
                paths.extend('illumination/ceiling/'+k for k in ['comparison/guarantee.svg','priced/README.md',
                         'priced/attained.csv','priced/limits.csv','priced/DERIVATION.zh.md','priced/coverage.csv'])
            extra.append('For each propagation model the sliding device wins all 24 one-bit tests. With two bits it wins four. The electronic device wins 20, including the last six-target case after bounding the competing echoes.')
            extra.append('An additional plane-wave calculation uses the slope of the two forward distances. '
                         'It retains controls at the program sign and normal incidence, checks discrete phases '
                         'and includes two separate spherical-wave controls. The scalar gains remain assumptions.')
        if n==3:
            paths.extend(['figures/echo-03-screen.svg','figures/echo-03-screen-recovered.svg',
                 'figures/echo-03-screen.csv','allstarts/champions.json','allstarts/outcome.json'])
        if n in (3,5,6):
            paths.extend(['allstarts/distribution.svg','allstarts/distribution.csv','allstarts/README.md'])
            extra.append('All 6,000 starts per link normalization receive a stationarity check and additional iterations. '
                         'The earlier screening trajectories are kept separately.')
        if n==4:
            paths.extend(['figures/echo-04-nofloor.svg','figures/echo-04-nofloor.csv','peaks/README.md',
                          'peaks/targets.csv','peaks/summary.csv','peaks/tradeoff.svg','peaks/echo-change.svg'])
            extra.append('The primary sector scan also keeps the original target illumination in each of nine directions. '
                         'The enclosure concerns the final phase pattern, with no claim of global optimality for the design.')
    if p==MA and kind=='figure' and n in (5,6,7,8,11,12):
        fig='users.svg' if n>=11 else 'power.svg'
        paths.extend(['controls/'+fig,'controls/contrasts.csv','controls/per-layout.csv',
                 'robust/'+fig,'robust/README.md','robust/paired.csv','robust/layouts.csv'])
        if n in (7,8):paths.extend(['robust/factor.svg','robust/crossover/contrasts.csv','robust/crossover/README.md'])
        if n in (11,12):paths.extend(['LOADING.md','loading-checked.csv'])
        extra.append('Separate position controls use identical instantaneous power algorithms at both sites, first on ten shared observations per layout, then on 1,000 fresh diffuse draws. The 50 slow layouts are unchanged.')
    if p==HOT and kind=='figure':
        if n in (2,4,8,9):
            paths.extend(['continuation/README.md','continuation/budget.svg','continuation/means.csv',
                       'continuation/differences.csv','ceilings/GUIDE.zh.md','ceilings/means.csv','ceilings/methods.csv'])
        if n==2:
            paths.extend(['qrcontrast/README.md','qrcontrast/selector.svg','qrcontrast/gates.svg',
                          'qrcontrast/trajectory.csv','qrcontrast/paired.csv','qrcontrast/statistics.json',
                          'qrcontrast/rescaled-audit.csv'])
            extra.append('A separate source-order check distinguishes a sign decision made before adding one from a floating-point test of the final log argument.')
        if n==4:
            paths.extend(['ceilings/overview.svg','ceilings/sensitivity.svg','nullspace/paired.csv',
                          'qrcontrast/portfolio.svg','qrcontrast/portfolio.csv','branches/README.md',
                          'branches/differences.csv','transfer-comparison.csv'])
        if n in (5,6,7):
            paths.extend(['minimum/rates.csv','minimum/rates.svg','minimum/README.md'])
            extra.append('A separate paired calculation explicitly requires a minimum rate for every hotspot user.')
        if n==9:
            paths.extend(['apertures/README.md','apertures/aperture.svg','apertures/rates.csv','apertures/geometry.csv'])
            extra.append('Finite panel controls sum the internal propagation phases and re-optimize all shared phase controls for each cell layout.')
        if n==10:
            paths.extend(['captions.py','caption-history/README.md'])
            paths.extend('risk-target/'+f for f in ['sensitivity.svg','frames.csv','resolution.csv','README.md',
                         'native.json','risk_power.py','risk_report.py','check_risk.m','goal-links.csv','goal-slots.csv',
                         'limit-links.csv','limit-slots.csv','summary.json'])
            extra.append('Separate the 1,000-draw frequencies in Fig. 10 from the model probabilities. For the earlier 108 risk policies, use 9.99% as a root target and 10% as the original acceptance threshold. The follow-up brackets fixed-direction power at two assigned risk budgets.')
            paths.extend(['orthogonal/gains.svg','orthogonal/rates.csv','balanced.csv',
                'fairness/README.md','fairness/balance.svg','fairness/users.csv','fairness/summary.csv',
                'fairness/switches/README.md','fairness/switches/cost.svg','fairness/switches/costs.csv',
                'fairness/switches/configs.csv','fairness/switches/intervals.csv','theory/bounds/bounds.csv','theory/README.md',
                'pitch/pitch.svg','pitch/pitch.csv','pitch/intervals.csv','pitch/rates.csv','pitch/README.md','pitch/screen.csv','identifiers.md','receiver-map.csv',
                'precision/fig10.csv','precision/rebuild_limits.py','precision/protection-bounds.svg','precision/README.md',
                'pitch/static/fixed.svg','pitch/static/curve.csv','pitch/static/thresholds.csv','pitch/static/ends.csv',
                'pitch/static/prices.csv','pitch/static/README.md','pitch/static/DERIVATION.zh.md','pitch/static/native.json'])
            extra.append('Use precision/fig10.csv for the complete numerical brackets. The old display table rounds one 100 W bracket to coincident endpoints on six rows.')
            extra.append('Additional tests compare equal-service designs for six users and change feed spacing in the single-hotspot configuration. The latter has its own numerical interval checks for the +3 dB requirement.')

    if p==COMM and kind=='figure' and n in (9,10,11):
        paths.extend(['travel/README.md','travel/travel.csv','travel/fractions.csv','travel/cost.svg'])
        paths.extend('travel/joint/interval/'+k for k in ['separation.svg','summary.csv','comparison.csv','travel-counts.csv','README.md'])
        if n==11:paths.extend('travel/joint/interval/'+k for k in ['two-travel.svg','two-travel.csv','two-directions.csv','DERIVATION.zh.md'])
        extra.append('Integer enclosures compare feasible trips and stationary upper bounds. Only the cases with at most two distinct spatial responses have a full motion optimum here.')
        paths.extend('travel/joint/'+k for k in [f'visit-{n:02d}.svg','distance.svg','README.md','METHOD.zh.md','points.csv',
                      'checks.csv','distances.csv','summary.csv','native-expanded.json'])
        extra.append('An additional joint search retains a fixed pair of phases per trip and tests every route in a small phase neighborhood. The five-pattern motion curve includes all integer budgets.')
        extra.append('A separate movement test keeps the same aperture phases and solves the ordered round trip exactly under six travel limits.')
    if p==COOP and kind=='figure' and n<=12:
        paths.extend('spherical/regenerate/'+k for k in ['README.md','summary.json','summary-ap.json'])
        extra.append('The 23-stage source-only calculation includes fresh channels, power and phase searches, independent pricing and interval bounds. All 98 compared products agree after the documented text and pricing layout adjustments.')
        paths.extend([f'spherical/figure-{n:02d}.svg','spherical/paired.csv','spherical/README.md',
                      'spherical/curves.csv','spherical/checks.csv','spherical/DERIVATION.zh.md',
                      f'spherical/pool/figure-{n:02d}.svg','spherical/pool/curves.csv','spherical/pool/README.md',
                      f'spherical/pool/finish/figure-{n:02d}.svg','spherical/pool/finish/curves.csv',
                      'spherical/pool/finish/README.md','spherical/pool/finish/finish.csv',
                      'spherical/pool/finish/pa.csv','spherical/pool/finish/phase_bounds.csv'])
        extra.append('The finite-distance sensitivity study also solves the phase and power variables with nonseparable satellite-to-panel matrices. It keeps the same three initial commands. A further experiment reuses feasible phases across budgets on identical channels. Another round checks all 552 selected angular controls at the receiving setting and updates the 76 dependent PA endpoints.')
    if p==COOP and kind=='figure' and n in (11,12):
        paths.extend('spherical/pool/finish/matching-bound/continuation/'+k for k in ['README.md','DERIVATION.zh.md',
                     'starts.csv','cases.csv','architecture.csv','stops.svg','native.json'])
        extra.append('In a fresh replay of all three starts per MR-TTS setting, 46 of 360 returns need extra steps to pass the angular test. The comparison of 96 architecture pairs is unchanged.')
        paths.extend('spherical/pool/matched/'+k for k in [f'figure-{n:02d}.svg','curves.csv','comparisons.csv',
                     'README.md','native.json','effort.csv',f'finish/figure-{n:02d}.svg','finish/curves.csv','finish/README.md'])
        extra.append('An equal search budget gives both satellite arrays 60 and then 84 phase candidates and identical refinement limits. The 192 paired comparisons include separate finite-set bounds.')
    if p==COOP and kind=='figure' and n==11:
        paths.extend('spherical/pool/finish/matching-bound/'+k for k in ['architecture-bounds.svg','refined.csv','sign-gains.svg','signs.csv','bounds.csv',
                    'third.csv','README.md','DERIVATION.zh.md','REFINED.zh.md','evidence.json',
                    'interval/README.md','interval/DERIVATION.zh.md','interval/ratios.csv','interval/roles.csv','interval/bands.json'])
        extra.append('Matched beams have separate continuous-phase and power bounds. Additional starts test all 64 signs on both sides. The ordering is separated in 96 paired comparisons.')
        paths.extend('spherical/pool/finish/global/'+k for k in ['price-ratio.svg','pairs.csv','README.md','bounds.csv',
                    'DERIVATION.zh.md','native.json','interval/README.md','interval/separation.csv','interval/DERIVATION.zh.md'])
        extra.append('For AP, all phase commands and deterministic beamformers are covered. The ordering of both optima for each of 96 pairs is also verified by an independent interval calculation starting from decimal geometry.')
    if p==COOP and kind=='figure' and n in (4,5,11,12):
        paths.extend('mount/'+k for k in ['README.md','NORMAL.zh.md','thresholds.svg','rates.svg','rates-tilted.csv',
                       'stage-repairs.csv','stage-changes.csv','stronger-single.csv','cooperation.csv','near.svg','far.svg'])
        paths.append('elevated/README.md')
        extra.append('Matched panel controls recompute LEO and GEO fields for four orientation and gain variants. A separate check inspects every intermediate AP power interval.')
    if p==MA and kind=='figure' and n==7:
        paths.extend('inverse/'+k for k in ['README.md','DERIVATION.zh.md','ORTHOGONAL.zh.md','MULTISTART.zh.md',
                      'bounds.svg','sampling.svg','starts.svg','choices.svg','nested.svg','ceilings.svg','matched.svg',
                      'paired.csv','multistart.csv','comparison-eight.csv','summary.csv','budget.csv','aperture/README.md',
                      'aperture/DERIVATION.zh.md','aperture/selection.svg','aperture/gap.svg','aperture/means.csv'])
        extra.append('For six antennas, five users and fixed equal powers, a deterministic projection integral separates fading error, surrogate bias and placement gains. A second panel of layouts checks the multi-start search, single-array construction and common-aperture upper bounds.')
    if p==ISAC and kind=='figure':
        late=['receiving/README.md','receiving/summary.csv','receiving/coordinates.csv',f'receiving/charts/received-{n:02d}.svg',
              'receiving/rounds/README.md','receiving/rounds/summary.csv','receiving/rounds/rounds.csv','receiving/rounds/coordinates.csv',
              f'receiving/rounds/charts/rounds-{n:02d}.svg','receiving/corners/README.md',
              'receiving/final/coordinates.csv','receiving/final/README.md',f'receiving/final/charts/final-{n:02d}.svg']
        late.extend(['regeneration/combined/README.md','regeneration/combined/validation.json'])
        if n in (2,3,4,5,6,7):
            late.extend('bridge/'+s for s in ('README.md','DERIVATION.zh.md','native.json','paired.csv','effects.svg',
                                               'visibility.svg','activity.csv','restart-pairs.csv','rotation.csv'))
            extra.append('At 30 dBm a separate experiment compares three bridge conventions. Frozen controls, electronic compensation and new optimizations have distinct scores and budgets.')
            late.extend('bridge/continuation/'+s for s in ('README.md','METHOD.zh.md','native.json','budget.csv',
                          'rotation.csv','paired.csv','selected.csv','gains.svg','gains.csv','guard.csv'))
            extra.append('With a separately counted continuation, all 6,000 controls pass same-side and two probe checks. Only 3,851 meet the ordinary first-order threshold. Utility increases can cost rate or pattern fidelity.')
        if n in (2,4,6,8,9,10,14,15,16):
            late.extend('receiving/coupled/'+x for x in [f'charts/paired-{n:02d}.svg','coordinates.csv','settings.csv',
                        'selected.csv','README.md','METHODS.zh.md','small/coordinates.csv','small/settings.csv'])
            extra.append('An additional coupled search checks all 4,535 exceptions and 255 controls. The main supplement adopts 1,457 changes and plots paired differences across all 100 draws.')
        if n!=17:
            late.extend(['receiving/active/diagnostics.csv','receiving/active/README.md'])
        if n in (2,4,6,8,9,10):
            late.extend(['receiving/active/effects.svg','receiving/active/comparison.csv',
                         'receiving/corners/independent/seven.csv','receiving/corners/independent/README.md'])
            extra.append('One extra start only uses physical rays without a RIS. Separately, a coupled-angle test identifies seven improvements missed by two single-axis probes. These do not replace the original designs.')
        files=[*files,*[(final,g)for g in late]]
        extra.append('Additional calculations retune transferred designs under the receiving constraints. The repeated comparison retains matched channels, the original objective and the 16 separate trade-off plots. An integrated policy also rechecks visibility and mechanical boundaries.')
    if language=='python' and kind=='figure':
        if p==MA and n in (19,20):
            paths.extend(['fullgrid/GUIDE.zh.md','restart/restart.svg','restart/gains.csv',
                          'restart/ranking.svg','restart/transfer.svg','restart/GUIDE.zh.md'])
            extra.append('The restart comparison uses separate restarts and evaluates transfers on the original layout.')
        if p==COMM and n==7:
            paths.extend(['figures/comm-07-axis.svg','figures/comm-07-axis.csv'])
            extra.append('The axis control keeps the two rectangular aperture orientations separate.')
        if p==COMM and n==8:
            paths.extend(['communication-theory/FOUR_CELLS.md','communication-theory/four_cells.json'])
            extra.append('The analytic comparison treats the specified grouping and free assignment separately.')
        if p==SENSE:
            stem=f'figures/echo-{n:02d}-'
            if n in (2,3,4):
                paths.extend([stem+'gain.svg',stem+'gain.csv'])
                if n!=4:paths.append(stem+'gain-recovered.svg')
            if n==2:
                paths.extend('sensing-theory/'+s for s in
                             ('offset-profile.svg','phase-offset.csv','offset-profile.csv','README.md'))
                extra.append('A common phase control tests how overlap and the uncovered aperture interact.')
            if n==4:paths.extend(['peaks/mesh-change.svg','peaks/mesh-contrast.csv'])
            if n in (5,6):
                paths.extend(stem+name+ext for name in ('replayed','linear') for ext in ('.svg','.csv'))
    if not extra:return row
    return (mode,unit,count,total,gates,note+' '+' '.join(extra),todo,
            [*files,*[(folder,name)for name in paths]])
