"""Additional model, optimizer and budget comparisons for redraw.py.

Each renderer runs on computational states or numerical tables. The
caller checks images only after rendering. A supplied CSV is copied
alongside the chart with its provenance labelled separately in the index.
"""
from contextlib import contextmanager
import csv
import io
import json
from pathlib import Path
import runpy
import sys

from gallery import HOT,MA,COOP,ISAC,COMM,SENSE


@contextmanager
def _isolated(name):
    """Let a standalone package resolve its local module of this name."""
    missing=object()
    saved=sys.modules.pop(name,missing)
    paths=list(sys.path)
    try:
        yield
    finally:
        sys.modules.pop(name,None)
        if saved is not missing:
            sys.modules[name]=saved
        sys.path[:]=paths


def expanded(p,base,number=None):
    if p!=ISAC:
        return _expanded(p,base,number)
    # coverage/scope.py and receiving/scope.py are different modules.
    with _isolated('scope'):
        return _expanded(p,base,number)


def _expanded(p,base,number=None):
    out={}
    supplied=set()
    def use(*figures):
        return number is None or number in figures

    def module(path):
        path=base/path
        sys.path.insert(0,str(path.parent))
        return runpy.run_path(str(path))

    def input_text(folder,name):
        assert name.endswith(('.csv','.json'))
        return (base/folder/name).read_text(encoding='utf8')

    def include(folder,ready,tables=()):
        for name,value in ready.items():
            if not name.endswith(('.svg','.csv')):
                continue
            path=folder+'/'+name
            assert path not in out and isinstance(value,str)
            out[path]=value
        for name in tables:
            path=folder+'/'+name
            assert path not in out and name.endswith('.csv')
            out[path]=input_text(folder,name)
            supplied.add(path)

    if p==HOT:
        if use(2,4):
            d='qrcontrast'
            z=module(d+'/figures.py')
            names=['trajectory.csv','statistics.json','portfolio.json','precedent.csv','decision.json']
            include(d,z['render']({k:input_text(d,k) for k in names}),
                    ['trajectory.csv','precedent.csv','portfolio.csv','paired.csv'])
        if use(2):
            d='continuation'
            z=module(d+'/budget.py')
            q=z['report']()
            include(d,{'budget.svg':z['chart'](q['means']),'means.csv':q['means'],
                       'differences.csv':q['differences']})
        if use(5,6,7):
            q=module('minimum/service_rates.py')['output']()
            include('minimum',{'rates.svg':q['svg'],'rates.csv':q['csv']})
        if use(9):
            q=module('apertures/compare_sums.py')['output']()
            include('apertures',{'aperture.svg':q['svg'],'rates.csv':q['rates']})
        if use(10):
            d='risk-target'
            include(d,module(d+'/risk_report.py')['files']()[0],
                    ['frames.csv','goal-links.csv','limit-links.csv','goal-slots.csv','limit-slots.csv'])
            include('precision',module('precision/rebuild_limits.py')['products']())
            z=module('pitch/pitch_report.py')
            q=z['make'](z['HERE'],z['HERE'],z['HERE'])
            include('pitch',{'pitch.svg':q['svg'],'pitch.csv':q['pitch'],'rates.csv':q['rates']},
                    ['intervals.csv'])
            d='pitch/static'
            z=module(d+'/audit_commands.py')
            checked=z['review']()
            include(d,{**z['tables'](checked),'fixed.svg':module(d+'/robustness_plot.py')['render'](checked)})
            z=module('orthogonal/orthogonal_plot.py')
            include('orthogonal',{k+'.svg':v for k,v in z['draw']().items()},['rates.csv'])
            q=module('fairness/fair_report.py')['collect']()
            include('fairness',{'balance.svg':q['svg'],'summary.csv':q['summary'],'users.csv':q['users']})
            z=module('fairness/menu_plot.py')
            d='fairness/switches'
            include(d,{'cost.svg':z['draw'](),'intervals.csv':z['table'](base/d)},['configs.csv','costs.csv'])
    elif p==MA:
        if use(7):
            initial=module('inverse/gains.py')['make']()
            repeated=module('inverse/multi_charts.py')['make']()
            include('inverse',{**initial,**repeated},['summary.csv','multistart.csv','comparison-eight.csv'])
            d='inverse/aperture'
            data=module(d+'/compare_designs.py')['products']()
            include(d,{'means.csv':data['means.csv'],**module(d+'/aperture_charts.py')['charts'](data['means.csv'])})
    elif p==COOP:
        if use(*range(2,13)):
            folder='spherical/pool/finish'
            data=module(folder+'/curves_finish.py')['products']()
            include(folder,{k:v for k,v in data.items()if not k.endswith('.svg') or use(int(k[-6:-4]))})
        if use(11,12):
            folder='spherical/pool/matched/finish'
            data=module(folder+'/pair_report.py')['products']()
            include(folder,{k:v for k,v in data.items()if not k.endswith('.svg') or use(int(k[-6:-4]))})
        if use(11):
            d='spherical/pool/finish/global'
            data=module(d+'/assess.py')['products'](base/d)
            data['price-ratio.svg']=module(d+'/price_chart.py')['draw'](
                    list(csv.DictReader(io.StringIO(data['pairs.csv']))))
            include(d,data,['interval/separation.csv'])
            d='spherical/pool/finish/matching-bound'
            prices=module(d+'/chart.py')
            sign=module(d+'/gain_figure.py')
            include(d,{'architecture-bounds.svg':prices['chart'](prices['read']('refined.csv')),
                       'sign-gains.svg':sign['figure'](sign['read']('signs.csv'))},
                    ['refined.csv','signs.csv','bounds.csv','third.csv','interval/ratios.csv'])
        if use(11,12):
            d='spherical/pool/finish/matching-bound/continuation'
            stop_points=list(csv.DictReader(io.StringIO(input_text(d,'starts.csv'))))
            metadata=json.loads(input_text(d,'statistics.json'))
            include(d,{'stops.svg':module(d+'/plot_stops.py')['svg'](stop_points,metadata)},
                    ['starts.csv','cases.csv','extensions.csv','architecture.csv','probes.csv'])
    elif p==ISAC:
        if use(2,3,4,5,6,7):
            d='bridge'
            effects=list(csv.DictReader(io.StringIO(input_text(d,'paired.csv'))))
            visibility=list(csv.DictReader(io.StringIO(input_text(d,'activity.csv'))))
            for row in effects:
                row['b']=int(row['b'])
                for k in ('mean','se'):
                    row[k]=float(row[k])
            for row in visibility:
                for k in ('b','zero','one','two','floor_count'):
                    row[k]=int(row[k])
            include(d,module(d+'/bridge_charts.py')['figures'](effects,visibility),
                    ['paired.csv','activity.csv','rotation.csv','restart-pairs.csv'])
            d='bridge/continuation'
            include(d,module(d+'/gains.py')['products'](),['budget.csv','rotation.csv','paired.csv','selected.csv'])
        d='receiving/final'
        z=module(d+'/settle.py')
        data=z['products'](4)
        include(d,{('charts/' if k.endswith('.svg') else '')+k:v
                   for k,v in data.items() if not k.endswith('.svg') or use(int(k[-6:-4]))})
        if use(2,4,6,8,9,10):
            d='receiving/active'
            include(d,module(d+'/outcomes.py')['evidence']()[1])
        if use(3,5,7,17):
            z=module('service/service_report.py')['products']()
            a=module('service/finish.py')
            data,stats=a['summary'](base/'service/margin')
            include('service',{'service.csv':z['csv'],'service.svg':z['svg'],
                      'margin.csv':data,'margin.svg':a['chart'](data,stats)})
            a=module('sector/sector_report.py')['products']()
            include('sector',{'policies.csv':a['summary'],'windows.svg':a['fig'],
                              **module('sector/brackets.py')['render']()})
        if use(2,3,4,5,6,7,14,15,16):
            a=module('commands/feedback.py')['products']()
            include('commands',{'ticks.svg':a['svg'],'resolution.csv':a['summary']})
        if use(2,4,6,8,9,10,14,15,16):
            d='receiving/coupled'
            rows=list(csv.DictReader(io.StringIO(input_text(d,'coordinates.csv'))))
            for row in rows:
                for key in ('adopted','figure','id'):
                    row[key]=int(row[key])
                for key in ('x','y','delta_y','delta_y_se'):
                    row[key]=float(row[key])
            # The primary isac/records.py lacks the coupled input reader.
            with _isolated('records'):
                pages=module(d+'/plots.py')['diagrams'](rows)
            include(d,{name:value.decode('utf8') for name,value in pages.items() if use(int(name[-6:-4]))},
                    ['coordinates.csv','settings.csv','selected.csv','small/coordinates.csv','small/settings.csv'])
    elif p==COMM:
        if use(9,10,11):
            q=module('travel/distances.py')['results']()
            include('travel',{'travel.csv':q['table'],'fractions.csv':q['counts'],'cost.svg':q['svg']})
            d='travel/joint'
            z=module(d+'/visit_charts.py')
            include(d,{k:v for k,v in z['render']().items() if k=='distance.svg' or use(int(k[-6:-4]))},
                    ['points.csv','summary.csv','distances.csv','checks.csv'])
            d='travel/joint/interval'
            use_rows=lambda f:list(csv.DictReader(io.StringIO(input_text(d,f))))
            source=use_rows('summary.csv')
            for r in source:
                for k in ['figure','entries','separated','weaker_command','equal_optima','open']:
                    r[k]=int(r[k])
            compact=use_rows('two-directions.csv')
            for r in compact:r['trip']=int(r['trip'])
            steps=use_rows('two-travel.csv')
            for r in steps:r['steps']=int(r['steps'])
            charts={'separation.svg':module(d+'/evidence_chart.py')['render'](source)}
            if use(11):
                charts['two-travel.svg']=module(d+'/two_directions.py')['plot'](compact,steps)
            include(d,charts,['summary.csv','comparison.csv','two-directions.csv','two-travel.csv','travel-counts.csv'])
    elif p==SENSE:
        if use(15,16):
            d='illumination'
            include(d,{n:v for n,v in module(d+'/illumination_plots.py')['render']().items()
                       if not n.startswith('physical-')})
            d='illumination/ceiling/comparison'
            include(d,module(d+'/joint_evidence.py')['products']())
            include('illumination/ceiling',{},['ceilings.csv','nearby.csv','opposite.csv'])
            include('illumination/ceiling/priced',{},['limits.csv','attained.csv','coverage.csv'])
        if use(4):
            a=module('peaks/peak_charts.py')['draw']()
            b=module('peaks/beam_panels.py')
            grid=b['table'](base/'peaks')
            include('peaks',{**a,'beam-patterns.svg':b['diagram'](base/'peaks',grid),
                             'beam-grid.csv':grid},
                    ['targets.csv','mesh-contrast.csv','summary.csv','local-gain.csv'])
        if use(*range(7,17)):
            include('sensing-theory',module('sensing-theory/offset_chart.py')['show'](),
                    ['phase-offset.csv'])
    else:
        raise ValueError(p)
    return out,supplied
