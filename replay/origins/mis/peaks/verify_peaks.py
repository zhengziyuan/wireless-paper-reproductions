"""Read-only Figure 4 checks for records, tables, active derivatives and SVGs."""
import argparse
import json
import unittest
from peak_check import ROOT,require
from peak_report import verify
from peak_charts import draw,rows
import beam_panels
import local_gain
from test_peaks import PeakTests


def run(deep=False):
    tests=unittest.defaultTestLoader.loadTestsFromTestCase(PeakTests)
    status=unittest.TextTestRunner(verbosity=1).run(tests)
    require(status.wasSuccessful() and status.testsRun==10,'all deterministic tests')
    report=verify(ROOT,deep)
    report['tests']=status.testsRun
    report['maps']=beam_panels.validate(ROOT)
    report['local']=local_gain.verify(ROOT)
    images=draw(ROOT)
    images['beam-patterns.svg']=beam_panels.diagram(ROOT)
    require(len(images)==5,'all five displays')
    for name,body in images.items():
        require((ROOT/name).read_text(encoding='utf8')==body,name)
    report['figures']=sorted(images)
    selected=[r for r in rows(ROOT/'summary.csv')if r['selected']=='1']
    main=[r for r in selected if r['schedule']=='sinr851'and r['protected']=='1']
    require(len(main)==1 and main[0]['design']=='floor851_fixed','single protected main design')
    require(all(not r['design'].startswith('mesh851_')for r in selected),'control kept separate')
    m=main[0]
    require(m['log_pass']==m['linear_pass']=='True'and int(m['at_floor'])==8,
            'main residuals and active floors')
    require(int(m['weakest_sinr_target'])==int(m['weakest_power_target'])==7,'target minima')
    paired=rows(ROOT/'mesh-contrast.csv')
    require(len(paired)==10 and all(r['reference']==m['design']for r in paired)
            and float(paired[0]['grid_change_db'])>=-1.e-8,'fixed-power grid control')
    report['primary']={k:m[k]for k in ('design','grid_db','dense_db','lower_db','upper_db',
                 'weakest_power','weakest_power_target','weakest_sinr_db','weakest_sinr_target',
                 'gradient','conservative_log_slack','linear_gradient','conservative_linear_slack')}
    report['comparison']={k:paired[0][k]for k in ('trial','grid_change_db','dense_change_db',
                          'sector_change_lower_db','sector_change_upper_db')}
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--deep',action='store_true',help='repeat both angular subdivisions')
    print(json.dumps(run(parser.parse_args().deep),indent=2,allow_nan=False))
