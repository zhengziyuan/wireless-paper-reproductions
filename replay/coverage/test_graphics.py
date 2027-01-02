"""Negative controls for the chart audit. Released data are never changed."""
from pathlib import Path
import unittest
from unittest.mock import patch
import proof_geometry as pg


class ChartControls(unittest.TestCase):
    def change_svg(self, name, routine, edit, reason):
        parse=pg.XML.fromstring
        touched=[]
        read=Path.read_bytes

        def feed(path):
            raw=read(path)
            if path.name!=name:return raw
            svg=parse(raw)
            edit(svg)
            touched.append(path.name)
            return pg.XML.tostring(svg,encoding='utf-8')

        with patch.object(Path,'read_bytes',feed):
            with self.assertRaisesRegex(ValueError,reason):
                routine()
        self.assertEqual(touched,[name])

    def change_table(self, name, routine, key, reason):
        original=pg.read
        changed=[]
        def feed(path):
            rows=original(path)
            if path.name==name:
                first=rows[0]
                first[key]=str(int(first[key])+1) if key=='seed' else str(float(first[key])+1.)
                changed.append(name)
            return rows
        with patch.object(pg,'read',feed):
            with self.assertRaisesRegex(ValueError,reason):
                routine()
        self.assertEqual(changed,[name])

    def test_shift_risk_interval(self):
        def edit(svg):
            line=next(t for t in svg.iter(pg.NS+'line') if t.get('stroke-width')=='1.6')
            line.set('y1',str(float(line.get('y1'))+1.))
        self.change_svg('sensitivity.svg',pg.risk_budget,edit,'coordinate')

    def test_shift_risk_gain(self):
        self.change_table('frames.csv',pg.risk_budget,'limit_minus_goal','paired means')

    def test_shift_one_plotted_value(self):
        def edit(svg):
            line=next(svg.iter(pg.NS+'polyline'))
            points=pg.poly(line)
            x,y=points[3]
            points[3]=(x,y+.2)
            line.set('points',' '.join(f'{a},{b}'for a,b in points))
        self.change_svg('convergence.svg',pg.ma,edit,'coordinate')

    def test_drop_last_point(self):
        def edit(svg):
            line=next(svg.iter(pg.NS+'polyline'))
            line.set('points',' '.join(f'{a},{b}'for a,b in pg.poly(line)[:-1]))
        self.change_svg('convergence.svg',pg.ma,edit,'sample count')

    def test_swap_line_style(self):
        def edit(svg):
            line=next(svg.iter(pg.NS+'polyline'))
            line.set('stroke','#aaaaaa')
        self.change_svg('convergence.svg',pg.ma,edit,'legend mapping')

    def test_wrong_tick(self):
        with self.assertRaisesRegex(ValueError,'tick text'):
            pg.affine([(0,10),(1,20),(2.5,30),(3,40)])

    def test_single_receiver_changed(self):
        self.change_table('curves.csv',pg.coop,'sinr_2','individual SINRs')

    def test_rate_utility_mismatch(self):
        self.change_table('revised.csv',pg.isac,'utility','metric')

    def test_rescanned_tradeoff(self):
        self.change_table('rescanned.csv',pg.final_isac,'nmse','metric')

    def test_receiving_final_tradeoff(self):
        self.change_table('coordinates.csv',pg.combined,'nmse','metric')

    def test_rate_table_changed(self):
        self.change_table('fig02.csv',pg.hotspot,'mean','coordinate')

    def test_wrong_communication_orientation(self):
        self.change_table('comm-07.csv',pg.comm,'m_rows','pattern aperture')

    def test_wrong_communication_pattern(self):
        self.change_table('comm-07.csv',pg.comm,'position_1','four-user phase')

    def test_wrong_heat_colour(self):
        def edit(svg):
            rect=next(a for a in svg.iter(pg.NS+'rect')if float(a.get('y','-1'))==103)
            rect.set('fill','#010101')
        self.change_svg('comm-09.svg',pg.comm,edit,'palette')

    def test_wrong_map_key(self):
        def edit(svg):
            rect=next(a for a in svg.iter(pg.NS+'rect')if 'x'in a.attrib and '%'not in a.get('width'))
            rect.set('fill','#205477')
        self.change_svg('echo-02.svg',pg.sense,edit,'map palette')


    def test_wrong_map_stroke(self):
        def edit(svg):
            tile=next(g for g in svg.iter(pg.NS+'g') if 'scale(' in g.get('transform',''))
            next(tile.iter(pg.NS+'path')).set('stroke','#010101')
        self.change_svg('echo-02.svg',pg.sense,edit,'tile palette')

    def test_sense_twelve_uses_optimization(self):
        self.change_table('echo-12.csv',pg.sense,'optimized_dB','sensing method')

    def test_sense_eight_joint_reference(self):
        self.change_table('echo-08.csv',pg.sense,'reference_dB','reference method')

    def test_wrong_gain_normalization(self):
        self.change_table('echo-02-gain.csv',pg.gain_charts,'peak_power','sampled gain')

    def test_mislabeled_residual(self):
        self.change_table('echo-06-linear.csv',pg.linear_charts,'value','linear residual scale')

    def test_locked_rate_mismatch(self):
        self.change_table('margin.csv',pg.service,'rate','coordinate')

    def test_wrong_service_seed(self):
        self.change_table('service.csv',pg.service,'seed','locked reference')

    def test_changed_grid_band(self):
        self.change_table('fig20.csv',pg.fullgrid,'fresh_se','coordinate')

    def test_held_program_called_physical(self):
        self.change_table('comparison.csv',pg.paths_illumination,'b1_after','coordinate')

    def test_illumination_direction(self):
        def edit(svg):
            for item in svg.iter(pg.NS+'text'):
                if 'path minus reference' in (item.text or ''):
                    item.text=item.text.replace('path minus reference','reference minus path')
        self.change_svg('physical-15.svg',pg.paths_illumination,edit,'illumination sign')

    def test_reoptimized_called_held(self):
        self.change_table('distances.csv',pg.paths_illumination,'mis_fixed','coordinate')

    def test_swapped_grid_metric(self):
        self.change_table('fig19.csv',pg.fullgrid,'original','coordinate')


if __name__=='__main__':
    unittest.main()
