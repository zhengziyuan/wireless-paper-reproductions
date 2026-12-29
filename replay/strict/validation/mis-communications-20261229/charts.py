"""Redraw the measured comparisons. Do not import graphics or production code."""
from html import escape
import numpy as np
from beams import HERE, read
from comparison import ordered_curves

INK = '#162E43'
GRAY = '#526678'
TEAL = '#00746D'
ORANGE = '#BA4321'
BLUE = '#315B9C'
PAPER = '#FFFFFF'


class Chart:
    def __init__(self, title, subtitle, height):
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 {height}" width="1080" height="{height}">',
            f'<title>{escape(title)}</title><desc>{escape(subtitle)}</desc>',
            f'<rect width="1080" height="{height}" fill="white"/>',
            '<g font-family="Segoe UI,Arial,sans-serif">',
        ]
        self.label(36, 44, title, 28, weight=700)
        self.label(37, 72, subtitle, 15, color=GRAY)

    def label(self, x, y, label, size=13, color=INK, anchor='start', weight=400):
        self.parts.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" '
                          f'fill="{color}" font-weight="{weight}">{escape(str(label))}</text>')

    def line(self, points, color, width=2, dash=''):
        data = ' '.join(f'{x:.2f},{y:.2f}' for x, y in points)
        d = f' stroke-dasharray="{dash}"' if dash else ''
        self.parts.append(f'<polyline points="{data}" stroke="{color}" stroke-width="{width}"{d} '
                          'stroke-linejoin="round" fill="none"/>')

    def dot(self, x, y, color, r=3.5):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')

    def axes(self, left, top, w, h, xvals, yvals, title):
        X = lambda x: left+w*(x-xvals[0])/(xvals[-1]-xvals[0])
        Y = lambda y: top+h-h*(y-yvals[0])/(yvals[-1]-yvals[0])
        self.label(left, top-14, title, 16, weight=650)
        for y in yvals:
            self.line([(left, Y(y)), (left+w, Y(y))], '#DEE6EB', 1)
            self.label(left-11, Y(y)+4, y, 12, GRAY, 'end')
        for x in xvals:
            self.label(X(x), top+h+19, x, 12, GRAY, 'middle')
        self.line([(left, top), (left, top+h), (left+w, top+h)], '#99AEBB', 1)
        return X, Y

    def legend(self, x, y, color, label, dash=''):
        self.line([(x, y), (x+32, y)], color, 3, dash)
        self.label(x+41, y+5, label, 15)

    def finish(self):
        return '\n'.join(self.parts+['</g></svg>', ''])



def panel8(states):
    curves = read(HERE / 'figure8-readings.json')['fig']
    x, y = np.asarray(curves['degrees']), np.asarray(curves['linear'])
    py, ml = (ordered_curves(states['8'][s], x) for s in ['python', 'matlab'])
    c = Chart('Four-element beampatterns',
              'Figure 8    /    Linear SNR at all 360 source angles    /    Original labels retained    /    No fitted phase or scale', 775)
    c.legend(55, 105, INK, 'Source readings')
    c.legend(294, 105, TEAL, 'Python')
    c.legend(462, 105, ORANGE, 'MATLAB', '5 6')
    c.label(1012, 111, 'Azimuth in degrees', 15, GRAY, 'end')
    for j, title in enumerate(('MIS 1', 'MIS 2', 'MIS 3', 'MIS 4', 'SMS', 'Sum of four MIS powers')):
        left = 64 + 348*(j%3)
        top = 164 + 276*(j//3)
        X, Y = c.axes(left, top, 278, 185, [-90,-45,0,45,90],
                      [0,.04,.08,.12,.16] if j < 5 else [.15,.16,.17,.18], title)
        for z, color, dash in [(y, INK, ''), (py, TEAL, ''), (ml, ORANGE, '5 6')]:
            values = z[:, j] if j < 5 else z[:, :4].sum(axis=1)
            c.line([(X(a), Y(b)) for a, b in zip(x, values)], color, 2.8 if color == TEAL else 1.8, dash)
    c.line([(35,681),(1045,681)], '#C9D9E3', 1)
    c.label(36, 710, 'Only SMS is within 0.00001 over the entire cut. The largest MIS discrepancy is 0.14893 in position 2.', 16, weight=600)
    c.label(36, 738, 'The last panel sums the same four positions. Their source maximum exceeds the selected designs by about 0.01268.', 15, GRAY)
    return c.finish()


def other(states, counts):
    x = np.linspace(-90, 90, 361)
    py, ml = (ordered_curves(states['7'][s], x) for s in ['python', 'matlab'])
    q = Chart('Two-element patterns and stopping checks',
              'Figure 7    /    Corrected 1 × 2 aperture    /    361 computed samples per line    /    Linear SNR against azimuth in degrees', 805)
    q.legend(55, 108, TEAL, 'Python')
    q.legend(235, 108, ORANGE, 'MATLAB', '5 6')
    q.label(1033, 113, 'The two computed curves overlap in each panel.', 15, GRAY, 'end')
    for j,title in enumerate(('MIS 1', 'MIS 2', 'SMS')):
        X, Y = q.axes(65+348*j, 166, 277, 163, [-90,-45,0,45,90], [0,.01,.02,.03,.04], title)
        for z, color, dash in [(py, TEAL, ''), (ml, ORANGE, '5 6')]:
            q.line([(X(a), Y(b)) for a,b in zip(x, z[:,j])], color, 3 if color == TEAL else 1.8, dash)
    q.line([(36,395),(1044,395)], '#C9D9E3', 1)
    q.label(36,438,'Figure 11    /    Saved Python starts',23,weight=700)
    q.label(36,470,'Two users    /    1 × 64 fixed aperture    /    Point 0 complete, point 1 partial    /    No replacements included',15,GRAY)
    q.legend(45,510,TEAL,'All stops passed')
    q.legend(330,510,BLUE,'Final residual passed after a miss')
    q.legend(755,510,ORANGE,'Final residual missed')
    for j,k in enumerate(('0MIS','0SMS','1MIS','1SMS')):
        z=counts['groups']['11-index-'+k]
        a,b,n=z['passed'],z['final_pass_earlier_miss'],z['starts']
        y=555+j*46
        q.label(43,y+5,'Point '+k[0]+'   '+k[1:],15,weight=600)
        left=185
        for v,col in [(a,TEAL),(b,BLUE),(n-a-b,ORANGE)]:
            width=728*v/n
            q.parts.append(f'<rect x="{left:.2f}" y="{y-14}" width="{width:.2f}" height="29" fill="{col}"/>')
            q.label(left+width/2,y+5,f'{v:,}',14,'white','middle',700)
            left+=width
        q.label(1030,y+5,f'{n:,} starts',15,GRAY,'end')
    q.label(40,759,'Point 0 MIS start 4,869 has the highest feasible score. Its last KKT norm passes, but an earlier inner search failed.',15,INK,weight=600)
    return q.finish()


def make():
    z=read(HERE/'selected.json')
    counts=read(HERE/'checks.json')
    return {'beampatterns': panel8(z), 'stopping': other(z, counts)}


if __name__ == '__main__':
    for name, data in make().items():
        if (HERE/(name+'.svg')).read_text(encoding='utf8') != data:
            raise ValueError('chart changed: '+name)
        print('Checked',name)
