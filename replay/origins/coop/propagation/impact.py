"""An overview of phase curvature, held controls and independently solved designs."""
import csv
import io
import math

from propagate import need
from panels import GRID, INK, MUTED, ORANGE, SEA, SOFT, Sheet


class Overview(Sheet):
    def __init__(self):
        self.items = [
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 840" width="1440" height="840" '
            'role="img" aria-labelledby="heading information" font-family="Arial, Liberation Sans, sans-serif">',
            '<title id="heading">RIS path curvature and phase conventions</title>',
            '<desc id="information">Terminal wavefront curvature in cycles and the effect of changing '
            'the channel model with either held or reoptimized designs.</desc>']
        self.rect(0, 0, 1440, 840, '#f4f7f7')
        self.rect(0, 0, 1440, 7, SEA)
        self.text(42, 44, 'PROPAGATION CHECK     /     COOPERATIVE SATELLITE DOWNLINK', 15, SEA, 700)
        self.text(1398, 44, 'SIX TERMINALS     /     216 CONFIGURATIONS', 15, SOFT, 700, 'end')
        self.text(42, 90, 'How much does the phase convention matter?', 36, INK, 700)
        self.text(42, 125, 'Geometry fixes the propagation phase. A new RIS command can compensate for the curved terminal wave.', 19, SOFT)
        self.rect(36, 158, 470, 586, '#ffffff', 12)
        self.rect(524, 158, 880, 586, '#ffffff', 12)


def overview(paths_csv, summary):
    page = Overview()
    rows = [r for r in csv.DictReader(io.StringIO(paths_csv)) if float(r['latitude']) == 0.]
    levels = sorted((int(r['cells']), float(r['ru_rad'])/(2*math.pi)) for r in rows)
    need([m for m, _ in levels] == list(range(5, 46, 5)), 'panel sizes')
    page.text(60, 202, 'Maximum terminal phase excess', 23, INK, 700)
    page.text(60, 234, 'Full cycles above first-order steering', 17, SOFT)
    left, right, top, bottom = 94, 465, 275, 506
    X = lambda m: left+(m-5)*(right-left)/40
    Y = lambda v: bottom-v*(bottom-top)/16
    for tick in range(0, 17, 4):
        page.line(left, Y(tick), right, Y(tick), GRID)
        page.text(left-12, Y(tick)+5, tick, 15, SOFT, anchor='end')
    last = None
    for m, y in levels:
        need(0. < y < 16., 'visible excess')
        x, v = X(m), Y(y)
        if last is not None:
            page.line(*last, x, v, SEA, 3)
        page.mark(x, v, (SEA, '', 'dot'), f'{m} subsurfaces · {y:.6g} cycles')
        if m in (5, 25, 45):
            page.text(x+22 if m==5 else x, v-13, f'{y:.2f}', 16, SEA, 700, 'middle')
        page.text(x, bottom+26, m, 15, SOFT, anchor='middle')
        last = x, v
    page.text(278, 568, 'Subsurfaces per RIS', 17, INK, 600, 'middle')
    page.line(60, 594, 482, 594, GRID)
    page.text(60, 629, 'The terminal is about 111 m away.', 18, INK, 700)
    page.text(60, 660, 'Each user has an independent RIS with', 17, SOFT)
    page.text(60, 684, 'continuous phase control. The same correction', 17, SOFT)
    page.text(60, 708, 'works for all incident satellites.', 17, SOFT)

    x0, width = 867, 248
    page.text(550, 202, 'Minimum SINR across 792 RIS-assisted designs', 23, INK, 700)
    page.text(550, 234, 'Each row compares the second model to the first at matched settings.', 17, SOFT)
    page.text(550, 275, 'Held beams or fast-policy coefficients', 16, INK, 700)
    for j, (name, color) in enumerate((('Lower', ORANGE), ('Tie', MUTED), ('Higher', SEA))):
        x = x0+86*j
        page.rect(x, 262, 13, 13, color, 2)
        page.text(x+18, 274, name, 15, SOFT)
    for i, label in enumerate(('Min', 'Median', 'Max')):
        page.text(1162+91*i, 275, label, 15, SOFT, 700, 'middle')
    lines = [
        ('held', 'signed-scalar', 'Signed → corrected scalars'),
        ('held', 'scalar-plane', 'Reversed → positive RIS axes'),
        ('held', 'plane-sphere', 'Plane → curved, same commands'),
        ('held', 'plane-compensated', 'Plane → curved, compensated'),
        ('refits', 'signed-sphere', 'Signed → primary model'),
        ('refits', 'sphere-center', 'Corner → center anchor')]
    for i, (group, tag, label) in enumerate(lines):
        y = 319+i*60 + (45 if i >= 4 else 0)
        if i == 4:
            page.line(550, y-68, 1376, y-68, GRID)
            page.text(550, y-33, 'Fresh optimization for each model', 16, INK, 700)
        entry = summary[group][tag]
        n = entry['count']
        need(n == 792, 'assisted settings')
        page.text(550, y+6, label, 17, INK)
        a, b = entry['lower'], entry['higher']
        start = x0
        for count, color in ((a, ORANGE), (n-a-b, MUTED), (b, SEA)):
            if count:
                dx = width*count/n
                page.rect(start, y-11, dx, 22, color)
                if dx > 36:
                    page.text(start+dx/2, y+5, count, 14, '#ffffff', 700, 'middle')
                start += dx
        for j, key in enumerate(('smallest_ratio', 'median_ratio', 'largest_ratio')):
            page.text(1162+91*j, y+6, f"{entry[key]:.4g}", 16, INK, 600, 'middle')
    page.text(550, 700, 'Bars count outcomes. The three columns give ratios, with 1 for equal SINR.', 16, SOFT)
    page.text(550, 723, 'Held policies use a common power reduction if a budget is exceeded.', 16, SOFT)
    page.text(42, 786, 'The RIS phase correction preserves the feasible designs in this model. Quantized control or panel sharing can change the result.', 17, INK)
    page.text(42, 816, 'The signed control is the earlier reconstruction. The primary model uses a shared propagation convention and spherical terminal phases.', 16, SOFT)
    return page.result()
