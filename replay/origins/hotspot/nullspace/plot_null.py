"""SVG of rates and paired changes under two fixed first-stage scales."""
from html import escape
import math

INK, MUTED, GRID = "#102d43", "#446078", "#d8e4ed"
COLOR = {"Original": "#466085", "Null": "#007362", "Trace": "#ab4a22"}
TITLES = {
    "4a": ("Hotspot count at 10 dB", "Hotspot users"),
    "4b": ("Hotspot count at 20 dB", "Hotspot users"),
    "8a": ("Six hotspot users", "Satellite Rician factor (dB)"),
    "8b": ("One hotspot user", "Satellite Rician factor (dB)"),
    "9": ("Changing the aperture at 12 dB", "Thousands of elements per cell")
}
H, W = 1310, 1190
ROWS = (
    ("rate", "Hotspot sum rate  ·  bit/s/Hz", 1.),
    ("rate_change", "Paired change in sum rate  ·  bit/s/Hz", 1.),
    ("overlap_change", "Channel overlap change  ·  percentage points", 100.),
    ("spill_change", "Interference change per protected user  ·  noise units", 1.),
)


class Canvas:
    def __init__(self, heading):
        self.body = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
            '<title>'+escape(heading)+'</title>',
            '<desc>Compare the original two-stage proxy with the orthogonal complement '
            'and its trace-matched version at two voltage scales.</desc>',
            f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
            '<g font-family="DejaVu Sans,Segoe UI,sans-serif">'
        ]

    def label(self, x, y, s, size=14, anchor="start", color=INK, bold=False):
        self.body.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" '
                         f'font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}">'
                         +escape(s)+'</text>')

    def line(self, x1, y1, x2, y2, color, width=1.3, dashed=False):
        self.body.append(f'<path d="M{x1:.2f} {y1:.2f}L{x2:.2f} {y2:.2f}" stroke="{color}" '
                         f'stroke-width="{width}" fill="none" stroke-dasharray="'
                         +('7 4' if dashed else 'none')+'"/>')

    def dot(self, x, y, method):
        col = COLOR[method]
        if method == "Trace":
            self.body.append(f'<rect x="{x-4:.2f}" y="{y-4:.2f}" width="8" height="8" fill="{col}"/>')
        else:
            fill = "white" if method == "Original" else col
            self.body.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4" fill="{fill}" '
                             f'stroke="{col}" stroke-width="1.8"/>')

    def finish(self):
        return "".join(self.body+["</g></svg>\n"])


def ticks(arr):
    lo, hi = min(0., min(arr)), max(0., max(arr))
    unit = max((hi-lo)/5., 1.e-8)
    base = 10.**math.floor(math.log10(unit))
    step = next(z*base for z in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) if z*base >= unit)
    a, b = math.floor(lo/step), math.ceil(hi/step)
    if b == a:
        b += 1
    return [i*step for i in range(a, b+1)]


def datum(p, q):
    return q["users"] if p[0]=="4" else q["db"] if p[0]=="8" else q["elements"]//1000


def records(p, table):
    # The 28,000-element endpoint at 12 dB is also a point of panel 8a.
    return [r for r in table if r["panel"]==p or (p=="9" and r["case"]==16)]


def chart(panel, summary, paired):
    title, xname = TITLES[panel]
    c = Canvas(title)
    c.label(32, 45, f"{panel.upper()}    /    "+title, 27, bold=True)
    c.label(32, 76, "Two-stage policies     /     100 W     /     25 cells     /     +3 dB protected SINR     /     1,000 channels per setting",
            16, color=MUTED)
    for j, (m, text) in enumerate((("Original", "Original proxy"), ("Null", "Orthogonal complement"),
                                   ("Trace", "Complement with matched trace"))):
        x = [36, 327, 739][j]
        c.line(x, 111, x+38, 111, COLOR[m], 2.4, m=="Original")
        c.dot(x+19, 111, m)
        c.label(x+49, 117, text, 16, color=COLOR[m], bold=True)
    for j, text in enumerate(("Physical voltage in phase design", "Double voltage in phase design")):
        left = 87+575*j
        c.label(left, 161, text, 19, bold=True)
        c.line(left, 174, left+474, 174, INK, 1.5)
    for row, (key, label, factor) in enumerate(ROWS):
        values = records(panel, summary if row==0 else paired)
        if row:
            values = [q for q in values if q["reference"]=="Original"]
        sel = "rate_se" if not row else key.removesuffix("_change")+"_paired_se"
        xs = sorted({datum(panel, q) for q in values})
        ys = ticks([(q[key]+s*1.96*q[sel])*factor for q in values for s in (-1, 1)])
        for j, name in enumerate(("Trust", "Normalized")):
            left, top = 87+575*j, 220+245*row
            width, height = 474, 158
            def X(a):
                return left+12+(width-24)*(a-xs[0])/(xs[-1]-xs[0])
            def Y(a):
                return top+height*(ys[-1]-a)/(ys[-1]-ys[0])
            c.label(left, top-17, label, 15, bold=True)
            for y in ys:
                c.line(left, Y(y), left+width, Y(y), MUTED if y==0. else GRID, 1.2)
                c.label(left-10, Y(y)+4, f"{y:.4g}", 13, "end", MUTED)
            for x in xs:
                c.label(X(x), top+height+24, str(x), 13, "middle", MUTED)
            if row==3:
                c.label(left+width*.5, top+height+50, xname, 15, "middle", bold=True)
            for method in COLOR:
                if row and method=="Original":
                    continue
                z = [q for q in values if q["scale"]==name and q["metric"]==method]
                z.sort(key=lambda q: datum(panel, q))
                if [datum(panel,q) for q in z] != xs:
                    raise ValueError("incomplete sweep")
                prev = None
                col = COLOR[method]
                for q in z:
                    x = X(datum(panel, q)) + {"Original": 0, "Null": -6, "Trace": 6}[method]
                    y, span = q[key]*factor, 1.96*q[sel]*factor
                    if prev:
                        c.line(*prev, x, Y(y), col, 2.1, method=="Original")
                    prev = x, Y(y)
                    c.line(x, Y(y-span), x, Y(y+span), col, 1.6)
                    for y0 in (y+span, y-span):
                        c.line(x-3.5, Y(y0), x+3.5, Y(y0), col, 1.5)
                    c.dot(x, Y(y), method)
    c.line(32, 1196, 1158, 1196, GRID, 1.5)
    c.label(32, 1224, "Changes subtract the original proxy in the same column. All beams use the physical voltage for transmission.", 15)
    c.label(32, 1254, "Overlap measures channel energy in the protected row space. Interference is received power from the hotspot beams.", 15)
    c.label(32, 1284, "Whiskers span ±1.96 standard errors. All trials remain, including local stop failures. Marker offsets separate the methods.",
            14, color=MUTED)
    return c.finish()


def charts(summary, paired):
    return {f"projection-{p}.svg": chart(p, summary, paired) for p in TITLES}
