"""Digitize 54 Fig. 10 values from a locally supplied 120 dpi page render.

No simulation results or curve matching enter this measurement. The page is
never written or redistributed. Pixel coordinates below are specific to the
printed page 3662 layout of DOI 10.1109/TWC.2023.3309957.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image

# Approximate marker heights manually located at the 6 HU ticks.
# Each row is ordered by *satellite dB*, according to line style.
GUIDES = {
    'AO': [[265, 266, 264, 260, 245, 240], [265, 244, 223, 213, 206, 198],
           [265, 188, 169, 157, 146.5, 138.2]],
    'TwoStage': [[265, 271.5, 271.5, 266.5, 249.8, 255.3], [264, 242.4, 230.5, 222.5, 225, 208],
                 [252, 192, 178.6, 162.9, 165.5, 149]],
    'NoRIS': [[336.5, 331.7, 326.6, 322, 317.4, 313.4], [336.2, 313, 298.7, 288.5, 280.4, 272.8],
              [324.1, 265.8, 245.1, 232.8, 222.8, 214.8]]
}
X = np.linspace(79.9921875, 281.48046875, 6) * (120/72)
TOP, BOTTOM = 79.62109375*(120/72), 212.921875*(120/72)


def require(v, why):
    if not v:
        raise ValueError(why)


def ordinate(pixel):
    return float(2 + 12 * (BOTTOM - pixel) / (BOTTOM - TOP))


def segment(weight, j, which, guides, trim, radius):
    # Exclude endpoint symbols and the legend. Other strokes of the same
    # colour can coincide at the first HU. Exclude those ambiguous columns.
    x = np.arange(weight.shape[1]) + .5
    y = np.arange(weight.shape[0]) + .5
    x0, x1 = X[j:j+2]
    t = (x-x0)/(x1-x0)
    rough = guides[:, j, None]*(1-t) + guides[:, j+1, None]*t
    valid = (x > x0+trim) & (x < x1-trim)
    for k in range(3):
        if k != which:
            valid &= abs(rough[k] - rough[which]) > 2.75
    idx = np.flatnonzero(valid)
    r = rough[which, idx]
    w = weight[:, idx] * (abs(y[:, None] - r) <= radius)
    w[(y[:, None] < 140) & (x[idx] < 420)] = 0
    mass = w.sum(axis=0)
    keep = mass > .25
    mass = mass[keep]
    yy = (y @ w[:, keep]) / mass
    t = t[idx][keep]
    require(len(t) >= 7 and np.ptp(t) > .18, f'too little unambiguous line ink at {j+1}, {which}')
    A = np.column_stack([1-t, t])
    robust = np.ones(len(t))
    for _ in range(5):
        w = np.sqrt(robust * np.minimum(1., mass))
        beta, _, rank, _ = np.linalg.lstsq(A*w[:, None], yy*w, rcond=None)
        require(rank == 2, 'rank of graphic segment')
        resid = yy - A@beta
        robust = np.minimum(1., .25/np.maximum(abs(resid), 1e-12))
    require(np.median(abs(resid)) < .4, 'graphic residual')
    return beta, dict(columns=len(t), span=float(np.ptp(t)), fitted_ends=beta.tolist(),
                      median_residual_px=float(np.median(abs(resid))))


def read_chart(path, references):
    raw = Path(path).read_bytes()
    with Image.open(path) as f:
        require(f.size == (1020, 1320) and f.mode == 'RGB', 'expected full 120 dpi RGB page')
        pixels = np.asarray(f, float) / 255.
    red, green, blue = pixels.transpose(2, 0, 1)
    colors = {'AO': red-blue, 'TwoStage': np.minimum(red, blue)-green, 'NoRIS': blue-red}
    rows, segments = [], []
    for scheme, color in colors.items():
        guide = np.asarray(GUIDES[scheme])
        for k, db in enumerate((0, 10, 20)):
            fits = []
            for trim, radius in ((6, 2.75), (8, 2.5), (5, 3.0)):
                lines = []
                for j in range(5):
                    est, diag = segment(np.maximum(color, 0.), j, k, guide, trim, radius)
                    lines.append(est)
                    if trim == 6:
                        segments.append(dict(scheme=scheme, db=db, left_U=j+1, **diag))
                fits.append(np.asarray(lines))
            for j in range(6):
                values = []
                for lines in fits:
                    if j > 0:
                        values.append(lines[j-1, 1])
                    if j < 5:
                        values.append(lines[j, 0])
                mid = float(np.median(values))
                spread = float(max(abs(np.asarray(values) - mid)))
                require(abs(mid - guide[k, j]) <= 2.5, 'check legend or marker seed')
                val = ordinate(mid)
                # At least one pixel of reading uncertainty. Sensitivity to
                # the chosen line mask is added, with a separate warning for
                # overlapping first markers. This is not a statistical CI.
                overlap = j == 0 and np.min(abs(np.delete(guide[:, j], k)-guide[k, j])) < 3
                sensitivity = (1 + spread + (1 if overlap else 0)) * 12 / (BOTTOM-TOP)
                item = dict(scheme=scheme, satellite_db=db, U=j+1, raster_px=mid,
                            raster_rate=val, max_mask_shift_px=spread,
                            overlapping_first_marker=bool(overlap), reading_allowance=sensitivity,
                            reference_rate=val, source='120_dpi_raster')
                if db == 20 and j == 0:
                    v = references[scheme]
                    require(abs(v-val) < sensitivity, 'independent first-vertex check')
                    item.update(reference_rate=v, reading_allowance=.05,
                                source='previous_pdf_vector_vertex', raster_minus_vertex=val-v)
                rows.append(item)
    require(len(rows) == 54 and len(segments) == 45, 'missing curve segments')
    return dict(doi='10.1109/TWC.2023.3309957', figure=10, printed_page=3662,
                raster_sha256=hashlib.sha256(raw).hexdigest(), dpi=120,
                unit='bit/s/Hz', x_HUs_px=X.tolist(), y_top_14_px=TOP, y_bottom_2_px=BOTTOM,
                rows=rows, segments=segments, input_to_optimization=False, author_data_verified=False,
                display_allowance_is_statistical_tolerance=False, full_paper_pass=False)


def main_page(path):
    vertex = Path(__file__).resolve().parents[3] / 'tools/hotspot-case13-fig10-comparison-v1/recorded-comparison.json'
    refs = json.loads(vertex.read_text(encoding='utf8'))['results']
    return read_chart(path, {r['scheme']: r['graphical_rate_approx'] for r in refs})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('page_png', type=Path)
    print(json.dumps(main_page(parser.parse_args().page_png), indent=2, allow_nan=False))
