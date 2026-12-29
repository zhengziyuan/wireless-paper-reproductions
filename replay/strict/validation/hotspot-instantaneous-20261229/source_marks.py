"""Digitization anchors in the original 720 by 540 chapter graphics.

Pixel origins are top-left. Readouts have plot resolution, not numerical-solver
precision. The ambiguous labels use the original panel identifiers throughout.
"""
import json
from pathlib import Path

FIVE = ('NoRIS','RandRIS','AO20','TwoStage','AO100')
PER_HU = ('NoRIS','RandRIS','AO','TwoStage')
COLORS = [(0,0,255),(237,177,32),(255,0,0),(255,0,255),(255,0,0)]
BARS = [(0,114,189),(250,237,0),(255,140,0),(149,26,171),(168,7,7)]
# Filename, x interval in pixels, printed abscissas, vertical calibration,
# and approximate marker centers in the order given in FIVE.
SWEEPS = {
    '4a': ('HUs_new_100',[68,711],list(range(1,7)),[476,12,7,31],[
        [441,406,357,317,279,235],[428,373,312,261,216,169],[387,301,223,165,116,65],
        [348,282,213,161,109,67],[352,278,197,130,75,27]]),
    '4b': ('HUs_closely_new_100',[68,711],list(range(1,7)),[474,12,6,20],[
        [463,430,422,437,407,380],[459,417,411,391,352,319],[334,318,262,229,181,155],
        [307,293,231,207,137,103],[307,254,174,144,76,37]]),
    '8a': ('rician',[69,706],list(range(0,25,3)),[466,11,4,48],[
        [144,183,219,264,312,358,395,426,428],[98,135,182,229,280,329,374,407,427],
        [46,85,125,176,230,278,322,354,373],[65,102,139,177,221,263,295,333,357],
        [32,65,108,160,211,254,290,320,348]]),
    '8b': ('single_rician_new',[69,708],list(range(0,22,3)),[466,11,4,15],[
        [228,232,239,248,266,289,320,428],[195,201,217,227,247,265,302,407],
        [128,130,134,143,154,161,164,269],[71,53,48,54,69,90,122,260],
        [99,91,81,76,77,89,124,254]]),
    '9': ('number_elemenst_new',[70,705],list(range(4000,28001,4000)),[471,9,18,30],[
        [419,419,419,419,419,419,419],[414,403,385,367,352,323,294],
        [341,280,225,192,165,132,102],[422,409,380,288,189,140,109],
        [337,270,205,154,106,67,35]])
}
TIME = ('computaiontime', [72,711],list(range(1,7)),[461,15,0,90],[
    [461,459,459,458,457,454],[360,334,307,289,258,229],
    [396,366,347,317,290,263],[295,241,195,147,91,38]])
BAR_Y = [[351,352,347,345,348,350],[324,335,357,328,303,296],
         [263,262,288,266,215,218],[222,330,320,207,42,190],[198,253,231,207,173,160]]
BAR_MEANS = [1.48,1.76,2.63,3.03,3.21]
# These are legend labels, not estimates based on bar heights.
USER_CDF = {'7a': ('path_rate_cdf_20DB',20,10,[1.47,1.78,3.21,2.88]),
            '7b': ('path_rate_cdf_10DB',10,20,[3.24,3.82,5.04,4.69])}


def scale(calibration, y):
    bottom,top,lo,hi=calibration
    return lo+(bottom-y)*(hi-lo)/(bottom-top)


def decode(s):
    return {label:[scale(s[3],y) for y in values] for label,values in zip(FIVE,s[4],strict=True)}

def sources(directory):
    """Optional local check against an existing set of author-chapter renders."""
    from hashlib import sha256
    import numpy as np
    from PIL import Image
    pin={}
    def get(name):
        p=Path(directory)/('chapter3_'+name+'.png')
        pin[name]=sha256(p.read_bytes()).hexdigest()
        with Image.open(p) as im:
            assert im.size==(720,540) and im.mode=='RGB'
            return np.asarray(im)
    def distance(points,x,y):
        return float(np.min(np.max(abs(points-[y,x]),axis=1)))
    readings={};support={}
    for label,s in [*SWEEPS.items(),('3',TIME)]:
        name,edges,ticks,cal,values=s
        im=get(name)
        u=np.linspace(*edges,len(ticks))
        colors=COLORS if label!='3' else [COLORS[i]for i in (2,0,2,0)]
        offsets=[]
        for c,series in zip(colors,values,strict=True):
            pts=np.argwhere((im==c).all(axis=2))
            offsets.append([round(distance(pts,x,y),3) for x,y in zip(u,series,strict=True)])
        support[label]=offsets
        readings[label]=dict(x=ticks,values=[list(map(lambda y: scale(cal,y),ys))for ys in values],
                             four_pixel_increment=4*(cal[3]-cal[2])/(cal[0]-cal[1]))
    bar=get('user_index_rate')
    measured=[]
    for i,color in enumerate(BARS):
        t=[]
        for j,x in enumerate(np.linspace(124,665,6)+(i-2)*16.5):
            origin=175 if j<4 else 13
            col=bar[origin:474,round(x)]
            runs=np.where((col==color).all(axis=1))[0]
            y=int(runs[0])+origin-2
            if abs(y-BAR_Y[i][j])>3:
                raise ValueError(f'Check bar {i}/{j} at {x}, {y} compared with estimate {BAR_Y[i][j]}')
            t.append(y)
        measured.append(t)
    readings['6']=dict(x=list(range(1,7)),values=[[scale([474,11,0,5.5],y)for y in s] for s in measured],
                        legend=BAR_MEANS,top_pixel=measured)
    for code,(name,printed,caption,means)in USER_CDF.items():
        get(name)
        readings[code]=dict(file_db=printed,caption_db=caption,means=means)

    fig2=get('convergence')
    counts=[10,20,40,60,80,100,120]
    y2=[[310,290,289,288,288,288,288],[272,252,251,251,251,251,251],
        [179,141,99,80,73,71,70]]
    support['2']=[]
    for col,curve in zip(COLORS[:3],y2,strict=True):
        p=np.argwhere((fig2==col).all(axis=2))
        support['2'].append([round(distance(p,66+634*j/120,y),3)for j,y in zip(counts,curve,strict=True)])
    readings['2']=dict(x=counts,values=[[scale([475,13,0,22],y)for y in row]for row in y2],
                       four_pixel_increment=4/21)
    fig5=get('sum_rate_cdf')
    x5=[[128,158,185],[168,213,261],[324,378,452],[423,458,492],[452,494,538]]
    support['5']=[]
    for col,xs in zip(COLORS,x5,strict=True):
        p=np.argwhere((fig5==col).all(axis=2))
        support['5'].append([round(distance(p,x,473-463*y),3) for x,y in zip(xs,[.1,.5,.9],strict=True)])
    readings['5']=dict(probabilities=[.1,.5,.9],quantiles=[[6+20*(x-69)/639 for x in xs]for xs in x5],
                       four_pixel_increment=80/639)
    return dict(raster_sha256=pin,readings=readings,nearest_color_pixels=support)

