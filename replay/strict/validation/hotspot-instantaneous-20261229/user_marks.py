"""Sample four user CDFs without assigning the conflicting channel labels."""
from pathlib import Path
import hashlib
import numpy as np
from source_marks import COLORS, PER_HU, USER_CDF
from instant import need

# Axis endpoints (left, right, top, bottom). A trace already above p at
# the left axis implies a left-censored reading within six pixels of zero.
AXES={'7a':(71,706,10,477),'7b':(72,707,12,475)}
CENTERS={
 '7a':[[71,155,206],[71,71,269],[71,193,584],[71,159,570]],
 '7b':[[192,251,290],[72,293,350],[72,340,407],[210,273,549]]
}


def user_marks(directory,identities):
    from PIL import Image
    out={}
    for key,(name,db,caption,legend) in USER_CDF.items():
        path=Path(directory)/('chapter3_'+name+'.png')
        need(hashlib.sha256(path.read_bytes()).hexdigest()==identities[name],'source identity')
        with Image.open(path)as im:
            need(im.size==(720,540)and im.mode=='RGB','RGB canvas')
            a=np.asarray(im)
        left,right,top,bottom=AXES[key]
        prob=[.1,.5,.9]
        quantiles=[];evidence=[]
        for tag,rgb,xs in zip(PER_HU,COLORS[:4],CENTERS[key],strict=True):
            y,x=np.where((a==rgb).all(axis=2))
            lane=[];support=[]
            for cx,p in zip(xs,prob,strict=True):
                cy=bottom-p*(bottom-top)
                if cx==left:
                    # The vertical lines for the other schemes can obscure
                    # each other. Check the first colored segment to the right.
                    ok=(x>=left)&(x<=left+6)&(y>=top)&(y<=cy-2)
                    need(ok.any(),f'left-censored ordinate {key} {tag} {p}')
                    xx=x[ok];yy=y[ok]
                    m=np.argmax(yy)
                    support.append([int(xx[m]),int(yy[m]),round(cy,3)])
                    lane.append(0.)
                else:
                    ok=(abs(x-cx)<=12)&(abs(y-cy)<=6)
                    need(ok.any(),f'missing support {key} {tag} {p}')
                    xx=x[ok];yy=y[ok]
                    m=np.argmin(abs(yy-cy)**2+.2*(xx-cx)**2)
                    support.append([int(xx[m]),int(yy[m]),round(cy,3)])
                    lane.append((cx-left)*14/(right-left))
            evidence.append(support)
            quantiles.append(lane)
        out[key]=dict(file_db=db,caption_db=caption,means=legend,
                    probabilities=prob,quantiles=quantiles,centers=CENTERS[key],
                    support=evidence,six_pixel_increment=84/(right-left))
    return out
