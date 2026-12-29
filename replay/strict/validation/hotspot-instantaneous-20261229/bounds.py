"""Distribution-free comparisons for empirical CDFs with missing observations."""
from fractions import Fraction
import math


def intervals(values,total,probability,reading,error):
    """Bounds for the inverse empirical CDF, using the smallest x with F(x)>=p.

    Values are nonnegative rates. None means no finite upper bound.
    Reading error is an absolute horizontal interval, not sampling uncertainty.
    """
    data=sorted(values)
    missing=total-len(data)
    if not (data and missing>=0 and 0<probability<1 and error>=0):
        raise ValueError('population or probability')
    if min(data)<0 or not all(map(math.isfinite,data)):
        raise ValueError('rate values')
    rank=math.ceil(Fraction(str(probability))*total)
    lower=0. if rank<=missing else data[rank-missing-1]
    upper=None if rank>len(data) else data[rank-1]
    before=sum(x<reading-error for x in data)
    through=sum(x<=reading+error for x in data)
    comparison='unresolved' if missing else 'overlap'
    if before>=rank:
        comparison='strictly below'
    if through+missing<rank:
        comparison='strictly above'
    observed=sum(x<=reading for x in data)
    return dict(n=len(data),total=total,missing=missing,p=probability,rank=rank,
                reading=reading,allowance=error,known_quantile=data[math.ceil(Fraction(str(probability))*len(data))-1],
                possible_quantile=[lower,upper],cdf_at_reading=[observed/total,(observed+missing)/total],
                known_below_interval=before,known_through_interval=through,decision=comparison)
