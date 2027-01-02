"""Compare tables across math libraries without relaxing counts or labels."""
import csv
import io
from math import isclose,isfinite
from numbers import Real,Integral
from aperture import need


def same(a,b,field='record',atol=1.e-9,rtol=1.e-10):
    if isinstance(a,dict):
        need(isinstance(b,dict)and set(a)==set(b),field+' keys')
        for key,v in a.items():same(v,b[key],field+'.'+str(key),atol,rtol)
    elif isinstance(a,(list,tuple)):
        need(isinstance(b,(list,tuple))and len(a)==len(b),field+' length')
        for i,(x,y)in enumerate(zip(a,b)):same(x,y,f'{field}[{i}]',atol,rtol)
    elif isinstance(a,Integral):
        need(isinstance(b,Integral)and isinstance(a,bool)==isinstance(b,bool)and a==b,field)
    elif isinstance(a,Real):
        need(isinstance(b,Real)and isfinite(a)and isfinite(b) and
             isclose(a,b,rel_tol=rtol,abs_tol=atol),field)
    else:need(a==b,field)


def tabular(text,path):
    ref=path.read_text(encoding='utf8')
    if ref==text:return
    def cell(v):
        if not ('.'in v or 'e'in v.lower()):return v
        try:return float(v)
        except ValueError:return v
    def parse(s):
        data=csv.reader(io.StringIO(s))
        return [next(data),*[[cell(x)for x in row]for row in data]]
    same(parse(text),parse(ref),path.name)
