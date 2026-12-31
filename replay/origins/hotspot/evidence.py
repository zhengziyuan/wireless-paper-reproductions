"""Checks for JSON round trips across different math libraries."""
import math


def compare(actual,expected,label='root',tol=1.e-10):
    if isinstance(expected,dict):
        if not isinstance(actual,dict) or actual.keys()!=expected.keys():raise ValueError(label+' fields')
        for key,v in expected.items():compare(actual[key],v,label+'.'+key,tol)
    elif isinstance(expected,list):
        for i,(x,y)in enumerate(zip(actual,expected,strict=True)):
            compare(x,y,label+f'[{i}]',tol)
    elif type(expected)is float:
        if type(actual)is bool or not math.isclose(actual,expected,rel_tol=tol,abs_tol=tol):
            raise ValueError(label+' numerical value')
    elif type(actual)!=type(expected)or actual!=expected:
        raise ValueError(label+' label or count')
