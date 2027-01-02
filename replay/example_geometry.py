"""Extract the positional data and scalar settings used by the example.

The full hotspot archive also contains historical diagnostics. Those
fields are absent from example-data/instant-inputs.json.
"""
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
SOURCE='origins/hotspot/instant-inputs.json'
EXAMPLE='example-data/instant-inputs.json'


def minimal(b):
    d=json.loads(b)
    layout='bore_sight pos_RIS pos_array pos_unit pos_user'.split()
    keep=('B_u D G_R J K M N P_T T_cs U cas_PL ground initial iterations k k_b '
          'k_r lambda_c protected rand_size satellite').split()
    layouts=[{k:row[k]for k in layout}for row in d['layouts']]
    points=[]
    for item in d['records']:
        params={k:item['parameters'][k]for k in keep if item['parameters'].get(k)is not None}
        if not all(isinstance(x,(int,float))for x in params.values()):
            raise ValueError('scalar settings')
        row=dict(layout=item['layout'],parameters=params)
        if row not in points:
            points.append(row)
    return (json.dumps(dict(layouts=layouts,records=points),separators=(',',':'),allow_nan=False)+'\n').encode('ascii')


def compare():
    if minimal((ROOT/SOURCE).read_bytes())!=(ROOT/EXAMPLE).read_bytes():
        raise ValueError('hotspot initial condition file')


if __name__=='__main__':
    compare()
    print('OK  hotspot geometry and parameters only')
