"""Cross-check independent script labels, archived parameters and the rebuilt axes.

The compact inputs are scalar parameter summaries. No external workspace,
historical line drawing or proprietary MATLAB source is needed.
"""
from collections import defaultdict
import csv
import io
import json
import math
from pathlib import Path
from channel import need

HERE=Path(__file__).resolve().parent


def audit(q,root=HERE):
    rows=q['simulations']
    tables=defaultdict(dict)
    for row in rows:
        tab=tables[row['series']];i=row['label']
        need(i not in tab,'duplicate label')
        tab[i]=row
        need(row['U']+row['K']==16 and row['power_W']==25 and row['ground']==1,'downlink')
        need(row['rounding']==2000 and row['updates']in (20,100) and row['draws_requested']>0,'budgets')
        need(row['solver_status_mentions']==row['seed_calls']==0,'script fields')
        if row['rows'] is not None:
            need(row['rows']*row['columns']*row['subsurfaces']==row['area_count'],'nominal count')
    need(len(rows)==72 and q['files']==102,'selected sources')
    for n in (0,1,4):
        a=tables['axis'+str(n)]
        need(sorted(a)==list(range(1,7)),'user counts')
        for j,z in a.items():
            expected=15 if n==1 else 99
            need(z['U']==j and z['satellite']==expected and z['subsurfaces']==25,'user model')
    for j in range(0,28,3):
        s=tables['axis2'][j]
        need(s['satellite']==2**(j//3),'linear factor')
    for i in range(2,33,2):
        r=tables['count'][i]
        need(r['subsurfaces']==i and r['area_count']==28000*i and r['satellite']==100,'subsurface sweep')
    objects=defaultdict(list)
    for a in q['objects']:
        objects[a['label']].append(a)
    need(sorted(objects)==list(range(600,4201,600)),'all object labels')
    raw=json.loads((root/'instant-inputs.json').read_bytes())['records']
    data=io.StringIO(newline='')
    writer=csv.writer(data,lineterminator='\n')
    writer.writerow(['series','file_label','cells','rows','columns','implied_total','amplitude',
                     'updates','saved_distinct','matches_saved_plate','paper_elements_per_cell'])
    for i in range(1,8):
        k=600*i
        base=tables['plate2'][k]
        need((base['subsurfaces'],base['rows'],base['columns'])==(20,15,2*i),'reference script')
        amp=base['gain']
        rec=[s for s in raw if s['parameters']['M']==20 and abs(s['parameters']['cas_PL']-amp)<1.e-13]
        need(rec and len({q['layout']for q in rec})==1,'saved coordinates')
        for tag in ('plate0','plate1','axis3','plate2'):
            t=tables[tag][k]
            matched=all(all(abs(t[a]-w[a])<1.e-13 for a in ('subsurfaces','rows','columns','gain'))
                        for w in objects[k])
            need(matched==(tag=='plate2'or tag=='plate0'and k!=3000),'parameter matching')
            need(t['area_count']==(k if matched else 4200),'file name vs area')
            need(abs(t['gain']-5/t['subsurfaces']*i/7)<1.e-12,'amplitude')
            writer.writerow([tag,k,t['subsurfaces'],t['rows'],t['columns'],t['area_count'],
                    format(t['gain'],'.11g'),t['updates'],len(objects[k]),int(matched),4000*i])
    return data.getvalue()


if __name__=='__main__':
    q=json.loads((HERE/'script-settings.json').read_bytes())
    need(audit(q).encode('utf8')==(HERE/'plate-labels.csv').read_bytes(),'label comparison')
    print('Checked',len(q['simulations']),'simulation scripts and',len(q['objects']),'distinct files.')
