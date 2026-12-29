"""Count every language obligation exactly once across the two source editions."""
import json
from pathlib import Path
import re

HERE=Path(__file__).resolve().parent
PAPERS=["mis-communications","mis-sensing","rotatable-isac","two-timescale-ma","cooperative-satcom","hotspot-satcom"]
LIMITS=[(7,11),(2,16),(2,17),(3,20),(2,13),(2,10)]
LANGUAGES=('python','matlab')
COLUMNS=('model','numerics','physical','stopping','cross_language','reference')


def read(p):
    return json.loads(p.read_text(encoding='utf8'))


def need(x,msg):
    if not x:
        raise ValueError(msg)


def digest(s):
    need(isinstance(s,str) and re.fullmatch('[0-9a-f]{64}',s),'source digest')


def expected():
    for k,(lo,hi) in zip(PAPERS,LIMITS,strict=True):
        for f in range(lo,hi+1):
            yield k,'figure',f
        if k.endswith('-satcom'):
            yield k,'table',1


def ids(key):
    k,kind,n=key
    return [f'{k}-{kind}{n:02d}-{lang}' for lang in LANGUAGES]


def verify_index(records):
    need(set(records)=={'source_commit','catalogues','legacy_manifest_sha256','edition_manifest_sha256','entries','illustrations'},
         'catalogue fields')
    need(records['source_commit']=='3c90ac18549e82651c3ee5ac411a60a0ae71056c','source version')
    for k in ('legacy_manifest_sha256','edition_manifest_sha256'):
        digest(records[k])
    need(len(records['catalogues'])==6,'catalogue count')
    for paper,item,(lo,hi) in zip(PAPERS,records['catalogues'],LIMITS,strict=True):
        need(item['paper']==paper and item['figures']==(11 if paper==PAPERS[4] else hi),'source identities')
        need(item['tables']==int(paper.endswith('-satcom')),'table count')
        digest(item['source_sha256'])
        digest(item['catalogue_sha256'])
    drawings=[(p,i) for p,(lo,_) in zip(PAPERS,LIMITS,strict=True) for i in range(1,lo)]
    need([(v['paper'],v['number']) for v in records['illustrations']]==drawings and len(drawings)==12,'illustrations')
    for v in records['illustrations']:
        need(v['provenance'] and v['reason'],'excluded item provenance')
    result=[]
    for item,key in zip(records['entries'],expected(),strict=True):
        p,kind,n=key
        need((item['paper'],item['kind'],item['number'])==key,'source order')
        need(item['ids']==ids(key),'language bindings')
        result.extend(item['ids'])
        add=p==PAPERS[4] and n in (12,13)
        need(item['edition']==('journal-addition' if add else 'source-catalogue'),'source edition')
        if add:
            digest(item['journal_sha256'])
        for a in item['assets']:
            if a is not None:
                digest(a)
        if p in PAPERS[:2]:
            seq=[1,1,600,108,48] if p==PAPERS[0] else [1,1,1,1,1,24,24,20,20,18,18,24,24,6,6]
            need(item['configurations']==seq[n-(7 if p==PAPERS[0] else 2)],'MIS count')
    need(len(set(result))==len(result)==154,'two languages and 77 targets')
    return result


if __name__=='__main__':
    labels=verify_index(read(HERE/'sources.json'))
    print('Checked',len(labels),'language entries and 12 illustrations')

def validate_isac(settings):
    keys=['power-b0','power-b2','bs-count','users','rotation','rho']
    figures=[[2,4,6],[3,5,7],[8,9,10],[11,12,13],[14,15,16],[17]]
    count=0
    for group,key,ids_ in zip(settings,keys,figures,strict=True):
        need(group['family']==key and group['source_figures']==ids_,'ISAC group')
        rows=group['original_case_settings']
        n=len(rows)
        count+=n
        need(group['original_schemes_per_scene']==6 and group['original_channels_per_point']==100,'ISAC budget')
        need(n==group['original_points'] and n*100==group['original_full_scene_jobs_per_language']
             and n*600==group['original_full_AO_jobs_per_language'],'ISAC workload')
        axis=[[26,28,30,32,34],[26,28,30,32,34],[4,5,6,7,8],[2,3,4,5,6],list(range(0,91,9))*5,
              [a*10**b for b in range(-1,3) for a in range(1,10)]+[1000]][keys.index(key)]
        for j,(t,p) in enumerate(zip(rows,axis,strict=True)):
            need(t['family']==key and t['figures']==ids_ and abs(t['point']-p)<1e-12,'ISAC point')
            need(t['b']==(0 if key in ('power-b0','bs-count') else 2),'ISAC exponent')
            need(t['K']==(p if key=='users' else 3 if key=='bs-count' else 2),'ISAC users')
            need(t['bs_shape']==([2,4] if key=='users' else [1,p] if key=='bs-count' else [2,2]),'ISAC array')
            need(abs(t['rho']-(p if key=='rho' else 10))<1e-12,'ISAC weight')
            need(abs(t['power']-(10**((p-30)/10) if key.startswith('power-') else 1))<1e-12,'ISAC power')
            if key=='rotation':
                a,b=[('BS',90),('BS',45),('BS',0),('RIS',45),('RIS',0)][j//11]
                need(t['rotation_legend']==dict(swept_array=a,other_fixed_half_width_deg=b),'ISAC angles')
    need(count==112,'ISAC input settings')
    return count

