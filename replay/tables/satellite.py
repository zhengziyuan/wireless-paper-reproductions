"""Check version and unit choices for the two satellite parameter tables."""
from pathlib import Path
import json
import math
import sys
from copy import deepcopy

HERE=Path(__file__).resolve().parent
HOT=HERE.parent/'strict'/'hotspot-satcom'
sys.path.insert(0,str(HOT))
from final_ieee_scene import scene_from_config

CO='cooperative-satcom'
HS='hotspot-satcom'


def require(x,message):
    if not x:
        raise ValueError(message)


def read(p):
    return json.loads(p.read_text(encoding='utf8'))


def equal(a,b):
    if isinstance(b,list):
        return isinstance(a,list) and len(a)==len(b) and all(equal(u,v) for u,v in zip(a,b))
    return type(a) in (float,int) and math.isfinite(a) and a==b


def check(data,config):
    initial=data['hotspot']
    coop=data['cooperative']
    legacy=data['historical_overrides']
    require(set(legacy)=={'kappa_ground_statistical_db','nhu_statistical_sinr_db'},'branch keys')
    require(legacy['kappa_ground_statistical_db']==20 and legacy['nhu_statistical_sinr_db']==-3,'historical values')
    require(not initial.keys() & legacy.keys(),'branch separation')
    groups={CO:coop,HS:{**initial,**legacy}}
    starts={CO:791,HS:674}
    sizes={CO:16,HS:20}
    rows=data['source_rows']
    require(len(rows)==36,'row count')
    mapped=0
    bindings=0
    for paper,settings in groups.items():
        subset=[v for v in rows if v['paper']==paper]
        require(len(subset)==sizes[paper],'per-source row count')
        lines=[v['line'] for v in subset]
        require(lines==list(range(starts[paper],starts[paper]+sizes[paper])),'source order')
        require(len(set(v['name'] for v in subset))==sizes[paper],'identities')
        expected='GT_pattern_reference' if paper==CO else 'ESA_pattern_reference'
        for v in subset:
            require(len(v['row_sha256'])==64,'row identity')
            checks=v['checks']
            require((not checks)==(v['name']==expected),'external antenna reference')
            if checks:
                mapped+=1
            for term in checks:
                key=term['key']
                require(key in settings and equal(settings[key],term['value']),'numeric setting '+key)
                require(term['unit']==data['units'][paper][key],'unit '+key)
                bindings+=1
    require(mapped==34,'numeric rows')
    # Each list below is a distinct, manually checked source. Line order is
    # irrelevant for the comparison with the published cooperative table.
    printed=data['cooperative_table_i']
    require(set(printed)==set(coop)-{'geo_power_w','geo_longitude_deg','lu_separation_deg','satellite_separation_deg'},'journal keys')
    for key,number in printed.items():
        require(equal(number,coop[key]),'journal parameter '+key)
    require(coop['U']==2 and data['cooperative_user_overrides']=={'4':6,'5':6},'user counts')
    require(coop['geo_power_w']==2*1000 and coop['frequency_hz']==12*10**9,'unit conversion')
    require(coop['interference_to_noise_db']==-12.2 and coop['noise_dbm']==-94,'noise and threshold')
    require(initial['leo_height_m']==550*1000 and initial['frequency_hz']==12*10**9 and
            initial['bandwidth_hz']==200*10**6 and initial['power_w']==100,'orbit, band or power')
    for key,value in initial.items():
        require(equal(config['reported'][key],value),'journal baseline '+key)
    cases=[]
    for beta in (0,10,20):
        for u in range(1,7):
            scene=scene_from_config(config,u,beta)
            z=scene['reported']
            require((z['U'],z['K'],z['N'],z['J'],z['M'])==(u,16-u,16,16,25),'user sweep')
            require(z['kappa_ground_db']==0 and z['nhu_statistical_sinr_db']==3,'final defaults')
            require(z['kappa_satellite_db']==beta and scene['tuned_not_reported']['monte_carlo_realizations']==1000,'budget')
            cases.append([u,z['K'],beta,10**(beta/10),10**(z['nhu_statistical_sinr_db']/10)])
    return dict(source_rows=len(rows),numeric_rows=mapped,bindings=bindings,external_patterns=2,
                settings=cases,interference_ratio=10**(-12.2/10),noise_W=10**((-94-30)/10),
                old_target=10**(-3/10),old_ground_factor=10**(20/10),
                hotspot_thermal_noise_W=1.380649e-23*initial['temperature_k']*initial['bandwidth_hz'],
                journal_ground_factor=1,journal_target=10**(3/10))

def controls(data,config):
    trials=[('cooperative','geo_power_w',2), ('cooperative','leo_height_m',550),
            ('cooperative','kappa_ground_db',20),('cooperative','U',6),
            ('cooperative','interference_to_noise_db',12.2),
            ('historical_overrides','nhu_statistical_sinr_db',3),
            ('historical_overrides','kappa_ground_statistical_db',0),
            ('hotspot','subsurface_elements',[100,100]),('hotspot','ris_hu_distance_m',100),
            ('hotspot','nhu_sinr_db',-3),('hotspot','power_w',1600),
            ('cooperative_table_i','U',6),('cooperative_user_overrides','4',2),
            ('reported','kappa_ground_db',20),('reported','nhu_statistical_sinr_db',-3)]
    for group,key,value in trials:
        t=deepcopy(data)
        c=deepcopy(config)
        (c if group=='reported' else t)[group][key]=value
        try:
            check(t,c)
        except ValueError:
            continue
        raise ValueError('accepted mutation '+group+'/'+key)
    return len(trials)


def verify():
    d=read(HERE/'parameters.json')
    c=read(HOT/'statistical_final_ieee_defaults_config.json')
    v=check(d,c)
    expected=read(HERE/'comparison.json')
    compare(v,expected['python'])
    mat=expected['matlab']
    compare(v,mat)
    require(controls(d,c)==expected['python_rejections']==15,'Python controls')
    require(mat['rejections']==15,'MATLAB controls')
    print('Checked 36 table rows, 34 numeric rows,',v['bindings'],'parameter bindings, 18 cases and 30 negative controls')


def compare(v,mat):
    require(set(v)==set(mat)-{'rejections'},'result keys')
    for key,a in v.items():
        if key=='settings':
            for x,y in zip(a,mat[key],strict=True):
                require(all(math.isclose(u,w,rel_tol=1e-13) for u,w in zip(x,y,strict=True)),'case discrepancy')
        else:
            require(math.isclose(a,mat[key],rel_tol=1e-13),'language discrepancy '+key)


if __name__=='__main__':
    verify()

