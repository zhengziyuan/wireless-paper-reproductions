"""Rebuild all non-timing simulation columns from a pinned archive checkout.

Only small public records at commit 3c90ac18549e82651c3ee5ac411a60a0ae71056c
are needed. No author data, optimizers or historical process handles are used.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

from read_vector import HERE, SCHEMES, ticks, require

BANK = 'strict/validation/cooperative-Fig2-11-corrected183-20261019-v1/'
POWER = 'strict/validation/cooperative-Fig2-Fig3-final-source-power24-20261019-v1/'
U6P = 'strict/validation/cooperative-Fig4-Fig5-Python24-unfitted-20261020-v1/'
U6M = 'strict/validation/cooperative-Fig4-Fig5-native24-unfitted-20261020-v1/'
RATE = 'strict/validation/cooperative-Fig12-corrected192-20261019-v1/data/'
FILES = dict(
    bank=BANK+'all183_dual_2928_scheme_performance_rows.csv',
    figures=BANK+'Fig2_11_all2064_dual_plotted_ordinates_and_unfitted_reference.csv',
    mapping=BANK+'FIGURE_SOURCE_CASE_MAPPING_AND_REMAINING_AUTHOR_REQUIREMENTS_V1.json',
    power=POWER+'all24_dual_full8_final_source_corrected_power_performance.json',
    power_plot=POWER+'Fig2_Fig3_all384_fresh_dual_plotted_ordinates_and_unfitted_reference.csv',
    py=U6P+'ACTUAL_COMPLETE_PYTHON24_FIG4_FIG5_UNFITTED_REFERENCE_AND_REUSED_SCIENCE_BINDINGS_V1.json',
    mat=U6M+'ACTUAL_NATIVE24_FIG4_FIG5_UNFITTED_REFERENCE_REUSED_SCIENCE_AND_SAVED_PYTHON192_V1.json.gz',
    pcsv=U6P+'Python24_Fig4_Fig5_192_unfitted_original_EPS_ordinates.csv',
    mcsv=U6M+'Native24_Fig4_Fig5_192_unfitted_EPS_and_saved_Python_ordinates.csv',
    eps=U6M+'original_EPS_Fig4_Fig5_vector_coordinates_and_calibration.json',
    rate=RATE+'all192-dual-language-source-bound-sumrates-and-unfitted-source-gaps.json',
)
LANES = ('python','matlab')


def table(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def blob(path):
    if path.suffix=='.gz':
        with gzip.open(path) as f:
            raw=f.read(2000000)
        require(len(raw)<2000000,'size of archived report')
        return json.loads(raw)
    return json.loads(path.read_text('utf-8-sig'))


def put(container,key,item):
    require(key not in container,('duplicate',key))
    container[key]=item


def equal(y,z):
    require(math.isclose(float(y),float(z),abs_tol=1e-12,rel_tol=2e-13),('inconsistent',y,z))


def read_u2(paths):
    bank, states, power = {}, {}, {}
    rules = {t['figure']:t for t in blob(paths['mapping'])['figures']}
    curves = {label:(sweep,method) for label,sweep,method in rules[11]['curve_mapping']}
    for r in table(paths['bank']):
        method,lang,index = r['scheme'],r['language'],int(r['ordinal'])
        require(method in SCHEMES and lang in LANES and 0<=index<183,'bank key')
        sinr = [float(r[f'LU{i}_SINR_linear']) for i in [1,2]]
        equal(min(sinr),r['minimum_SINR_linear'])
        corrected = method in ('MR-S-TS','MR-TTS-TS')
        require(r['origin']==('corrected_Algorithm3_TS' if corrected else 'unchanged_six_legacy_curve_view'),'TS path')
        put(bank,(lang,index,method),(r['sweep'],float(r['x']),sinr))
    require(len(bank)==183*8*2,'complete original U=2 bank')
    # Replacements for 2,3 use the final ground factors. Do not copy any
    # unaffected-looking column from the older 10 dB power sweep.
    power_data = blob(paths['power'])
    require(power_data['all48_case_lanes_four_actual_saved_gate_closures_admitted'] is True and
            power_data['all384_same_actual_state_fields_pass'] is True and
            power_data['all8_methods_and1000_draws_fresh_at_corrected_kappaR'] is True,'corrected power records')
    for point in power_data['cases']:
        fig,index,config = point['figure'],point['ordinal'],point['full_reported_scene']
        require(fig in (2,3) and index in rules[fig]['ordinals'] and config['U']==2,'power index')
        require(config['kappa_ground_db']==config['kappa_leo_db']==(20 if fig==2 else 0),'factors')
        equal(config['power_w'], point['value'])
        for lang in LANES:
            for method,record in point[lang]['schemes'].items():
                sinr = record['evaluation']['sinr']
                require(method in SCHEMES and record['independent_four_stage_closure_admitted'] is True,'power method')
                require(sinr==record['sinr'] and len(sinr)==2,'power per-user values')
                equal(min(sinr),record['min_sinr'])
                put(power,(lang,index,method),(point['sweep'],point['value'],sinr))
    require(len(power)==384,'power cardinality')
    for segment,source,size in [('figures',bank,2064),('power_plot',power,384)]:
        rows = table(paths[segment])
        require(len(rows)==size,'plotted count')
        seen=set()
        for r in rows:
            fig,label,index,lang = int(r['figure']),r['label'],int(r['ordinal']),r['language']
            require(index in rules[fig]['ordinals'],'ordinal')
            sweep,method = curves[label] if fig==11 else (rules[fig]['sweep'],label)
            actual,x,sinr = source[lang,index,method]
            require(sweep==actual,'sweep binding')
            equal(x,r['x'])
            equal(min(sinr),r['minimum_SINR_linear'])
            j = min(range(len(ticks(fig))),key=lambda i:abs(x-ticks(fig)[i]))
            equal(x,ticks(fig)[j])
            key = fig,label,j,lang
            seen.add(key)
            if fig>=6 or segment=='power_plot':
                put(states,key,(index,sinr,float(r['historical_author_EPS_y'])))
        require(len(seen)==size,'plotted uniqueness')
    for r in blob(paths['rate'])['all192_derived_points']:
        label,index,lang = r['original_source_curve_label'],r['original_full_bank_case_ordinal'],r['language']
        sweep,x,sinr = bank[lang,index,r['method']]
        require(sweep==r['sweep'] and sinr==r['saved_per_user_equivalent_SINR'],'rate state')
        require(r['original_method_converged_and_full_stops_carried'] is True and
                r['original_final_state_physical_and_phase_gates_carried'] is True and
                all(v is True for v in r['original_point_gates'].values()),'rate gates')
        equal(x,r['actual_bank_interference_to_noise_ratio'])
        equal(x,r['original_plot_threshold_labeled_W'])
        j=round(x*100)-1
        equal(x,ticks(12)[j])
        value = math.fsum(math.log2(1+v) for v in sinr)
        for z in ('actual_sum_rate_bpsHz','independently_derived_MP100_sum_rate','independently_derived_MP80_sum_rate'):
            equal(value,r[z])
        put(states,(12,label,j,lang),(index,sinr,None))
    require(len(states)==1872,'U=2 in final comparison')
    return states


def read_u6(paths):
    eps = blob(paths['eps'])
    configs, states = {}, {}
    for lang,lane,name,report,compact in [('python','python','Python','py','pcsv'),
                                          ('matlab','native','native','mat','mcsv')]:
        data=blob(paths[report])
        plotted={(r['point_id'],r['method']):r for r in table(paths[compact])}
        points={p['point_id']:p for p in data['points']}
        require(len(points)==len(data['points'])==24 and len(plotted)==len(data['rows'])==192,'U=6 sizes')
        for r in data['rows']:
            code,fig,method,j=r['point_id'],r['figure'],r['method'],r['ordinal_one_based']-1
            p,t=points[code],plotted[code,method]
            cfg=p['scientific_configuration']['reported']
            h=r['configuration_SHA256']
            require(h==p['configuration_SHA256']==t['configuration_SHA256']==configs.setdefault(code,h),'configuration')
            require(cfg['U']==6 and cfg['J']==3 and cfg['K']==1 and cfg['N']==16 and cfg['M']==25,'U=6 scene')
            require(cfg['power_w']==50 and cfg['kappa_ground_db']==10 and cfg['kappa_geo_db']==30,'U=6 power or K')
            require(fig in (4,5) and cfg['kappa_leo_db']==(20 if fig==4 else 0) and method in SCHEMES,'U=6 sweep')
            require(0<=j<12 and j+1==p['ordinal_one_based'],'ordinal')
            x=ticks(fig)[j]
            for a in (r['nominal_paired_INR'],p['normalized_INR'],cfg['interference_to_noise_ratio']):
                equal(x,a)
            for gate in (name+'_saved_science_PASS','producer_same_handle_natural0_sourceclosed',
                         'result_configuration_and_science_binding_pass'):
                require(r[gate] is True and p[gate] is True and t[gate]=='True',gate)
            sinr=r['all6_'+lane+'_SINR_linear']
            require(len(sinr)==6,'per-user coverage')
            y=min(sinr)
            for a in (r,t):
                equal(y,a[lane+'_minSINR_linear'])
            # EPS y increases downwards. One stored coordinate unit is .001.
            left,bottom,top = (48,431,14) if fig==4 else (56,429,4.5)
            curve,=[c for c in eps[str(fig)]['curves'] if c['label']==method]
            ex,ey=curve['original_all_path_coordinates'][j]
            ref=(bottom-ey)*top/(bottom-10)
            dx=.11*.001/(606-left)
            dy=top*.001/(bottom-10)
            equal(ref,curve['y'][j])
            for a in (r,t):
                equal(ex,a['original_vector_x'])
                equal(ey,a['original_vector_y'])
                equal(.01+(ex-left)*dx*1000,a['original_mapped_x'])
                equal(ref,a['original_mapped_y_linear_SINR'])
                equal(dy,a['EPS_full_y_ordinate_rounding_step'])
                equal(y-ref,a['signed_difference_from_EPS'])
                require(str(abs(y-ref)<=dy)==str(a['within_one_full_EPS_ordinate_step']),'EPS flag')
            if lang=='matlab':
                py=min(states[fig,method,j,'python'][1])
                equal(py,r['python_minSINR_linear'])
                equal(y-py,r['native_minus_python'])
            put(states,(fig,method,j,lang),(code,sinr,ref))
    require(len(states)==384 and len(set(configs.values()))==24,'complete paired U=6 configurations')
    return states,configs


def collect(root):
    paths={k:root/v for k,v in FILES.items()}
    source={FILES[k]:hashlib.sha256(v.read_bytes()).hexdigest() for k,v in paths.items()}
    states=read_u2(paths)
    other,configs=read_u6(paths)
    states.update(other)
    require(len(states)==2256,'dual coverage')
    out=[]
    for fig,label,j,lang in sorted(states):
        if lang!='python':
            continue
        code,py,eps=states[fig,label,j,lang]
        same,mat,eps2=states[fig,label,j,'matlab']
        require(same==code and eps==eps2,'lane mismatch')
        out.append(dict(figure=fig,method=label,ordinal=j,bank_id=code,eps=eps,python=py,matlab=mat))
    return dict(rows=out,configurations=configs,sources=source)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive',type=Path)
    actual=collect(ap.parse_args().archive)
    require(actual==blob(HERE/'per-user.json'),'archive mismatch')
    print('Verified',len(actual['rows']),'aligned comparisons from',len(actual['sources']),'files.')
