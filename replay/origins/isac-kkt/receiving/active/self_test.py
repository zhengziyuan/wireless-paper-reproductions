"""Offline checks. The trial controller is not solved again in this test."""
import json
import math
import re
from xml.etree import ElementTree as ET

import numpy as np

from positions import BASE, IDS, PS, replay, references, controls, read, need, rows
from direct import direct, stable, status, mask, perturb
from visibility import check_ray
from channels import rotation
from audit_direct import study
from obstruction import stress
from outcomes import evidence


def invariance(root):
    """An intentionally inert test ray distinguishes an ignored slot from an active one."""
    table = references()[0]
    worst = []
    for case in (2, 32):
        raw, q = controls(case, root, table)
        original = direct(raw)
        d = status(original, q)
        w, phase, a = q
        fake = raw.subset(np.arange(len(a)))
        R = rotation(a[:,:3])
        # Both unused directions become tangential. The actual field must
        # be invariant. At exponent zero the old guard now vetoes them all.
        fake.bs.u[:, -2:] = R[:,:,:2].transpose(0,2,1)
        altered = direct(fake)
        test = status(altered, q)
        for k in ('field','utility','rate','nmse','g','side','rays'):
            need(np.array_equal(d[k],test[k]), 'inactive slot affected direct calculation')
        if not raw.b:
            need(not stable(fake, fake.channels(a)).any(), 'old test responds to inert rays')
        # A real user path is a positive control.
        fake.bs.u[:, 0] *= -1.
        live = direct(fake).channels(a)[0]
        need(np.max(abs(live-d['field']))>1.e-3, 'active-ray change must affect the field')
        # Central angular differences away from switches. The field can be
        # sampled outside a mechanical box when checking a local derivative.
        idx = np.flatnonzero(d['c']>1.e-4)[:6]
        need(len(idx)==6, 'smooth deterministic sample')
        test = original.subset(idx)
        for axis in range(3):
            h=2.e-7
            values=[]
            for sign in (1,-1):
                v=a[idx].copy()
                v[:,axis]+=sign*h
                y=test.field(test.channels(v),phase[idx])
                values.append(test.metrics(w[idx],y)['utility'])
            estimate=(values[0]-values[1])/(2*h)
            reference=d['g'][idx,axis]
            worst.extend(abs(estimate-reference)/np.maximum(1.,abs(reference)))
    error=float(max(worst))
    need(error<2.e-6, 'angular finite differences')
    return dict(disconnected_controls=200, central_derivatives=len(worst), max_error=error)


def chart(folder):
    """Recover x coordinates and endpoint bars from the SVG, without the plot generator."""
    data=rows(folder/'comparison.csv')
    image=ET.parse(folder/'effects.svg')
    points={g.attrib['id']:g for g in image.findall('.//{*}g[@id]')}
    need(len(points)==len(data)==40, 'number of paired effects')
    text=image.findall('.//{*}text')
    upper=[float(t.text) for t in text if (t.get('x')=='650.0' or t.get('x')=='650')
           and t.get('text-anchor')=='middle']
    need(len(upper)==2 and upper[0]==upper[1] and upper[0]>0, 'axis labels')
    worst=0.
    for r in data:
        name=f"setting-{r['id']}-{r['role']}"
        g=points[name]
        x=198.+452.*float(r['delta_utility'])/upper[0]
        dx=452.*float(r['delta_utility_se'])/upper[0]
        command=g.find('{*}path').get('d')
        match=re.fullmatch(r'M([\d.]+) ([\d.]+)L([\d.]+) ([\d.]+)',command)
        need(match and match[2]==match[4], 'horizontal uncertainty bar')
        worst=max(worst,abs(float(match[1])-(x-dx)),abs(float(match[3])-(x+dx)))
        symbol=list(g)[4]
        if symbol.tag.endswith('circle'):
            pos=float(symbol.get('cx'))
        elif symbol.tag.endswith('rect'):
            pos=float(symbol.get('x'))+4.5
        else:
            pos=float(symbol.get('d').split()[0][1:])
        worst=max(worst,abs(pos-x))
        need([a.text for a in g.findall('{*}text')][1:]==[
            r['promoted'],r['clear']+' / '+r['starts']], 'displayed counts')
    need(worst<.0051, 'figure accuracy after decimal rounding')
    return dict(points=len(data),max_svg_units=worst)


def native_checks(root, base, extra):
    direct_records=[read(root/f'native-{s}.json') for s in ('0-57','57-390')]
    joint_records=[read(root/f'paired-{s}.json') for s in ('0-15','15-390')]
    for series in (direct_records,joint_records):
        need(series[0]['first']==0 and series[0]['stop']==series[1]['first']
             and series[1]['stop']==390, 'nonoverlapping verification ranges')
    main=read(root/'native-0-390.json')
    joint=read(root/'paired-0-390.json')
    for field in ('states','ordinary','clear','moved','valid','contacts'):
        need(main[field]==base['total'][field],'complete native check of '+field)
        need(sum(d[field] for d in direct_records)==base['total'][field],
             'MATLAB check of '+field)
    for field in ('ordinary_disputes','clear_disputes','guard_disputes','released',
                  'native_side_disputes','physical_switch_disputes','old_switch_disputes'):
        need(sum(d[field] for d in direct_records)==0, 'main comparison '+field)
    for d in direct_records:
        need(d['min_A']>1.e-14 and d['min_B']>1.e-20 and d['min_guard_clearance']>0.,
             'direct numerical thresholds')
    event = np.sum([r['per_arm'] for r in joint_records],axis=0)
    need(np.array_equal(event,joint['per_arm']),'complete native restart counts')
    need(sum(t['states'] for t in joint_records)==joint['states'],'paired scope')
    for j,name in enumerate(('band','neighbor','legacy','physical')):
        u=extra['methods'][name]
        need(np.array_equal(event[j,:4],[u['starts'],u['clear'],u['improved'],u['promoted']]),
             ('all endpoints and promotions', name, event[j].tolist()))
    need(np.all(event[:,4]==0) and np.all(event[:,7]==0),'matching native promotions')
    errors={k:max(float(d['maximum'][k]) for d in direct_records+joint_records)
            for k in ('rate','nmse','utility','power','angle','digital','gradient',
                      'ordinary','conic','side','finite','relativeA','relativeB')}
    need(max(errors[k] for k in ('rate','nmse','utility','power','angle','finite'))<1.e-8,
         'native physical errors')
    need(max(errors[k] for k in ('digital','gradient','ordinary','conic','side'))<2.e-6,
         'native residual errors')
    return dict(accepted_scope=sum(r['states'] for r in direct_records),
                extra_scope=sum(r['states'] for r in joint_records),
                extra_guard_disputes=sum(r['guard_disputes'] for r in joint_records),
                extra_nominal_edge=int(event[:,5].sum()),kept_nominal_edge=int(event[:,6].sum()),
                maximum=errors)


def disputed_guards(root):
    """Find and independently re-evaluate native/Python near-floor disagreements."""
    from decimal import Decimal, localcontext
    from follow import endpoint_name, ROLES
    report=read(root/'paired-0-390.json')
    detail=[]
    for item in report['conflicts']:
        i,seed,role,kept,trial=map(int,item[:5])
        name=ROLES[role-1]
        r,=(r for r in rows(root / endpoint_name(name,i)) if int(r['seed'])==seed)
        need(not kept and not int(r['promote']), 'no unresolved guard on adopted endpoints')
        x=direct(PS[i].active([seed]))
        a=np.array([[float(r['x']),float(r['y']),float(r['z']),0.,0.,0.]])
        if trial:
            a=perturb(a,x.limits,trial-1)
        c=mask(x.channels(a))[0]
        idx=int(np.argmin(abs(c)))
        precise=check_ray(PS[i],seed,1,idx,a[0,:3],68)
        again=check_ray(PS[i],seed,1,idx,a[0,:3],46)
        with localcontext() as ctx:
            ctx.prec=60
            need(abs(again-precise)<Decimal('1e-43'),'two decimal precisions')
            margin=abs(precise)-Decimal('1e-9')
        need(abs(float(precise)-c[idx])<=3.e-15 and abs(abs(c[idx])-item[5])<3.e-15,
             'consistent near-threshold cosines')
        detail.append(dict(id=i,seed=seed,arm=name,probe=trial,column=idx+1,
                           python=float(abs(c[idx])),matlab=item[5],decimal_margin=float(margin),
                           gain=float(r['gain']) if trial==0 else item[9]))
    need(len(detail)==report['guard_disputes']+sum(a[5] for a in report['per_arm']),
         'all guard disagreements disclosed')
    return detail


def verify(root=BASE):
    report=replay(root)
    base, original=study(root)
    challenge, probes=stress(root)
    extra, outputs=evidence(root,root)
    for population in (original,probes,outputs):
        for key, expected in population.items():
            need((root/key).read_text(encoding='utf-8')==expected, 'file mismatch: '+key)
    return dict(recovered=report, physical=base['total'], zero_probes=challenge['counts'],
                mutation=invariance(root), figure=chart(root),
                native=native_checks(root,base,extra), disagreements=disputed_guards(root),
                checked_derived_files=len(original)+len(probes)+len(outputs))


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
