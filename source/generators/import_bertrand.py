#!/usr/bin/env python3
"""Source-anchor discovery for the isolated-oxide final Bertrand assay."""
import argparse
import copy
import json
from import_silver_thiocyanate import catalogue_data as fixed_catalogue
from import_dozzzaqueux import ROOT
from import_competition_extensions import emit
from reaction_supplement import seal


def catalogue_data():
    spec=json.loads((ROOT/'data/bertrand-selection.json').read_text())
    correction=spec['reviewed_correction']
    def correct(records):
        r=records[correction['id']]
        assert r['source_lines']==correction['source_lines']
        assert r['reaction']['log_k']==correction['original_protonation_logK']
        assert not any(correction['id'] in row['dependencies'] for row in records.values()), 'Correction requires descendant re-evaluation'
        r['original_log_beta']=r['log_beta'];r['original_reaction']=copy.deepcopy(r['reaction'])
        r['reviewed_correction']=copy.deepcopy(correction)
        r['log_beta']+=correction['reviewed_protonation_logK']-r['reaction']['log_k']
        r['reaction']['log_k']=correction['reviewed_protonation_logK']
    data,accounting=fixed_catalogue(spec,correct)
    rows=data['species'];contract=data['controlled_network'];on={}
    capacities={'copper_II':2,'copper_I':1,'copper_zero':0,
        'iron_III':1,'iron_II':0,'manganese_II':0,'manganese_III':1,
        'manganese_IV':2,'manganese_VI':4,'manganese_VII':5}
    fe=rows['Fe[2+]'];fe_ref=rows['Fe[3+]']
    iron_logk=fe['log_beta']-fe_ref['log_beta']
    for name,off in contract['off']['rows'].items():
        pools=off['coefficients'];r=rows[name]
        cu=sum(v for k,v in pools.items() if k.startswith('copper_'))
        iron=sum(v for k,v in pools.items() if k.startswith('iron_'))
        mn=sum(v for k,v in pools.items() if k.startswith('manganese_'))
        ox=sum(pools.get(k,0)*n for k,n in capacities.items())
        a=dict(copper=cu,iron=iron,manganese=mn,oxidized=ox,reduced=2*cu+iron+5*mn-ox)
        a.update({k:pools.get(k,0) for k in ('sulfate','sodium','potassium')})
        b=dict(r['basis']);beta=r['log_beta']
        for master,n in [('Cu[2+]',cu),('Fe[3+]',iron),('Mn[2+]',mn),
                         ('SO4[2-]',pools.get('sulfate',0))]:
            beta-=n*rows[master]['log_beta']
            for k,v in rows[master]['basis'].items():b[k]=b.get(k,0)-n*v
        q=b.pop('O2(aq)',0)
        assert abs(4*q-(ox-2*cu-iron))<1e-9,(name,q,ox)
        # Reference the electron chemical potential to Fe(III)/Fe(II).
        beta+=4*q*iron_logk
        b['H[+]']=b.get('H[+]',0)-4*q
        h=b.pop('H[+]',0)
        for k in ('H2O','Na[+]','K[+]'):b.pop(k,None)
        assert all(abs(v)<1e-10 for v in b.values()),(name,b)
        on[name]=dict(coefficients={k:v for k,v in a.items() if v},protons=h,log_beta=beta)
    contract['on']=dict(components=['charge','copper','iron','manganese','reduced','oxidized','sulfate','sodium','potassium'],rows=on)
    contract['seed_order']=['H[+]','OH[-]','Fe[3+]','Fe[2+]','Cu[2+]','Cu[+]','Mn[2+]','MnO4[-]','Mn[3+]','MnO4[2-]','SO4[2-]','Na[+]','K[+]']
    contract['couples']=[]
    for ox,red,n,h in [('Fe[3+]','Fe[2+]',1,0),('Cu[2+]','Cu[+]',1,0),('MnO4[-]','Mn[2+]',5,8),('Mn[3+]','Mn[2+]',1,0)]:
        contract['couples'].append(dict(ox=ox,red=red,red_coefficient=1,protons=h,electrons=n,
            relative_logK=-(on[ox]['log_beta']-on[red]['log_beta'])/n))
    contract['potential_reference']='relative to Fe(III)/Fe(II) standard potential, plus explicit reference offset'
    data['calculation_requirement']='Use model=equilibrium; redox=on for Bertrand oxide dissolution and final titration'
    return seal(data),accounting


def products():
    data,accounting=catalogue_data()
    result=emit(data,accounting,'bertrand')
    path='tex/luatex/luatitration/lua/luatitration-data-bertrand.lua'
    result[path]=result[path].replace('tools/import_competition_extensions.py','tools/import_bertrand.py',1)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--check',action='store_true');args=p.parse_args()
    for name,text in products().items():
        if args.check:assert (ROOT/name).read_bytes()==text.encode(),'Stale '+name
        else:(ROOT/name).write_text(text,encoding='utf-8')
    print('Bertrand source checked.' if args.check else 'Bertrand source generated.')
