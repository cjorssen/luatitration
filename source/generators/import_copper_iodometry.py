#!/usr/bin/env python3
"""Discover a legacy analytical closure from explicit molecular/redox anchors."""
import argparse
import copy
import hashlib
import json
from import_iodometry import catalogue, ROOT
from import_dozzzaqueux import convert, apply_reviewed_corrections, lua


def catalogue_data(spec=None, supplement=None):
    parent=catalogue()
    if spec is None:
        spec=json.loads((ROOT/'data/copper-iodometry-selection.json').read_text())
    raw,audit=convert((ROOT/'data/sources/dozzzaqueux-3.53/base.equ').read_text(encoding='utf-8-sig'),parent['source_sha256'])
    apply_reviewed_corrections(raw,audit)
    records=raw['species'];records['I2(aq)']=copy.deepcopy(parent['species']['I2(aq)'])
    for correction in spec['reviewed_corrections']:
        r=records[correction['id']]
        assert r['source_lines']==correction['source_lines'] and r['log_beta']==correction['original_log_beta']
        assert r['reaction']['log_k']==correction['original_log_beta']
        r['original_log_beta']=r['log_beta'];r['original_reaction']=copy.deepcopy(r['reaction'])
        r['reviewed_correction']=copy.deepcopy(correction)
        r['log_beta']=correction['reviewed_log_beta'];r['reaction']['log_k']=r['log_beta']
    if supplement is not None:
        supplement(records)
    anchors=spec['anchors'];cache={};accounting={} 
    def discover(name):
        if name in anchors:return copy.deepcopy(anchors[name])
        if name in cache:return cache[name]
        r=records[name];cache[name]=None
        if r['reference']:return None
        pools={}
        for dep,n in r['dependencies'].items():
            sub=discover(dep)
            if sub is None:return None
            for k,v in sub.items():pools[k]=pools.get(k,0)+n*v
        if any(v<0 for v in pools.values()):return None
        cache[name]={k:v for k,v in pools.items() if v};return cache[name]
    admitted={}
    for name,r in sorted(records.items()):
        pools=discover(name)
        if pools is None:accounting[name]='outside declared reaction anchors';continue
        assert r['status']=='structurally-valid',(name,r['issues'])
        assert r['phase'] in ('aqueous','solid','solvent'),name
        accounting[name]='solvent definition' if r['phase']=='solvent' else 'reaction species'
        if r['phase']!='solvent':admitted[name]=pools
    rows={}
    def visit(name):
        if name in rows:return
        rows[name]=copy.deepcopy(records[name])
        for dep in records[name]['dependencies']:visit(dep)
    for name in admitted:visit(name)
    for name in set(rows)-set(admitted):accounting[name]='thermodynamic definition only'
    refs=spec['pool_references']
    contract={'schema':1,'profile':'controlled-molar/'+spec['id'],
      'on':{'components':['charge','copper','iodine','sulfur_units','reduced','oxidized','acetate','sodium','potassium','nitrate'],'rows':{}},
      'off':{'components':['charge']+list(refs),'rows':{}},
      'domain':{'kind':'copper-iodometry','pH_min':3,'pH_max':4,
        'iodine_zero_species':['I2(aq)','I3[-]'],
        'iodine_species':[k for k,r in rows.items() if k in admitted and r['atoms'].get('I',0)],
        'sulfur_species':[k for k,r in rows.items() if k in admitted and r['atoms'].get('S',0)],
        'copper_species':[k for k,r in rows.items() if k in admitted and r['atoms'].get('Cu',0)]},
      'potential_reference':'relative to I3-/I- standard potential, plus explicit reference offset',
      'seed_order':['H[+]','OH[-]','I[-]','I2(aq)','S4O6[2-]','S2O3[2-]','Cu[+]','Cu[2+]','Ethanoate(aq)','Na[+]','K[+]','NO3[-]']}
    def transform(r,terms):
        b=dict(r['basis']);beta=r['log_beta']
        for name,n in terms.items():
            beta-=n*records[name]['log_beta']
            for k,v in records[name]['basis'].items():b[k]=b.get(k,0)-n*v
        return b,beta
    for name,pools in admitted.items():
        r=rows[name]
        b,beta=transform(r,{refs[k]:v for k,v in pools.items()})
        h=b.pop('H[+]',0);b.pop('H2O',None)
        assert all(abs(v)<1e-10 for v in b.values()),(name,b)
        contract['off']['rows'][name]={'coefficients':pools,'log_beta':beta,'protons':h}
        cu=sum(pools.get(k,0) for k in ('copper_zero','copper_I','copper_II'))
        iodine=pools.get('iodide',0)+2*pools.get('iodine_zero',0)
        u=pools.get('thiosulfate',0)+2*pools.get('tetrathionate',0)
        oxidized=2*pools.get('copper_II',0)+pools.get('copper_I',0)+2*pools.get('iodine_zero',0)+2*pools.get('tetrathionate',0)
        reduced=2*cu+iodine+u-oxidized
        coeff={'copper':cu,'iodine':iodine,'sulfur_units':u,'reduced':reduced,'oxidized':oxidized}
        for k in ('acetate','sodium','potassium','nitrate'):coeff[k]=pools.get(k,0)
        coeff={k:v for k,v in coeff.items() if v}
        b,beta=transform(r,{'Cu[+]':cu,'S2O3[2-]':u,'Ethanoate(aq)':pools.get('acetate',0)})
        factor=2*b.get('O2(aq)',0)
        assert abs(2*factor+cu-oxidized)<1e-10,(name,factor,oxidized)
        beta-=factor*records['I2(aq)']['log_beta']
        for k in ('H[+]','H2O','O2(aq)'):b[k]=b.get(k,0)-factor*records['I2(aq)']['basis'].get(k,0)
        for k in ('Cu[2+]','I[-]','Na[+]','K[+]','NO3[-]'):b.pop(k,None)
        h=b.pop('H[+]',0);b.pop('H2O',None)
        assert all(abs(v)<1e-10 for v in b.values()),(name,b)
        contract['on']['rows'][name]={'coefficients':coeff,'log_beta':beta,'protons':h}
    # Copper retains an oxidized capacity of one in Cu(I): equivalence is O-Cu-U=0.
    # The core supports one balance difference; use the remaining original balances
    # without changing tolerances until a multi-coordinate residual is qualified.
    on=contract['on']['rows'];assoc=parent['association_logK'];couples=[]
    for ox,red,coefficient,electrons in [('I3[-]','I[-]',3,2),('I2(aq)','I[-]',2,2),('S4O6[2-]','S2O3[2-]',2,2),('Cu[2+]','Cu[+]',1,1)]:
        couples.append(dict(ox=ox,red=red,red_coefficient=coefficient,protons=0,electrons=electrons,
          relative_logK=assoc/2-(on[ox]['log_beta']-coefficient*on[red]['log_beta'])/electrons))
    contract['couples']=couples
    rows['Acide éthanoïque(aq)']['public_id']='CH3COOH(aq)';rows['Ethanoate(aq)']['public_id']='CH3COO-'
    aliases={r.get('public_id',k):k for k,r in rows.items()}
    aliases.update({'CH3COOH':'Acide éthanoïque(aq)','Acetic acid':'Acide éthanoïque(aq)','Acetate-':'Ethanoate(aq)'})
    data={k:copy.deepcopy(v) for k,v in parent.items() if k not in ('species','content_sha256','public_aliases','reference_only_species','review_limitations')}
    data.update(id=spec['id'],species=rows,public_aliases=aliases,controlled_network=contract,
      parent_iodometry_sha256=parent['content_sha256'],review_limitations=spec['limitations'],
      source_selection=spec,reference_only_species=sorted(set(rows)-set(admitted)),
      calculation_requirement='Use model=equilibrium for the source-declared copper iodometry network')
    data['content_sha256']=hashlib.sha256(json.dumps(data,sort_keys=True,ensure_ascii=False,separators=(',',':')).encode()).hexdigest()
    return data,accounting


def products():
    data,accounting=catalogue_data();meta={k:v for k,v in data.items() if k!='species'}
    lines=['-- Generated by tools/import_copper_iodometry.py; see data/NOTICE.md.','local data = '+lua(meta),'data.species = {']
    lines+=['['+lua(k)+']='+lua(v)+',' for k,v in sorted(data['species'].items())];lines+=['}','return data','']
    return {'tex/luatex/luatitration/lua/luatitration-data-copper-iodometry.lua':'\n'.join(lines),
      'data/copper-iodometry-manifest.json':json.dumps(dict(meta,retained_records=sorted(data['species']),upstream_accounting=accounting),indent=2,ensure_ascii=False)+'\n'}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--check',action='store_true');args=parser.parse_args()
    for name,content in products().items():
        if args.check:assert (ROOT/name).read_bytes()==content.encode(),'Stale product: '+name
        else:(ROOT/name).write_text(content)
    print('Copper iodometry source checked.' if args.check else 'Copper iodometry source generated.')
