#!/usr/bin/env python3
"""Reviewed source anchors for coupled ligands and final indirect assays."""
import argparse
import copy
import json
from import_dozzzaqueux import ROOT
from import_silver_thiocyanate import catalogue_data as discover
from import_competition_extensions import emit
from import_iodometry import catalogue as iodine_catalogue
from compile_legacy_exchange import compile_exchange
from reaction_supplement import add, seal

SUFFIXES = ('phenanthroline','ferrioxalate','indirect-iodometry','ethanol-final')
IRON = dict(base='Fe[2+]',capacity=1,pools={'iron_II':[1,0],'iron_III':[1,1]})
MANGANESE = dict(base='Mn[2+]',capacity=5,pools={
    'manganese_II':[1,0],'manganese_III':[1,1],'manganese_IV':[1,2],
    'manganese_VI':[1,4],'manganese_VII':[1,5]})
FE_COUPLE = ('Fe[3+]','Fe[2+]',1,1,0)


def catalogue_data(suffix):
    assert suffix in SUFFIXES
    spec = json.loads((ROOT/('data/'+suffix+'-selection.json')).read_text())
    def supplement(rows):
        if suffix == 'phenanthroline':
            provenance = spec['phen_protonation_reference']
            for name,h,beta in [('HPhen[+]',1,4.93),('H2Phen[2+]',2,6.22)]:
                add(rows,name,dict(C=12,H=8+h,N=2),h,
                    {'o-phénantroline':1,'H[+]':h},beta,provenance)
            for name,r in rows.items():
                if 'o-phénantroline' in name and name.startswith(('Fe', 'Co')):
                    spec.setdefault('public_ids',{})[name] = r['public_id'].replace('o-phenanthroline','Phen')
            spec['public_ids']['o-phénantroline'] = 'Phen(aq)'
        if suffix == 'ferrioxalate':
            c=spec['reviewed_correction'];r=rows[c['id']]
            assert r['source_lines']==c['source_lines'] and r['reaction']['log_k']==c['original_protonation_logK']
            assert not any(c['id'] in v['dependencies'] for v in rows.values())
            r['original_log_beta']=r['log_beta'];r['original_reaction']=copy.deepcopy(r['reaction'])
            r['reviewed_correction']=c
            r['log_beta']+=c['reviewed_protonation_logK']-r['reaction']['log_k']
            r['reaction']['log_k']=c['reviewed_protonation_logK']
        if suffix == 'indirect-iodometry':
            rows['I2(aq)']=copy.deepcopy(iodine_catalogue()['species']['I2(aq)'])
            c=spec['reviewed_corrections'][0];r=rows[c['id']]
            assert r['source_lines']==c['source_lines'] and r['log_beta']==c['original_log_beta']
            r['original_log_beta']=r['log_beta'];r['original_reaction']=copy.deepcopy(r['reaction'])
            r['reviewed_correction']=c;r['log_beta']=c['reviewed_log_beta'];r['reaction']['log_k']=r['log_beta']
    data,accounting=discover(spec,supplement)
    if suffix=='ethanol-final':
        data['species']['Acide éthanoïque(aq)']['public_id']='CH3COOH(aq)'
        data['species']['Ethanoate(aq)']['public_id']='CH3COO-'
        data['public_aliases'].update({'CH3COOH':'Acide éthanoïque(aq)',
            'CH3COOH(aq)':'Acide éthanoïque(aq)','CH3COO-':'Ethanoate(aq)'})
    if suffix == 'phenanthroline':
        groups=dict(iron=IRON,
            cobalt=dict(base='Co[2+]',capacity=1,pools={'cobalt_II':[1,0],'cobalt_III':[1,1]}),
            cerium=dict(base='Ce[3+]',capacity=1,pools={'cerium_III':[1,0],'cerium_IV':[1,1]}))
        couples=[FE_COUPLE,('Co[3+]','Co[2+]',1,1,0),('Ce[4+]','Ce[3+]',1,1,0)]
    elif suffix == 'ferrioxalate':
        groups=dict(iron=IRON,manganese=MANGANESE,
            carbon=dict(base='Acide oxalique(aq)',base_units=2,capacity=1,
                pools={'oxalate':[2,0],'carbonate':[1,1]}))
        couples=[FE_COUPLE,('MnO4[-]','Mn[2+]',1,5,8)]
    elif suffix == 'ethanol-final':
        groups=dict(iron=IRON,chromium=dict(base='Cr[3+]',capacity=3,
            pools={'chromium_III':[1,0],'chromium_VI':[1,3]}))
        couples=[FE_COUPLE,('Cr2O7[2-]','Cr[3+]',2,6,14)]
    else:
        groups=dict(iodine=dict(base='I[-]',capacity=1,pools={'iodide':[1,0],'iodine_zero':[2,2]}),
            sulfur_units=dict(base='S2O3[2-]',capacity=1,pools={'thiosulfate':[1,0],'tetrathionate':[2,2]}),
            inorganic_sulfur=dict(base='SO3[2-]',capacity=2,pools={'sulfite':[1,0],'sulfate':[1,2]}))
        couples=[('I2(aq)','I[-]',2,2,0),('I3[-]','I[-]',3,2,0),('S4O6[2-]','S2O3[2-]',2,2,0),('SO4[2-]','SO3[2-]',1,2,2)]
    compile_exchange(data,groups,couples,'I2(aq)' if suffix=='indirect-iodometry' else 'Fe[3+]')
    contract=data['controlled_network']
    def capacity(name,weights):
        contract['on']['components'].append(name)
        for row in contract['on']['rows'].values():
            n=sum(row['coefficients'].get(k,0)*v for k,v in weights.items())
            if n:row['coefficients'][name]=n
    if suffix=='ferrioxalate':
        capacity('manganese_capacity',{'manganese':5})
        contract['on']['balance_differences']={'oxidized':'carbon','reduced':'manganese_capacity'}
    elif suffix=='ethanol-final':
        contract['on']['balance_differences']={'oxidized':'iron'}
    elif suffix=='phenanthroline':
        capacity('sample_capacity',{'iron':1,'cobalt':1})
        contract['on']['balance_differences']={'oxidized':'sample_capacity'}
    if suffix=='indirect-iodometry':
        contract['on']['balance_differences']={
            'oxidized':{'inorganic_sulfur':2,'sulfur_units':1},'reduced':'iodine'}
        contract['seed_order']=['H[+]','OH[-]','SO3[2-]','SO4[2-]','I[-]','I2(aq)','S4O6[2-]','S2O3[2-]','Acide gluconique','Na[+]','K[+]']
        # Keep the existing iodine hydrolysis upper bound; external release and
        # oxidation are performed before this final acidic analytical stage.
        contract['domain']=dict(kind='thiol-iodometry',pH_max=8,
            iodine_zero_species=[n for n,r in contract['off']['rows'].items() if r['coefficients'].get('iodine_zero')])
    return seal(data),accounting


def products():
    result={}
    for suffix in SUFFIXES:
        data,accounting=catalogue_data(suffix)
        generated=emit(data,accounting,suffix)
        path='tex/luatex/luatitration/lua/luatitration-data-'+suffix+'.lua'
        generated[path]=generated[path].replace('tools/import_competition_extensions.py','tools/import_combined_assays.py',1)
        result.update(generated)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--check',action='store_true');args=p.parse_args()
    for name,content in products().items():
        if args.check:assert (ROOT/name).read_bytes()==content.encode(),'Stale '+name
        else:(ROOT/name).write_text(content,encoding='utf-8')
    print('Combined assay sources checked.' if args.check else 'Combined assay sources generated.')
