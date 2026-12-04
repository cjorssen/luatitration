#!/usr/bin/env python3
"""Import pinned, explicitly reviewed MINTEQ v4 closures without source blending.

Development only. Source molal conventions are retained. This catalogue is
available for data/preparation APIs; legacy numerical profiles must reject it.
"""
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import re

import audit_reference_data as reader
from import_dozzzaqueux import lua, clean

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'data/sources/phreeqc-b0b3be7'
SELECTION=ROOT/'data/minteq-v4-silver-chloride-selection.json'
MODULE='tex/luatex/luatitration/lua/luatitration-data-minteq-v4-silver-chloride.lua'


def canonical(value):
    return json.dumps(value,sort_keys=True,ensure_ascii=False,separators=(',',':'))


def identity(name,phase):
    if phase=='solid': return name+'(s)'
    if name=='H2O': return name
    match=re.search(r'([+-])(\d*)$',name)
    if match: return name[:match.start()]+'['+(match[2] or '')+match[1]+']'
    return name+'(aq)'


def public(name):
    return re.sub(r'\[(\d*)([+-])\]$',lambda m:('^'+m[1] if m[1] not in ('','1') else '')+m[2],name)


def discover(records,masters):
    """Closure of explicit defining reactions, not a general chemical inventory."""
    names=set(masters);included=set(masters);changed=True
    while changed:
        changed=False
        for row in records:
            if row['section']!='SOLUTION_SPECIES': continue
            target=row['right'][0][0]
            if target in ('e-','H2','O2'): continue
            if all(n in names for n,k in row['left']+row['right'][1:]):
                included.add(target)
                if target not in names: names.add(target);changed=True
    phases={r['name'] for r in records if r['section']=='PHASES' and
            all(n in names for n,k in r['left'][1:]+r['right'])}
    return included,phases


def convert(parsed,selection):
    if selection.get('discovery'):
        selection=expand_contract(parsed,selection)
    records=parsed['records'];index=defaultdict(list)
    molecular=selection.get('molecular_pools',{})
    def formula(name):
        # MINTEQ's Fe(OH)2.7Cl.3 uses a leading-dot stoichiometric factor.
        # Normalize only for composition parsing, preserving the source text.
        name=re.sub(r'(?<=[A-Za-z)])\.(?=\d)', '0.', name)
        for master,review in molecular.items():
            token=re.sub(r'[+-]\d*$', '', master)
            if not review.get('review') or not re.fullmatch(r'[A-Z][a-z]+',token):
                raise ValueError('Molecular pool requires explicit token/formula review')
            name=name.replace(review['public_token'],token)
            name=re.sub(r'(?<![A-Za-z])'+token+r'(?![a-z])','('+review['formula']+')',name)
        return reader.formula(name)
    for row in records: index[row['section'],row['name']].append(row)
    discovered=discover(records,selection['masters'])
    omitted=selection.get('excluded_phases',{})
    if any(not name.endswith('(g)') or not reason or name not in discovered[1] for name,reason in omitted.items()):
        raise ValueError('Only explicitly reviewed reachable gas phases may be excluded')
    discovered=(discovered[0],discovered[1]-set(omitted))
    if discovered!=(set(selection['aqueous']),set(selection['phases'])):
        raise ValueError('Selected dataset does not equal the reviewed master-reaction closure')
    weights={};master_provenance={}
    for raw in parsed['masters']:
        parts=raw['text'].split()
        if len(parts)>=5 and parts[0] in reader.ELEMENTS:
            if parts[0] in weights: raise ValueError('Duplicate atomic-weight master')
            weights[parts[0]]=float(parts[4]);master_provenance[parts[0]]=raw
    species={};lookup={name:identity(name,'aqueous') for name in selection['aqueous']}
    chosen_keys=set()
    for section,names in [('SOLUTION_SPECIES',selection['aqueous']),('PHASES',selection['phases'])]:
        for name in names:
            rows=index[section,name]
            if len(rows)!=1: raise ValueError('Missing or duplicate selected definition: '+name)
            if section=='PHASES' and name.endswith('(g)'): raise ValueError('Gas phases are not qualified: '+name)
            source=rows[0];chosen_keys.add(source['key']);opts=reader.options(source)
            if any(k not in ('log_k','delta_h','gamma','analytic','analytical','analytical_expression') for k in opts):
                raise ValueError('Unsupported selected option: '+name)
            if source['balance']['status']!='balanced':
                atoms_balance=defaultdict(float);charge_balance=0
                for sign,side in [(-1,source['left']),(1,source['right'])]:
                    for term,n in side:
                        atoms,z=formula(term)
                        for element,amount in atoms.items(): atoms_balance[element]+=sign*n*amount
                        charge_balance+=sign*n*z
                if clean(atoms_balance) or abs(charge_balance)>1e-10:
                    raise ValueError('Unbalanced selected molecular reaction: '+name)
            if source['log_k_25'] is None or not math.isfinite(source['log_k_25']): raise ValueError('Missing, nonfinite or unsupported log K: '+name)
            for key,values in opts.items():
                if len(values)!=1: raise ValueError('Repeated selected option: '+name+' / '+key)
            phase='solid' if section=='PHASES' else ('solvent' if name=='H2O' else 'aqueous')
            target_id=identity(name,phase);formula_name=source['left'][0][0] if phase=='solid' else name
            atoms,charge=formula(formula_name)
            if phase=='solid' and charge: raise ValueError('Charged pure phase')
            for atom in atoms:
                if atom not in weights: raise ValueError('Missing source atomic weight: '+atom)
            reference=name in selection['masters'] and section=='SOLUTION_SPECIES'
            if reference and (source['left']!=source['right'] or source['log_k_25']!=0):
                # A source secondary redox master becomes an independent pool.
                # Preserve its native defining reaction, but do not enable it.
                declared=any(len(m['text'].split())>=2 and m['text'].split()[1]==name
                             for m in parsed['masters'])
                if not declared or not selection.get('reference_review',{}).get(name):
                    raise ValueError('Nonidentity reference requires a source master and explicit review: '+name)
            conditions=[c for c in source['comments'] if 'T and ionic strength:' in c['text']]
            condition=conditions[-1]['text'].split(':',1)[1].strip() if conditions else ''
            review=selection.get('phase_review' if phase=='solid' else 'condition_review',{}).get(name)
            if phase=='solid' and not review: raise ValueError('Phase review is missing: '+name)
            if not reference and phase!='solid' and condition!='0.00 25.0' and not review:
                raise ValueError('Unreviewed source conditions: '+name+' / '+condition)
            # Convert native equation to formation of one target unit; source
            # equation/options/comments remain separately preserved verbatim.
            dependencies=defaultdict(float)
            if reference:
                log_k=0
            elif phase=='solid':
                coefficient=source['left'][0][1];log_k=-source['log_k_25']/coefficient
                terms=[(1,n,k) for n,k in source['right']]+[(-1,n,k) for n,k in source['left'][1:]]
            else:
                coefficient=source['right'][0][1];log_k=source['log_k_25']/coefficient
                terms=[(1,n,k) for n,k in source['left']]+[(-1,n,k) for n,k in source['right'][1:]]
            if not reference:
                for sign,dep,n in terms:
                    if dep not in lookup: raise ValueError('Unselected reaction dependency: '+dep)
                    dependencies[lookup[dep]]+=sign*n/coefficient
            deps=clean(dependencies)
            stoich={key:-n for key,n in deps.items()};stoich[target_id]=stoich.get(target_id,0)+1
            if reference: stoich={}
            row={'id':target_id,'public_id':public(target_id),'source_id':name,'phase':phase,
                 'source_category':section,'source_lines':[source['line']],
                 'reference':reference,'status':'structurally-valid','issues':[],
                 'charge':charge,'derived_charge':charge,'atoms':atoms,
                 # Python 3.12 changed float sum(); keep generated hashes
                 # independent of the interpreter's summation implementation.
                 'molar_mass_g_mol':math.fsum(weights[e]*n for e,n in atoms.items()),
                 'dependencies':deps,'reaction':None if reference else {
                    'stoichiometry':stoich,'log_k':log_k,'temperature_K':298.15,'orientation':'formation'},
                 'source_record':source,'source_conditions_raw':condition,
                 'review_note':review or (selection.get('reference_review',{}).get(name,'Source master identity.') if reference else 'Source annotation 0.00 25.0 retained.'),
                 'native_activity_parameters':opts.get('gamma',[]),
                 'activity_parameter_status':'explicit' if 'gamma' in opts else 'upstream-default-not-expanded'}
            if ':' in formula_name:
                # Compound salts may contain other colon-separated formula
                # groups before the final crystal-water group (Artinite).
                hydrate=formula_name.rsplit(':',1)[1]
                match=re.fullmatch(r'(\d*)H2O',hydrate)
                if not match: raise ValueError('Unsupported phase hydration: '+name)
                row['hydration_water_mol']=int(match[1] or 1)
            if reference: row.update(basis={target_id:1},log_beta=0)
            species[target_id]=row
            for master,review in molecular.items():
                token=re.sub(r'[+-]\d*$', '', master)
                row['public_id']=row['public_id'].replace(token,review['public_token'])
    visiting=set()
    def resolve(key):
        row=species[key]
        if 'basis' in row: return
        if key in visiting: raise ValueError('Dependency cycle: '+key)
        visiting.add(key);basis=defaultdict(float);atoms=defaultdict(float);charge=0;beta=row['reaction']['log_k']
        for dep,n in row['dependencies'].items():
            resolve(dep);r=species[dep]
            for k,v in r['basis'].items(): basis[k]+=n*v
            for k,v in r['atoms'].items(): atoms[k]+=n*v
            charge+=n*r['charge'];beta+=n*r['log_beta']
        if clean(atoms)!=clean(row['atoms']) or abs(charge-row['charge'])>1e-10:
            raise ValueError('Formation composition/charge mismatch: '+key)
        row.update(basis=clean(basis),log_beta=beta);visiting.remove(key)
    for key in species: resolve(key)
    for master,expected in selection['redox_pools'].items():
        r=species[lookup[master]]
        for element,oxidation in expected.items():
            value=(r['charge']+2*r['atoms'].get('O',0)-r['atoms'].get('H',0))/r['atoms'][element]
            if value!=oxidation: raise ValueError('Incorrect declared oxidation state: '+master)
    # Distinct oxidation-state pools of the same element (N(V), N(-III))
    # must sum to the elemental inventory, never each equal the whole amount.
    pools=defaultdict(list)
    for master,expected in selection['redox_pools'].items():
        if len(expected)!=1: raise ValueError('Each redox pool requires one conserved element')
        pools[next(iter(expected))].append(lookup[master])
    for row in species.values():
        for element,ids in pools.items():
            amounts=[row['basis'].get(key,0) for key in ids]
            ligand_atoms=sum(row['basis'].get(lookup[m],0)*species[lookup[m]]['atoms'].get(element,0) for m in molecular)
            if any(n<0 for n in amounts) or abs(sum(amounts)+ligand_atoms-row['atoms'].get(element,0))>1e-10:
                raise ValueError('Unexpected oxidation-state pool conversion: '+row['id'])
        for master in molecular:
            if row['basis'].get(lookup[master],0)<0: raise ValueError('Negative molecular pool')
    for master in molecular:
        if master not in selection['masters'] or not species[lookup[master]]['reference']:
            raise ValueError('Molecular pool must be a selected reference master')
    aliases={r['public_id']:key for key,r in species.items()}
    for alias,key in selection['aliases'].items():
        if key not in species or (alias in aliases and aliases[alias]!=key): raise ValueError('Invalid explicit alias')
        atoms,charge=formula(alias)
        if clean(atoms)!=clean(species[key]['atoms']) or charge!=species[key]['charge']:
            raise ValueError('Alias changes chemical composition or charge: '+alias)
        aliases[alias]=key
    ambiguous=selection.get('ambiguous_aliases',{})
    for alias,choices in ambiguous.items():
        atoms,charge=reader.formula(alias)
        if len(choices)<2 or len(set(choices))!=len(choices) or alias in aliases:
            raise ValueError('Invalid ambiguous alias: '+alias)
        for key in choices:
            if key not in species or clean(atoms)!=clean(species[key]['atoms']) or charge!=species[key]['charge']:
                raise ValueError('Ambiguous alias changes composition: '+alias)
    catalogue={'schema_version':1,'id':selection['id'],'temperature_K':298.15,
        'source_sha256':parsed['sha256'],'selection_sha256':hashlib.sha256(canonical(selection).encode()).hexdigest(),
        'activity_convention':'native-phreeqc-molality','standard_molality_mol_kg':1,
        'runtime_calculations':True,'calculation_profiles':{'molal-solid':True},
        'calculation_limitation':'Only the explicit ideal molal-solid adapter is qualified; native nonideal activities are not implemented.',
        'redox_pools':selection['redox_pools'],'water_activity':'native-model-dependent',
        'temperature_extrapolation':'not-qualified','qualification':selection['qualification'],
        'provenance':{'authors':'PHREEQC: David L. Parkhurst and C. A. J. Appelo; thermodynamic source labels retained per record.',
            'upstream_commit':selection['upstream_commit'],'source_file':'data/sources/phreeqc-b0b3be7/minteq.v4.dat',
            'notice':'data/sources/phreeqc-b0b3be7/NOTICE.TXT','modifications':'Selected and converted for luatitration; not an original USGS database.',
            'atomic_weight_masters':master_provenance},
        'species':species,'aliases':{},'public_aliases':aliases,'ambiguous_aliases':ambiguous}
    if selection.get('limitations'): catalogue['review_limitations']=selection['limitations']
    if molecular: catalogue['molecular_pools']=molecular
    if omitted: catalogue['excluded_phases']=omitted
    if selection.get('discovery'):
        catalogue['discovery_contract']=selection['discovery']
        catalogue['source_record_count']=len(records)
    catalogue['content_sha256']=hashlib.sha256(canonical(catalogue).encode()).hexdigest()
    excluded=[{'key':r['key'],'reason':omitted.get(r['name'],'outside-reviewed-reaction-closure')} for r in records if r['key'] not in chosen_keys]
    manifest={'catalogue_id':catalogue['id'],'catalogue_sha256':catalogue['content_sha256'],
              'source_sha256':parsed['sha256'],'selection_sha256':catalogue['selection_sha256'],
              'aqueous_including_water':len(selection['aqueous']),'solids':len(selection['phases']),
              'excluded_records':excluded,'scope':('Complete defining-reaction closure of the seven explicit masters; not all element-compatible chemistry.' if len(selection['masters'])==7 and not omitted else 'Reviewed defining-reaction closure with explicit gas exclusions; not all element-compatible chemistry.')}
    if selection.get('discovery'):
        known=set(selection['aqueous'])
        audit=[]
        for r in records:
            terms=r['left']+r['right'][1:] if r['section']=='SOLUTION_SPECIES' else r['left'][1:]+r['right']
            missing=sorted({n for n,k in terms if n not in known})
            reason=('included' if r['key'] in chosen_keys else 'closed-aqueous-gas-exclusion'
                    if r['name'] in omitted else 'outside-declared-pools-or-redox')
            audit.append({'key':r['key'],'name':r['name'],'section':r['section'],
                          'source_line':r['line'],'status':reason,'unresolved_dependencies':missing})
        manifest.update(discovery_contract=selection['discovery'],record_audit=audit,
            scope='Complete defining-reaction closure of the declared fixed pools; every upstream record accounted for. Not all MINTEQ chemistry.')
    return catalogue,manifest


def expand_contract(parsed,contract):
    """Discover from pool declarations; review metadata never selects species.

    Newly reachable rows must pass all existing structural and source-condition
    gates in convert(). No malformed record is discarded to make a build pass.
    """
    if contract['discovery']!='fixed-pool-closure-v1':
        raise ValueError('Unknown source discovery contract')
    if 'aqueous' in contract or 'phases' in contract:
        raise ValueError('Discovery contracts must not contain species whitelists')
    expected={'H2O','H+'}|set(contract['redox_pools'])|set(contract.get('molecular_pools',{}))
    if set(contract['masters'])!=expected or len(contract['masters'])!=len(expected):
        raise ValueError('Every master must declare a unique conserved pool or solvent coordinate')
    if parsed['sha256']!=contract['source_sha256']:
        raise ValueError('Pinned source discovery contract changed')
    a,b=discover(parsed['records'],contract['masters'])
    selection=dict(contract)
    selection['aqueous']=sorted(a)
    selection['phases']=sorted(b-set(contract.get('excluded_phases',{})))
    return selection


def products(selection_path=SELECTION):
    selection=json.loads(selection_path.read_text())
    if reader.sha(SOURCE/'minteq.v4.dat')!=selection['source_sha256']: raise ValueError('Pinned MINTEQ source changed')
    if reader.sha(SOURCE/'NOTICE.TXT')!=selection['notice_sha256']: raise ValueError('Pinned USGS notice changed')
    catalogue,manifest=convert(reader.parse_database(SOURCE/'minteq.v4.dat'),selection)
    catalogue=json.loads(canonical(catalogue))
    metadata={k:v for k,v in catalogue.items() if k!='species'}
    lines=['-- Generated by tools/import_minteq.py for Christophe Jorssen / luatitration, 2026-10-05.',
        '-- Modified representation: selected MINTEQ v4 records, formation basis, aliases and review metadata.',
        '-- Not an original USGS distribution; see data/NOTICE.md and the preserved USGS NOTICE.TXT.',
        'local data = '+lua(metadata),'data.species = {']
    lines += ['['+lua(k)+']='+lua(v)+',' for k,v in sorted(catalogue['species'].items())]
    lines+=['}','return data','']
    stem=selection_path.name.removesuffix('-selection.json')
    module='tex/luatex/luatitration/lua/luatitration-data-'+stem+'.lua'
    return {module:'\n'.join(lines),'data/'+stem+'-manifest.json':json.dumps(manifest,indent=2,sort_keys=True)+'\n'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--check',action='store_true');p.add_argument('--output',type=Path,default=ROOT)
    p.add_argument('--selection',type=Path,help='Convert one reviewed selection; otherwise check/generate all selections')
    args=p.parse_args()
    selections=[args.selection] if args.selection else sorted((ROOT/'data').glob('minteq-v4-*-selection.json'))
    generated={}
    for selection in selections: generated.update(products(selection))
    for name,content in generated.items():
        path=args.output/name
        if args.check:
            if not path.exists() or path.read_bytes()!=content.encode(): raise SystemExit('Out-of-date MINTEQ product: '+str(path))
        else:
            path.parent.mkdir(parents=True,exist_ok=True)
            # Path.write_text gained newline= after the supported Python 3.9.
            with path.open('w',encoding='utf-8',newline='\n') as stream: stream.write(content)
    print('MINTEQ subset products match pinned sources.' if args.check else 'Generated MINTEQ subset catalogue and manifest.')

if __name__=='__main__': main()
