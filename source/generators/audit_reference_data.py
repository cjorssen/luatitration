#!/usr/bin/env python3
"""Offline, conservative PHREEQC/Dozzzaqueux data audit; not a runtime importer.

Preserve records, comments, options and identities. Formula equality generates
candidates only. Reaction-log-K comparisons use explicitly matched species and
require cancellation in the legacy thermodynamic basis. No database is edited.
"""
import argparse
import csv
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

import import_dozzzaqueux as legacy

ROOT = Path(__file__).resolve().parents[1]
DATABASES = ('minteq.v4.dat', 'phreeqc.dat', 'wateq4f.dat', 'minteq.dat')
HEADERS = set('SOLUTION_MASTER_SPECIES SOLUTION_SPECIES PHASES EXCHANGE_MASTER_SPECIES EXCHANGE_SPECIES SURFACE_MASTER_SPECIES SURFACE_SPECIES RATES END NAMED_EXPRESSIONS PITZER SIT GAS_BINARY_PARAMETERS'.split())
ELEMENTS = set('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split())
# Deliberately small editorial dictionary, not an organic-name interpreter.
AQUEOUS_ALIASES = {'Acetate-': 'Ethanoate(aq)', 'H(Acetate)': 'Acide éthanoïque(aq)'}
PHASE_ALIASES = {'Bromyrite': 'AgBr(s)', 'Iodyrite': 'AgI(s)', 'Cerargyrite': 'AgCl(s)', 'AgBr': 'AgBr(s)', 'AgI': 'AgI(s)',
                 'Cu(OH)2': 'Cu(OH)2(s)', 'Halite': 'Halite(s)'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, ensure_ascii=True)+'\n')


def spelling(name):
    """Normalize charge notation only; retain formula ordering and parentheses."""
    name = re.sub(r'\((aq|s|g)\)$', '', name)
    name = re.sub(r'\[(\d*)([+-])\]$', lambda m: m[2]+(m[1] or '1'), name)
    m = re.search(r'([+-])(\d*)$', name)
    if m:
        return name[:m.start()] + m[1] + (m[2] or '1')
    return name


def formula(name):
    """Parse ordinary elemental formulas; unsupported pseudo-components stay unknown."""
    name = spelling(name)
    charge = 0
    m = re.search(r'([+-])(\d+)$', name)
    if m:
        charge = int(m[2])*(1 if m[1]=='+' else -1); name = name[:m.start()]
    name = name.replace('Acetate', '(C2H3O2)').replace('Cyanide', '(CN)')
    if name == 'e': return {}, charge
    def group(text):
        tokens = re.findall(r'[A-Z][a-z]?|\d+(?:\.\d+)?|[()]', text)
        if ''.join(tokens) != text: raise ValueError('Unsupported formula '+text)
        at = 0
        def sequence(nested=False):
            nonlocal at
            result = defaultdict(float)
            while at < len(tokens) and tokens[at] != ')':
                token=tokens[at]; at+=1
                if token=='(':
                    part=sequence(True)
                elif token in ELEMENTS:
                    part={token:1}
                else: raise ValueError('Unknown element or group '+token)
                factor=1.0
                if at<len(tokens) and re.fullmatch(r'\d+(?:\.\d+)?',tokens[at]):
                    factor=float(tokens[at]);at+=1
                for k,v in part.items(): result[k]+=factor*v
            if nested:
                if at==len(tokens): raise ValueError('Unclosed formula group')
                at+=1
            return dict(result)
        result=sequence()
        if at!=len(tokens) or not result: raise ValueError('Invalid formula '+text)
        return result
    atoms=defaultdict(float)
    for index,part in enumerate(name.split(':')):
        coefficient=1.0
        if index:
            m=re.match(r'(\d+(?:\.\d+)?)(.*)',part)
            if m: coefficient=float(m[1]);part=m[2]
        for k,v in group(part).items(): atoms[k]+=coefficient*v
    return dict(atoms),charge


def terms(side):
    result=[]
    for token in re.split(r'\s+\+\s+', side.strip()):
        m=re.fullmatch(r'(?:(\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?)\s*)?([^\s]+)', token)
        if not m: raise ValueError('Unsupported reaction term: '+token)
        result.append((m[2],float(m[1] or 1)))
    return result


def reaction(text):
    if text.count('=')!=1: raise ValueError('Invalid reaction: '+text)
    a,b=text.split('='); return terms(a),terms(b)


def options(row):
    fields=defaultdict(list)
    for entry in row['options']:
        token,*rest=entry['text'].split(maxsplit=1)
        fields[token.lower().lstrip('-')].append(rest[0] if rest else '')
    return dict(fields)


def logk25(row):
    opts=options(row)
    if any(k in opts for k in ('add_logk','add_log_k','add_constant')):
        return None, 'additional-log-k-expression-not-evaluated'
    analytic=next((v for k,v in opts.items() if k.startswith('analyt')),None)
    if analytic and any(float(x)!=0 for x in analytic[-1].split()):
        a=[float(x) for x in analytic[-1].split()]
        if len(a)>6: raise ValueError('Too many analytic coefficients')
        a += [0.]*(6-len(a));t=298.15
        return a[0]+a[1]*t+a[2]/t+a[3]*math.log10(t)+a[4]/t**2+a[5]*t**2, 'analytic-at-298.15K'
    values=opts.get('log_k') or opts.get('logk')
    if not values: return None, 'no-explicit-log-k'
    return float(values[-1].split()[0]), 'log-k-entry-at-25C'


def parse_database(path):
    raw=path.read_bytes()
    try: text=raw.decode('utf-8');encoding='utf-8'
    except UnicodeDecodeError: text=raw.decode('latin-1');encoding='latin-1'
    section=None;row=None;pending=None;rows=[];masters=[];headers=Counter()
    for number,line in enumerate(text.splitlines(),1):
        code,sep,comment=line.partition('#')
        chunks=[x.strip() for x in code.split(';') if x.strip()]
        if not chunks and sep and row is not None:
            row['comments'].append({'line':number,'text':comment.strip()})
        for chunk in chunks:
            head=chunk.split()[0]
            if head in HEADERS:
                if pending: raise ValueError(f'{path}:{number}: phase without reaction')
                section=head;headers[head]+=1;row=None;continue
            if section=='SOLUTION_MASTER_SPECIES':
                masters.append({'line':number,'text':chunk});continue
            if section not in ('SOLUTION_SPECIES','PHASES'): continue
            if '=' in chunk:
                left,right=reaction(chunk)
                if section=='PHASES' and pending is None: raise ValueError('Missing phase name')
                name=pending['name'] if pending else right[0][0]
                row={'name':name,'section':section,'line':number,'reaction':chunk,
                     'left':left,'right':right,'options':[],'comments':[]}
                if pending:
                    row['name_line']=pending['line'];row['name_text']=pending['text']
                    if pending.get('comment'): row['comments'].append({'line':pending['line'],'text':pending['comment']})
                rows.append(row);pending=None
            elif section=='PHASES' and not line[:1].isspace() and not chunk.startswith('-'):
                if pending: raise ValueError(f'{path}:{number}: repeated phase name {chunk}; pending={pending}')
                pending={'name':head,'line':number,'text':chunk,'comment':comment.strip()};row=None
            elif row is not None:
                row['options'].append({'line':number,'text':chunk})
            else: raise ValueError(f'{path}:{number}: unassigned data: {chunk}')
            if sep and row is not None:
                row['comments'].append({'line':number,'text':comment.strip()})
    if pending: raise ValueError('Unfinished phase')
    for row in rows:
        value,method=logk25(row)
        if value is not None and not math.isfinite(value): raise ValueError('Nonfinite log K')
        row['log_k_25']=value;row['log_k_method']=method
        # Phase compound and solution species may have identical text; keep occurrences.
        row['key']=f"{row['section']}:{row['name']}:{row['line']}"
        element_balance=defaultdict(float);charge=0
        try:
            for sign,side in [(-1,row['left']),(1,row['right'])]:
                for name,coefficient in side:
                    atoms,z=formula(name)
                    for e,n in atoms.items(): element_balance[e]+=sign*coefficient*n
                    charge+=sign*coefficient*z
            residual={k:v for k,v in element_balance.items() if abs(v)>1e-8}
            row['balance']={'status':'balanced' if not residual and abs(charge)<1e-8 else 'mismatch',
                            'elements':residual,'charge':charge}
        except ValueError as error:
            row['balance']={'status':'unsupported-formula','reason':str(error)}
    last={(r['section'],r['name']):r['key'] for r in rows}
    for r in rows:
        r['last_definition']=last[r['section'],r['name']]==r['key']
    return {'file':path.name,'sha256':sha(path),'bytes':len(raw),'encoding':encoding,
            'sections':dict(headers),'masters':masters,'records':rows}


def signature(atoms,charge):
    return tuple(sorted((k,round(v,8)) for k,v in atoms.items() if abs(v)>1e-8)),round(charge,8)


def match_database(database,catalogue):
    species=catalogue['species'];spelling_index=defaultdict(list);composition_index=defaultdict(list)
    for key,row in species.items():
        phase='aqueous' if row['phase'] in ('aqueous','solvent') else row['phase']
        spelling_index[phase,spelling(key).lower() if phase=='solid' else spelling(key)].append(key)
        if 'atoms' in row: composition_index[phase,signature(row['atoms'],row['derived_charge'])].append(key)
    matches=[]
    for row in database['records']:
        aqueous=row['section']=='SOLUTION_SPECIES'
        phase='aqueous' if aqueous else ('gas' if row['name'].lower().endswith('(g)') else 'solid')
        alias=(AQUEOUS_ALIASES if aqueous else PHASE_ALIASES).get(row['name'])
        key=spelling(row['name']);key=key if aqueous else key.lower()
        direct=spelling_index[phase,key]
        formula_name=row['name'] if aqueous else row['left'][0][0]
        formula_candidates=[];formula_error=None
        try:
            atoms,z=formula(formula_name)
            formula_candidates=composition_index[phase,signature(atoms,z)]
        except ValueError as e: formula_error=str(e)
        chosen=[alias] if alias in species else direct
        if len(chosen)==1:
            kind='reviewed-alias' if alias else 'spelling-candidate'
            target=species[chosen[0]]
            if formula_error is None and signature(atoms,z)!=signature(target['atoms'],target['derived_charge']):
                ratios=[atoms.get(k,0)/v for k,v in target['atoms'].items() if v]
                if phase=='solid' and set(atoms)==set(target['atoms']) and ratios and all(abs(x-ratios[0])<1e-8 for x in ratios):
                    kind='scaled-phase-spelling-candidate'
                else: kind='identity-composition-conflict'
            if target['issues']: kind='legacy-quarantined'
        elif chosen: kind='ambiguous-spelling'
        elif formula_candidates: kind='composition-only-candidates'
        else: kind='unmatched'
        matches.append({'key':row['key'],'name':row['name'],'phase':phase,'status':kind,
                        'direct_candidates':chosen,'composition_candidates':formula_candidates,
                        'formula_unresolved':formula_error,
                        'legacy_formula_units':ratios[0] if kind=='scaled-phase-spelling-candidate' else 1})
    return matches


def compare_reactions(database,matches,catalogue):
    species=catalogue['species'];by_key={x['key']:x for x in matches}
    aqueous=defaultdict(set)
    for row in database['records']:
        match=by_key[row['key']]
        if row['section']=='SOLUTION_SPECIES' and match['status'] in ('spelling-candidate','reviewed-alias'):
            aqueous[row['name']].update(match['direct_candidates'])
    comparisons=[]
    for row in database['records']:
        match=by_key[row['key']];out={'key':row['key'],'name':row['name'],'reaction':row['reaction']}
        if not row['last_definition']:
            out['status']='superseded-definition';comparisons.append(out);continue
        if 'no_check' in options(row) or row['balance']['status']=='mismatch':
            out['status']='nonstandard-or-unbalanced-reaction';comparisons.append(out);continue
        if match['status'] not in ('spelling-candidate','reviewed-alias','scaled-phase-spelling-candidate'):
            out['status']='target-identity-not-matched';comparisons.append(out);continue
        if row['log_k_25'] is None:
            out['status']=row['log_k_method'];comparisons.append(out);continue
        basis=defaultdict(float);logk=0;missing=[];terms_out=[]
        for sign,side in [(-1,row['left']),(1,row['right'])]:
            for index,(name,n) in enumerate(side):
                ids=match['direct_candidates'] if row['section']=='PHASES' and sign==-1 and index==0 else list(aqueous[name])
                if len(ids)!=1: missing.append(name);continue
                target=species[ids[0]];coefficient=sign*n
                if row['section']=='PHASES' and sign==-1 and index==0: coefficient*=match['legacy_formula_units']
                for key,number in target['basis'].items(): basis[key]+=coefficient*number
                logk+=coefficient*target['log_beta']
                terms_out.append({'legacy_id':ids[0],'coefficient':coefficient,'source_lines':target['source_lines']})
        residual={k:v for k,v in basis.items() if abs(v)>1e-8}
        out.update(legacy_terms=terms_out,unmatched_terms=missing,basis_residual=residual)
        if missing: out['status']='unmatched-reaction-terms'
        elif residual: out['status']='legacy-basis-not-cancelled'
        elif row['left']==row['right'] and row['section']=='SOLUTION_SPECIES': out['status']='identity-reaction'
        else:
            out.update(status='same-formal-reaction',legacy_log_k=logk,reference_log_k=row['log_k_25'],
                       difference_reference_minus_legacy=row['log_k_25']-logk,
                       conventions_equivalent=False)
        comparisons.append(out)
    return comparisons


def summarize(database,matches,comparisons):
    rows=database['records'];counts=Counter((r['section'],r['name']) for r in rows)
    metadata=Counter();conditions=[]
    for row in rows:
        opt=options(row)
        for key in opt: metadata[key]+=1
        for comment in row['comments']:
            m=re.search(r'T and ionic strength:\s*(.+)',comment['text'])
            if m: conditions.append({'key':row['key'],'line':comment['line'],'text':m[1]})
    return {'sha256':database['sha256'],'records':dict(Counter(r['section'] for r in rows)),
            'master_rows':len(database['masters']),
            'distinct_aqueous_names':len({r['name'] for r in rows if r['section']=='SOLUTION_SPECIES'}),
            'distinct_phase_names':len({r['name'] for r in rows if r['section']=='PHASES'}),
            'mapped_legacy_ids':len({key for m in matches if m['status'] in ('spelling-candidate','reviewed-alias','scaled-phase-spelling-candidate') for key in m['direct_candidates']}),
            'duplicates':[{'section':s,'name':n,'occurrences':v} for (s,n),v in counts.items() if v>1],
            'balance_checks':dict(Counter(r['balance']['status'] for r in rows)),
            'matching':dict(Counter(m['status'] for m in matches)),
            'reaction_comparisons':dict(Counter(c['status'] for c in comparisons)),
            'metadata_option_counts':dict(metadata),'condition_annotations':conditions,
            'source_label_records':sum(any('log K source:' in c['text'] and c['text'].split('log K source:')[1].strip() for c in r['comments']) for r in rows)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=ROOT.parent/'phreeqc3')
    p.add_argument('--check',action='store_true',help='Require the pinned input fingerprints')
    p.add_argument('--output',type=Path,default=ROOT/'build/data-audit')
    args=p.parse_args();source=args.source.resolve();out=args.output;out.mkdir(parents=True,exist_ok=True)
    path=ROOT/'data/sources/dozzzaqueux-3.53/base.equ'
    catalogue,_=legacy.convert(path.read_text(),sha(path))
    manifest={'status':'running','legacy_sha256':sha(path),'script_sha256':sha(Path(__file__)),
              'legacy_importer_sha256':sha(ROOT/'tools/import_dozzzaqueux.py'),
              'upstream_commit':subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip(),
              'upstream_status':subprocess.check_output(['git','-C',str(source),'status','--porcelain'],text=True).strip(),
              'notice_sha256':sha(source/'doc/NOTICE.TXT'),'databases':{}}
    fingerprints={'upstream_commit':manifest['upstream_commit'],
                  'legacy_sha256':manifest['legacy_sha256'],'notice_sha256':manifest['notice_sha256'],
                  'databases':{n:sha(source/'database'/n) for n in DATABASES}}
    write(out/'summary.json',manifest)
    if args.check:
        expected=json.loads((ROOT/'data/reference-audit-sources.json').read_text())
        if fingerprints!=expected:
            manifest.update(status='failed',error='Source fingerprints differ from the reviewed audit')
            write(out/'summary.json',manifest)
            raise ValueError(manifest['error'])
    write(out/'sources.json',fingerprints)
    write(out/'summary.json',manifest)
    reverse={key:{'legacy_id':key,'phase':r['phase'],'databases':{}} for key,r in catalogue['species'].items()}
    try:
        for name in DATABASES:
            db=parse_database(source/'database'/name);matches=match_database(db,catalogue)
            comparisons=compare_reactions(db,matches,catalogue)
            write(out/(name+'.json'),{'database':db,'matches':matches,'comparisons':comparisons})
            manifest['databases'][name]=summarize(db,matches,comparisons)
            for match in matches:
                for key in set(match['direct_candidates']+match['composition_candidates']):
                    reverse[key]['databases'].setdefault(name,[]).append({
                        'reference_key':match['key'],'status':match['status'] if key in match['direct_candidates'] else 'composition-only-candidates'})
            with (out/(name+'.csv')).open('w',newline='') as stream:
                fields=['key','name','reaction','status','legacy_log_k','reference_log_k','difference_reference_minus_legacy']
                writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(comparisons)
            print(name,manifest['databases'][name]['records'],manifest['databases'][name]['matching'],flush=True)
        write(out/'legacy-coverage.json',list(reverse.values()))
        manifest['status']='completed-audit-not-runtime-import'
    except Exception as error:
        manifest.update(status='failed',error=str(error));write(out/'summary.json',manifest);raise
    write(out/'summary.json',manifest)

if __name__=='__main__': main()
