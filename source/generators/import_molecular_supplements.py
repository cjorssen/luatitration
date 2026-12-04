"""Explicit molecular reaction datasets; no runtime source merging."""
import json
from import_dozzzaqueux import ROOT
from import_silver_thiocyanate import catalogue_data
from reaction_supplement import add, seal


def molecular_acids():
    spec = json.loads((ROOT/'data/molecular-acids-supplement.json').read_text())
    def extend(r):
        c = spec['cysteine']
        add(r, 'Cys[2-]', dict(C=3,H=5,N=1,O=2,S=1), -2, None, 0, c)
        beta = 0
        for n, k in enumerate(c['protonation_logK'], 1):
            beta += k
            name = ('HCys[-]', 'H2Cys(aq)', 'H3Cys[+]')[n-1]
            add(r, name, dict(C=3,H=5+n,N=1,O=2,S=1), n-2,
                {'Cys[2-]':1,'H[+]':n}, beta, c)
        for metal, ligand, h, beta in c['nickel_complexes']:
            name = 'Ni'+(str(metal) if metal>1 else '')+('H' if h else '')+'Cys'+(str(ligand) if ligand>1 else '')
            z = 2*metal-2*ligand+h
            name += '(aq)' if z==0 else '['+(str(abs(z)) if abs(z)>1 else '')+('+' if z>0 else '-')+']'
            add(r, name, dict(Ni=metal,C=3*ligand,H=5*ligand+h,N=ligand,O=2*ligand,S=ligand), z,
                {'Ni[2+]':metal,'Cys[2-]':ligand,'H[+]':h}, beta, c)
        a = spec['aspirin']
        add(r, 'C9H7O4[-]', dict(C=9,H=7,O=4), -1, None, 0, a)
        add(r, 'C9H8O4(aq)', dict(C=9,H=8,O=4), 0,
            {'C9H7O4[-]':1,'H[+]':1}, a['pKa'], a)
    data, accounting = catalogue_data(spec, extend)
    data['public_aliases'].update({'Cysteine':'H2Cys(aq)', 'Aspirin':'C9H8O4(aq)'})
    data['controlled_network']['domain'] = dict(kind='molecular-acids',
        aspirin_species=['C9H7O4[-]','C9H8O4(aq)'],
        aspirin_max_mol_L=spec['aspirin']['total_max_mol_L'], nickel_species=['Ni[2+]'])
    return seal(data), accounting


def zinc_ebt():
    spec = json.loads((ROOT/'data/zinc-ebt-supplement.json').read_text())
    r = {}
    # Separate complete publication table, not an override of another catalogue.
    masters = {'H[+]':({'H':1},1), 'H2O':({'H':2,'O':1},0),
        'Na[+]':({'Na':1},1), 'NO3[-]':({'N':1,'O':3},-1), 'Zn[2+]':({'Zn':1},2),
        'NH3(aq)':({'N':1,'H':3},0), 'EDTA[4-]':({'C':10,'H':12,'N':2,'O':8},-4),
        'EBT[3-]':({'C':20,'H':10,'N':3,'O':7,'S':1},-3)}
    for name,(atoms,z) in masters.items():
        add(r,name,atoms,z,None,0,spec,phase='solvent' if name=='H2O' else 'aqueous')
    def reaction(name, deps, k):
        atoms,z={},0
        for dep,n in deps.items():
            z+=n*r[dep]['charge']
            for e,v in r[dep]['atoms'].items(): atoms[e]=atoms.get(e,0)+n*v
        add(r,name,{e:v for e,v in atoms.items() if v},z,deps,k,spec)
    reaction('OH[-]',{'H2O':1,'H[+]':-1},-spec['pKw'])
    reaction('NH4[+]',{'NH3(aq)':1,'H[+]':1},spec['NH4_log_beta'])
    for token, names in [('EDTA',['HEDTA[3-]','H2EDTA[2-]','H3EDTA[-]','H4EDTA(aq)']),
                         ('EBT',['HEBT[2-]','H2EBT[-]'])]:
        master=token+('[4-]' if token=='EDTA' else '[3-]')
        for n,(name,beta) in enumerate(zip(names,spec[token+'_protonation_log_beta']),1):
            reaction(name,{master:1,'H[+]':n},beta)
    reaction('ZnEDTA[2-]',{'Zn[2+]':1,'EDTA[4-]':1},spec['Zn_EDTA_log_beta'])
    reaction('ZnEBT[-]',{'Zn[2+]':1,'EBT[3-]':1},spec['Zn_EBT_log_beta'])
    reaction('ZnHEDTA[-]',{'ZnEDTA[2-]':1,'H[+]':1},spec['ZnHEDTA_protonation_logK'])
    reaction('ZnOHEDTA[3-]',{'ZnEDTA[2-]':1,'OH[-]':1},spec['ZnOHEDTA_OH_formation_logK'])
    for n,(hydroxo,ammine) in enumerate(zip(spec['Zn_OH_log_beta'],spec['Zn_NH3_log_beta']),1):
        name=['ZnOH[+]','Zn(OH)2(aq)','Zn(OH)3[-]','Zn(OH)4[2-]'][n-1]
        reaction(name,{'Zn[2+]':1,'OH[-]':n},hydroxo)
        name='Zn(NH3)'+(str(n) if n>1 else '')+'[2+]'
        reaction(name,{'Zn[2+]':1,'NH3(aq)':n},ammine)
    refs={'zinc_II':'Zn[2+]','ammonia':'NH3(aq)','edta':'EDTA[4-]',
          'indicator':'EBT[3-]','sodium':'Na[+]','nitrate':'NO3[-]'}
    equations={}
    for name,row in r.items():
        if name=='H2O':continue
        equations[name]=dict(coefficients={p:row['basis'][m] for p,m in refs.items() if row['basis'].get(m)},
            protons=row['basis'].get('H[+]',0),log_beta=row['log_beta'])
    data=dict(schema_version=1,id=spec['id'],species=r,temperature_K=298.15,
        activity_convention='publication-ideal-molar',calculation_profiles={'equilibrium':True},
        public_aliases={row['public_id']:k for k,row in r.items()},
        source_selection=dict(pool_references=refs),supplement=spec,
        reference_only_species=['H2O'],review_limitations=spec['limitations'],
        controlled_network=dict(schema=1,profile='controlled-molar/'+spec['id'],
            off=dict(components=['charge']+list(refs),rows=equations),
            seed_order=['H[+]','OH[-]']+list(refs.values()),
            required_phases='aqueous'))
    return seal(data), {k:'publication reaction' for k in r}
