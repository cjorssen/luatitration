"""Build symbolic, explicitly parameterized thiol/disulfide equilibrium rows."""
import copy
import json
from import_dozzzaqueux import ROOT
from import_iodometry import catalogue
from import_silver_thiocyanate import catalogue_data
from reaction_supplement import add, seal


def thiol_parameters():
    spec=json.loads((ROOT/'data/thiol-parameters.json').read_text())
    parent=catalogue()
    correction=json.loads((ROOT/'data/copper-iodometry-selection.json').read_text())['reviewed_corrections'][0]
    spec['reviewed_corrections']=[correction]
    def extend(r):
        hi=r[correction['id']]
        assert hi['source_lines']==correction['source_lines'] and hi['log_beta']==correction['original_log_beta']
        hi['original_log_beta']=hi['log_beta'];hi['original_reaction']=copy.deepcopy(hi['reaction'])
        hi['reviewed_correction']=copy.deepcopy(correction)
        hi['log_beta']=correction['reviewed_log_beta'];hi['reaction']['log_k']=hi['log_beta']
        r['I2(aq)']=copy.deepcopy(parent['species']['I2(aq)'])
        add(r,'C4H6O4S2(aq)',dict(C=4,H=6,O=4,S=2),0,None,0,spec)
        add(r,'C4H5O4S2[-]',dict(C=4,H=5,O=4,S=2),-1,
            {'C4H6O4S2(aq)':1,'H[+]':-1},0,spec)
        add(r,'C4H4O4S2[2-]',dict(C=4,H=4,O=4,S=2),-2,
            {'C4H6O4S2(aq)':1,'H[+]':-2},0,spec)
    data,accounting=catalogue_data(spec,extend)
    c=data['controlled_network'];c['parameters']=spec['parameters'];c['required_phases']='aqueous'
    c['domain']=dict(kind='thiol-iodometry',pH_max=8,iodine_zero_species=['I2(aq)','I3[-]'])
    c['potential_reference']='relative to I3-/I- standard potential, plus explicit reference offset'
    off=c['off']['rows']
    off['C4H5O4S2[-]']['parameters']={'disulfide pKa 1':-1}
    off['C4H4O4S2[2-]']['parameters']={'disulfide pKa 1':-1,'disulfide pKa 2':-1}
    on={}
    for name,row in off.items():
        p=row['coefficients'];i=p.get('iodide',0)+2*p.get('iodine_zero',0)
        t=p.get('thiol',0)+2*p.get('disulfide',0);o=2*(p.get('iodine_zero',0)+p.get('disulfide',0))
        a=dict(iodine=i,thiol_units=t,oxidized=o,reduced=i+t-o)
        for key in ('acetate','sodium','potassium','nitrate'):a[key]=p.get(key,0)
        parameters=dict(row.get('parameters',{}))
        if p.get('disulfide'):parameters['thiol iodine log K']=p['disulfide']
        on[name]=dict(coefficients={k:v for k,v in a.items() if v},
            log_beta=row['log_beta'],protons=row['protons']-2*p.get('disulfide',0),parameters=parameters)
    c['on']=dict(components=['charge','iodine','thiol_units','reduced','oxidized','acetate','sodium','potassium','nitrate'],rows=on)
    association=parent['association_logK']
    c['couples']=[dict(ox='I3[-]',red='I[-]',red_coefficient=3,protons=0,electrons=2,relative_logK=0),
        dict(ox='I2(aq)',red='I[-]',red_coefficient=2,protons=0,electrons=2,relative_logK=association/2),
        dict(ox='C4H6O4S2(aq)',red='Acide thioglycolique (TGA)',red_coefficient=2,protons=2,
            electrons=2,relative_logK=association/2,parameters={'thiol iodine log K':-.5})]
    data['calculation_requirement']='Use model=equilibrium, phases=aqueous and explicit source reaction parameters'
    data['public_aliases'].update({'CH3COOH':'Acide éthanoïque(aq)','CH3COOH(aq)':'Acide éthanoïque(aq)',
        'CH3COO-':'Ethanoate(aq)','Thioglycolic acid':'Acide thioglycolique (TGA)'})
    return seal(data),accounting
