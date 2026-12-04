#!/usr/bin/env python3
"""Discover additional first-edition closures from unchanged Dozzzaqueux records.

Original code: LPPL 1.3c or later; chemical records retain upstream terms.
No MINTEQ or literature supplement is read by this generator.
"""
import argparse
import copy
import json

from import_dozzzaqueux import ROOT
from import_silver_thiocyanate import catalogue_data
from import_competition_extensions import emit
from compile_legacy_exchange import compile_exchange
from reaction_supplement import seal

STEMS = ('legacy-fixed-pools', 'legacy-triiodometry',
         'legacy-copper-triiodometry', 'legacy-winkler', 'legacy-peroxide',
         'legacy-phenanthroline', 'legacy-hypochlorite')


def build(stem):
    spec = json.loads((ROOT / ('data/' + stem + '-selection.json')).read_text())

    def correct(rows):
        if 'reviewed_correction' in spec:
            correction = spec['reviewed_correction']
            row = rows[correction['id']]
            assert row['source_lines'] == correction['source_lines']
            assert row['reaction']['log_k'] == correction['original_protonation_logK']
            row['original_log_beta'] = row['log_beta']
            row['original_reaction'] = copy.deepcopy(row['reaction'])
            row['reviewed_correction'] = copy.deepcopy(correction)
            row['log_beta'] += correction['reviewed_protonation_logK'] - row['reaction']['log_k']
            row['reaction']['log_k'] = correction['reviewed_protonation_logK']
        for correction in spec.get('reviewed_corrections', []):
            row = rows[correction['id']]
            assert row['source_lines'] == correction['source_lines']
            assert row['log_beta'] == correction['original_log_beta']
            row['original_log_beta'] = row['log_beta']
            row['original_reaction'] = copy.deepcopy(row['reaction'])
            row['reviewed_correction'] = copy.deepcopy(correction)
            row['log_beta'] = correction['reviewed_log_beta']
            row['reaction']['log_k'] = row['log_beta']

    data, accounting = catalogue_data(spec, correct)
    if stem == 'legacy-fixed-pools':
        # Match the generic preparation vocabulary without merging source IDs.
        for n in range(1, 7):
            hydrogen = 'H' + (str(n) if n > 1 else '')
            z = n - 4
            charge = ('[' + (str(abs(z)) if abs(z) > 1 else '') +
                      ('+' if z > 0 else '-') + ']') if z else '(aq)'
            data['public_aliases'][hydrogen + '(EDTA)' + charge] = hydrogen + 'EDTA' + charge
            public_charge = (('^' + str(abs(z))) if abs(z) > 1 else '') + ('+' if z > 0 else '-') if z else '(aq)'
            data['public_aliases'][hydrogen + '(EDTA)' + public_charge] = hydrogen + 'EDTA' + charge
        return seal(data), accounting
    if stem == 'legacy-peroxide':
        groups = dict(manganese=dict(base='Mn[2+]', capacity=5, pools={
            'manganese_II': [1, 0], 'manganese_III': [1, 1],
            'manganese_IV': [1, 2], 'manganese_VI': [1, 4], 'manganese_VII': [1, 5]}),
            oxygen_units=dict(base='H2O2(aq)', capacity=2,
                              pools={'peroxide': [1, 0], 'dioxygen': [1, 2]}))
        compile_exchange(data, groups, [('MnO4[-]', 'Mn[2+]', 1, 5, 8),
                         ('O2(aq)', 'H2O2(aq)', 1, 2, 2)], 'Mn[3+]')
        contract = data['controlled_network']
        contract['on']['balance_differences'] = dict(
            reduced={'manganese': 5}, oxidized={'oxygen_units': 2})
        contract['seed_order'] = ['H[+]', 'OH[-]', 'Mn[2+]', 'H2O2(aq)',
                                  'O2(aq)', 'MnO4[-]', 'K[+]', 'NO3[-]']
        return seal(data), accounting
    if stem == 'legacy-phenanthroline':
        groups = {name: dict(base=base, capacity=1, pools={low: [1, 0], high: [1, 1]})
                  for name, base, low, high in (
                      ('iron', 'Fe[2+]', 'iron_II', 'iron_III'),
                      ('cobalt', 'Co[2+]', 'cobalt_II', 'cobalt_III'),
                      ('cerium', 'Ce[3+]', 'cerium_III', 'cerium_IV'))}
        compile_exchange(data, groups, [('Fe[3+]', 'Fe[2+]', 1, 1, 0),
                         ('Co[3+]', 'Co[2+]', 1, 1, 0),
                         ('Ce[4+]', 'Ce[3+]', 1, 1, 0)], 'Fe[3+]')
        data['controlled_network']['on']['balance_differences'] = dict(oxidized={'iron': 1, 'cobalt': 1})
        return seal(data), accounting
    groups = dict(
        iodine=dict(base='I[-]', capacity=1,
                    pools={'iodide': [1, 0], 'iodine_zero': [2, 2]}),
        sulfur_units=dict(base='S2O3[2-]', capacity=1,
                          pools={'thiosulfate': [1, 0], 'tetrathionate': [2, 2]}))
    couples = [('I3[-]', 'I[-]', 3, 2, 0), ('S4O6[2-]', 'S2O3[2-]', 2, 2, 0)]
    if stem == 'legacy-triiodometry':
        groups['inorganic_sulfur'] = dict(base='SO3[2-]', capacity=2,
            pools={'sulfite': [1, 0], 'sulfate': [1, 2]})
        couples.append(('SO4[2-]', 'SO3[2-]', 1, 2, 2))
    if stem == 'legacy-hypochlorite':
        groups['chlorine'] = dict(base='Cl[-]', capacity=2,
                                 pools={'chloride': [1, 0], 'hypochlorite': [1, 2]})
        couples.append(('ClO[-]', 'Cl[-]', 1, 2, 2))
    if stem == 'legacy-copper-triiodometry':
        groups['copper'] = dict(base='Cu(s)', capacity=2,
            pools={'copper_zero': [1, 0], 'copper_I': [1, 1], 'copper_II': [1, 2]})
        couples.append(('Cu[2+]', 'Cu[+]', 1, 1, 0))
    if stem in ('legacy-copper-triiodometry', 'legacy-hypochlorite'):
        for name, public in [('Acide éthanoïque(aq)', 'CH3COOH(aq)'),
                             ('Ethanoate(aq)', 'CH3COO-')]:
            data['species'][name]['public_id'] = public
            data['public_aliases'][public] = name
        data['public_aliases']['CH3COOH'] = 'Acide éthanoïque(aq)'
    compile_exchange(data, groups, couples, 'I3[-]')
    contract = data['controlled_network']
    contract['seed_order'] = ['H[+]', 'OH[-]', 'I[-]', 'I3[-]', 'S4O6[2-]', 'S2O3[2-]', 'Na[+]', 'K[+]']
    contract['domain'] = dict(kind='thiol-iodometry', pH_max=8,
                             iodine_zero_species=['I3[-]'])
    if stem == 'legacy-triiodometry':
        contract['seed_order'] = ['H[+]', 'OH[-]', 'SO3[2-]', 'SO4[2-]', 'I[-]',
                                  'I3[-]', 'S4O6[2-]', 'S2O3[2-]', 'Acide gluconique', 'Na[+]', 'K[+]']
        contract['on']['balance_differences'] = dict(
            oxidized={'inorganic_sulfur': 2, 'sulfur_units': 1}, reduced='iodine')
    if stem == 'legacy-winkler':
        contract['domain'] = dict(kind='winkler-final', pH_min=1, pH_max=2.5,
            iodine_zero_species=['I3[-]'], thiosulfate_species=['S2O3[2-]', 'HS2O3[-]'])
    if stem == 'legacy-copper-triiodometry':
        contract['domain'] = dict(kind='copper-iodometry', pH_min=3, pH_max=4,
            iodine_zero_species=['I3[-]'],
            **{key: [n for n in contract['off']['rows'] if data['species'][n]['atoms'].get(atom)]
               for key, atom in [('iodine_species', 'I'), ('copper_species', 'Cu'), ('sulfur_species', 'S')]})
    if stem == 'legacy-hypochlorite':
        contract['domain'] = dict(kind='acidic-iodometry', pH_min=3, pH_max=4,
            iodine_zero_species=['I3[-]'], sulfur_species=['S2O3[2-]', 'HS2O3[-]', 'S4O6[2-]'],
            halogen_species=['I[-]', 'I3[-]', 'Cl[-]', 'ClO[-]', 'HClO(aq)'],
            free_chlorine_species=['ClO[-]', 'HClO(aq)'], free_chlorine_max_mol_L=1e-10)
    return seal(data), accounting


def products():
    result = {}
    for stem in STEMS:
        data, accounting = build(stem)
        generated = emit(data, accounting, stem)
        name = 'tex/luatex/luatitration/lua/luatitration-data-' + stem + '.lua'
        generated[name] = generated[name].replace(
            'tools/import_competition_extensions.py', 'tools/import_legacy_edition.py', 1)
        result.update(generated)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    for name, content in products().items():
        if args.check:
            assert (ROOT / name).read_bytes() == content.encode(), 'Stale product: ' + name
        else:
            (ROOT / name).write_text(content, encoding='utf-8')
    print('Dozzzaqueux edition closures checked.' if args.check else 'Dozzzaqueux edition closures generated.')
