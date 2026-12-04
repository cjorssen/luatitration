#!/usr/bin/env python3
"""Discover a fixed-pool legacy closure, with thiocyanate kept molecular."""
import argparse
import copy
import hashlib
import json
from import_dozzzaqueux import ROOT, convert, apply_reviewed_corrections, lua


def catalogue_data(spec=None, supplement=None):
    path = ROOT/'data/sources/dozzzaqueux-3.53/base.equ'
    legacy, audit = convert(path.read_text(encoding='utf-8-sig'),
                            hashlib.sha256(path.read_bytes()).hexdigest())
    apply_reviewed_corrections(legacy, audit)
    if spec is None:
        spec = json.loads((ROOT/'data/silver-thiocyanate-selection.json').read_text())
    references = spec['pool_references']
    anchors = {name: {pool: 1} for pool, name in references.items()}
    anchors.update({'H[+]': {}, 'H2O': {}})
    anchors.update(spec.get('additional_anchors', {}))
    records = legacy['species']
    if supplement is not None:
        supplement(records)
    cache, visiting = {}, set()

    def discover(name):
        if name in anchors:
            return copy.deepcopy(anchors[name])
        if name in cache:
            return cache[name]
        assert name not in visiting, 'Cyclic source definition: '+name
        visiting.add(name)
        row = records[name]
        pools = None if row['reference'] else {}
        if pools is not None:
            for dependency, coefficient in row['dependencies'].items():
                sub = discover(dependency)
                if sub is None:
                    pools = None
                    break
                for pool, n in sub.items():
                    pools[pool] = pools.get(pool, 0)+coefficient*n
        visiting.remove(name)
        if pools is not None:
            if any(n < 0 for n in pools.values()):
                pools = None
            else:
                pools = {key: n for key, n in pools.items() if n}
        cache[name] = pools
        return pools

    admitted, accounting, rows = {}, {}, {}
    for name, row in sorted(records.items()):
        pools = discover(name)
        accounting[name] = 'outside declared reaction anchors'
        if pools is not None:
            assert row['status'] == 'structurally-valid', (name, row['issues'])
            if row['phase'] == 'gas' and name in spec.get('excluded_gases', {}):
                accounting[name] = 'explicit closed-liquid constraint: '+spec['excluded_gases'][name]
                continue
            assert row['phase'] in ('aqueous', 'solid', 'solvent'), name
            if row['phase'] != 'solvent':
                admitted[name] = pools
                accounting[name] = 'reaction species'

    def visit(name):
        if name not in rows:
            rows[name] = copy.deepcopy(records[name])
            for dependency in records[name]['dependencies']:
                visit(dependency)
    for name in admitted:
        visit(name)
    for name in set(rows)-set(admitted):
        accounting[name] = 'thermodynamic definition only'

    equations = {}
    for name, pools in admitted.items():
        row = rows[name]
        basis, beta = dict(row['basis']), row['log_beta']
        for pool, n in pools.items():
            master = records[references[pool]]
            beta -= n*master['log_beta']
            for key, coefficient in master['basis'].items():
                basis[key] = basis.get(key, 0)-n*coefficient
        protons = basis.pop('H[+]', 0)
        basis.pop('H2O', None)
        assert all(abs(n) < 1e-10 for n in basis.values()), (name, basis)
        assert abs(protons+sum(n*records[references[k]]['charge']
                              for k, n in pools.items())-row['charge']) < 1e-10, name
        equations[name] = dict(coefficients=pools, log_beta=beta, protons=protons)
    if 'HCNS(aq)' in rows:
        rows['HCNS(aq)']['public_id'] = 'HSCN(aq)'
    for name, public in spec.get('public_ids', {}).items():
        rows[name]['public_id'] = public
    aliases = {row.get('public_id', key): key for key, row in rows.items()}
    data = dict(schema_version=1, id=spec['id'], species=rows,
                source_sha256=legacy['source_sha256'], legacy_content_sha256=legacy['content_sha256'],
                temperature_K=298.15, calculation_profiles={'equilibrium': True},
                calculation_requirement='Use model=equilibrium, redox=off for this fixed-pool source',
                activity_convention='legacy-molar-fixed-pools', public_aliases=aliases,
                reference_only_species=sorted(set(rows)-set(admitted)),
                review_limitations=spec['limitations'], source_selection=spec,
                controlled_network=dict(schema=1, profile='fixed-molar/'+spec['id'],
                    off=dict(components=['charge']+list(references), rows=equations),
                    seed_order=['H[+]', 'OH[-]']+list(references.values())))
    data['content_sha256'] = hashlib.sha256(json.dumps(data, sort_keys=True,
        ensure_ascii=False, separators=(',', ':')).encode()).hexdigest()
    return data, accounting


def products():
    data, accounting = catalogue_data()
    meta = {key: value for key, value in data.items() if key != 'species'}
    lines = ['-- Generated by tools/import_silver_thiocyanate.py; see data/NOTICE.md.',
             'local data = '+lua(meta), 'data.species = {']
    lines += ['['+lua(key)+']='+lua(row)+',' for key, row in sorted(data['species'].items())]
    lines += ['}', 'return data', '']
    return {'tex/luatex/luatitration/lua/luatitration-data-silver-thiocyanate.lua': '\n'.join(lines),
            'data/silver-thiocyanate-manifest.json': json.dumps(dict(meta,
                retained_records=sorted(data['species']), upstream_accounting=accounting),
                indent=2, ensure_ascii=False)+'\n'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    for name, content in products().items():
        if args.check:
            assert (ROOT/name).read_bytes() == content.encode(), 'Stale product: '+name
        else:
            (ROOT/name).write_text(content)
    print('Silver thiocyanate source checked.' if args.check else 'Silver thiocyanate source generated.')
