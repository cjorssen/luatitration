"""Build controlled electron exchange from declared oxidation/molecular pools.

Discovery belongs to import_silver_thiocyanate. This transformation changes
conservation coordinates, never the set of reachable species or phases.
"""
import copy


def compile_exchange(data, groups, couples, electron_reference):
    """groups: name -> {base, capacity, pools: {off_pool: [units, oxidized]}}.

    The electron reference is a raw formation reaction after subtracting all
    group bases. Its O2 coefficient defines an electron potential coordinate;
    O2 itself is never admitted as a reagent by this operation.
    """
    rows = data['species']
    contract = data['controlled_network']
    refs = data['source_selection']['pool_references']
    grouped = {p for g in groups.values() for p in g['pools']}
    assert len(grouped) == sum(len(g['pools']) for g in groups.values())
    spectators = [p for p in refs if p not in grouped]

    def coordinates(off):
        a, oxidized, capacity = {}, 0, 0
        for name, group in groups.items():
            a[name] = sum(off.get(p, 0)*u for p, (u, _) in group['pools'].items())
            oxidized += sum(off.get(p, 0)*o for p, (_, o) in group['pools'].items())
            capacity += group['capacity']*a[name]
        a.update({p: off.get(p, 0) for p in spectators})
        a.update(oxidized=oxidized, reduced=capacity-oxidized)
        assert a['reduced'] >= -1e-12
        return {k: v for k, v in a.items() if v}

    def residual(name):
        off = contract['off']['rows'][name]['coefficients']
        a = coordinates(off)
        b, beta = copy.copy(rows[name]['basis']), rows[name]['log_beta']
        terms = {g['base']: a.get(k, 0)/g.get('base_units', 1) for k, g in groups.items()}
        terms.update({refs[k]: a.get(k, 0) for k in spectators})
        for master, n in terms.items():
            beta -= n*rows[master]['log_beta']
            for k, v in rows[master]['basis'].items():
                b[k] = b.get(k, 0)-n*v
        return a, b, beta

    _, rb, rk = residual(electron_reference)
    rq = rb.get('O2(aq)', 0)
    assert rq != 0, 'Electron reference must change oxidation state'
    assert all(k in ('O2(aq)', 'H[+]', 'H2O') or abs(v)<1e-10 for k,v in rb.items())
    on = {}
    for name in contract['off']['rows']:
        a, b, beta = residual(name)
        q = b.pop('O2(aq)', 0)
        # All group bases have zero oxidized capacity.
        assert abs(4*q-a.get('oxidized', 0)) < 1e-9, (name, q, a)
        beta -= q/rq*rk
        b['H[+]'] = b.get('H[+]', 0)-q/rq*rb.get('H[+]', 0)
        h = b.pop('H[+]', 0)
        b.pop('H2O', None)
        assert all(abs(v)<1e-9 for v in b.values()), (name, b)
        on[name] = dict(coefficients=a, protons=h, log_beta=beta)
    contract['on'] = dict(components=['charge']+list(groups)+['reduced','oxidized']+spectators, rows=on)
    contract['couples'] = []
    for ox, red, units, electrons, protons in couples:
        assert abs(on[ox]['protons']-units*on[red]['protons']+protons)<1e-9
        contract['couples'].append(dict(ox=ox,red=red,red_coefficient=units,
            electrons=electrons,protons=protons,
            relative_logK=-(on[ox]['log_beta']-units*on[red]['log_beta'])/electrons))
    contract['potential_reference'] = 'relative to the '+electron_reference+' source electron reference; add an explicit reference offset'
    data['calculation_requirement'] = 'Use model=equilibrium; redox=on activates the declared exchanges'
    data['exchange_groups'] = copy.deepcopy(groups)
    data['electron_reference'] = electron_reference
    return data
