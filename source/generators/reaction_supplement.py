"""Checked formation records for explicit development-time data supplements."""
import copy
import hashlib
import json
from import_dozzzaqueux import clean
from import_minteq import public

WEIGHTS = dict(H=1.00794, C=12.0107, N=14.0067, O=15.9994, S=32.065,
               Na=22.98977, K=39.0983, Zn=65.39, Ni=58.6934, Cu=63.546, I=126.90447)


def add(records, name, atoms, charge, dependencies, log_k, provenance, phase='aqueous'):
    """One target unit; validate physical composition, charge and finite constants."""
    import math
    assert name not in records and math.isfinite(log_k)
    assert provenance
    reference = dependencies is None
    basis, beta = ({name: 1}, 0) if reference else ({}, log_k)
    if not reference:
        calculated, z = {}, 0
        for dep, n in dependencies.items():
            row = records[dep]
            z += n*row['charge']
            for element, value in row['atoms'].items():
                calculated[element] = calculated.get(element, 0)+n*value
            beta += n*row['log_beta']
            for key, value in row['basis'].items():
                basis[key] = basis.get(key, 0)+n*value
        assert clean(calculated) == atoms and abs(z-charge) < 1e-10, (name, calculated, atoms, z, charge)
    records[name] = dict(id=name, public_id=public(name), source_id=name,
        source_lines=[], source_reference=copy.deepcopy(provenance), phase=phase,
        reference=reference, status='structurally-valid', issues=[], atoms=atoms,
        charge=charge, derived_charge=charge, molar_mass_g_mol=sum(WEIGHTS[k]*v for k,v in atoms.items()),
        dependencies=dependencies or {}, basis=clean(basis), log_beta=beta,
        reaction=None if reference else dict(stoichiometry=dict(
            {k: -v for k, v in dependencies.items()}, **{name: 1}),
            log_k=log_k, temperature_K=298.15, orientation='formation'))


def seal(data):
    data.pop('content_sha256', None)
    data['content_sha256'] = hashlib.sha256(json.dumps(data, sort_keys=True,
        ensure_ascii=False, separators=(',', ':')).encode()).hexdigest()
    return data
