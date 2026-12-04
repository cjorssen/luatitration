#!/usr/bin/env python3
"""Convert the pinned Dozzzaqueux source to a deterministic, audited Lua catalogue.

Development tool only. No third-party Python packages. Inputs are never modified.
The source format is not XML. No equilibrium or scientific correction is inferred.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = 1


def field(block, name):
    found = re.search(r"<" + re.escape(name) + r">\s*(.*?)\s*</" + re.escape(name) + r">", block, re.S)
    return found.group(1) if found else None


def finite(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite source number: {text!r}")
    return value


def pairs(value):
    lines = value.splitlines() if value else []
    if len(lines) % 2:
        raise ValueError(f"Incomplete coefficient/identifier pair: {value!r}")
    return [(finite(lines[i]), lines[i + 1]) for i in range(0, len(lines), 2)]


def identifier(raw):
    """Preserve source identities: removing charge brackets causes collisions."""
    return raw


def short_identifier(raw):
    return re.sub(r"\[(\d*)([+-])\]$", lambda m: m[1] + m[2], raw)


def public_identifier(raw):
    """Use mhchem charge spelling without confusing subscripts and charges."""
    return re.sub(r"\[(\d*)([+-])\]$",
                  lambda m: ("^" + m[1] if m[1] and m[1] != "1" else "") + m[2], raw)


def add(target, source, factor):
    for key, value in source.items():
        target[key] = target.get(key, 0.0) + factor * value


def clean(values):
    return {k: v for k, v in sorted(values.items()) if abs(v) > 1e-10}


def parse(raw):
    records = []
    for match in re.finditer(r"<Element>\s*(.*?)\s*</Element>", raw, re.S):
        block = match[1]
        fields = {tag: field(block, tag) for tag in re.findall(r"^<([^/][^>]*)>", block, re.M) if tag != "Thermo"}
        if not fields.get("Identifiant") or not fields.get("Typegenerique"):
            raise ValueError("Source record lacks identity or category")
        records.append({"raw": fields, "line": raw.count("\n", 0, match.start()) + 1})
    if not records:
        raise ValueError("No source records")
    return records


def convert(raw, source_hash):
    originals = parse(raw)
    by_id, duplicates = {}, []
    for entry in originals:
        fields = entry["raw"]
        key = identifier(fields["Identifiant"])
        if key in by_id:
            previous = by_id[key]
            if previous["raw"] != fields:
                raise ValueError(f"Conflicting duplicate/canonical ID {key!r} at lines {previous['lines']} and {entry['line']}")
            previous["lines"].append(entry["line"])
            duplicates.append({"id": key, "source_lines": list(previous["lines"]), "action": "merge-identical"})
        else:
            by_id[key] = {"raw": fields, "lines": [entry["line"]]}

    species = {}
    for key, entry in sorted(by_id.items()):
        f = entry["raw"]
        kind = f["Typegenerique"]
        if kind not in {"de_base", "aqueux", "organique", "mineral", "gazeux"}:
            raise ValueError(f"Unknown category {kind!r}")
        deps = {}
        for coefficient, dep in pairs(f.get("Composition")):
            d = identifier(dep)
            deps[d] = deps.get(d, 0.0) + coefficient
        values = pairs(f.get("Log K"))
        at25 = [v for v, t in values if t == "25"]
        if len(at25) > 1:
            raise ValueError(f"Ambiguous log K at 25 C for {key}")
        row = {
            "id": key, "source_id": f["Identifiant"], "source_lines": entry["lines"],
            "source_category": kind,
            "phase": "solvent" if key == "H2O" else {"mineral": "solid", "gazeux": "gas"}.get(kind, "aqueous"),
            "charge": finite(f.get("Charge", "0")), "charge_explicit": "Charge" in f,
            "dependencies": clean(deps), "issues": [],
            "reference": kind == "de_base",
            "source_fields": f,
        }
        def issue(code, **details):
            row["issues"].append({"code": code, **details})
        if kind == "de_base":
            parts = pairs(f.get("Atomes constitutifs") or f.get("Formulebrute"))
            if not parts:
                parts = [(1.0, f["Representant de l'element"]) ]
            atoms = {}
            for coefficient, symbol in parts:
                atoms[symbol] = atoms.get(symbol, 0.0) + coefficient
            row.update(atoms=clean(atoms), derived_charge=row["charge"],
                       molar_mass_g_mol=finite(f["Massemolaire"]), log_beta=0.0,
                       basis={key: 1.0})
        else:
            if not deps:
                issue("missing-composition")
            if not at25:
                issue("missing-log-k-298.15K")
            else:
                # Negative dependency coefficients move to the product side.
                reaction = {d: -c for d, c in deps.items()}
                reaction[key] = reaction.get(key, 0.0) + 1
                row["reaction"] = {"stoichiometry": clean(reaction), "log_k": at25[0],
                                   "temperature_K": 298.15, "orientation": "formation"}
        species[key] = row

    # Resolve the DAG explicitly. Cycles and missing references are retained as
    # quarantined data, never retried forever or silently given zero constants.
    visiting, done = set(), set()
    def resolve(key):
        row = species[key]
        if key in done:
            return
        if key in visiting:
            row["issues"].append({"code": "dependency-cycle"})
            return
        visiting.add(key)
        if not row["reference"]:
            valid = True
            for dep in row["dependencies"]:
                if dep not in species:
                    row["issues"].append({"code": "missing-dependency", "dependency": dep})
                    valid = False
                else:
                    resolve(dep)
                    if "atoms" not in species[dep]:
                        valid = False
            if valid and row.get("reaction") and row["dependencies"]:
                atoms, basis = {}, {}
                charge, mass, beta = 0.0, 0.0, row["reaction"]["log_k"]
                for dep, coefficient in row["dependencies"].items():
                    d = species[dep]
                    add(atoms, d["atoms"], coefficient)
                    add(basis, d["basis"], coefficient)
                    charge += coefficient * d["derived_charge"]
                    mass += coefficient * d["molar_mass_g_mol"]
                    beta += coefficient * d["log_beta"]
                row.update(atoms=clean(atoms), basis=clean(basis), derived_charge=charge,
                           molar_mass_g_mol=mass, log_beta=beta)
            else:
                row["issues"].append({"code": "unresolved-thermodynamics"})
        visiting.remove(key)
        done.add(key)
    for key in species:
        resolve(key)

    for row in species.values():
        if "atoms" not in row:
            continue
        if abs(row["charge"] - row["derived_charge"]) > 1e-8:
            row["issues"].append({"code": "charge-mismatch", "declared": row["charge"], "derived": row["derived_charge"]})
        for atom, value in row["atoms"].items():
            if value < 0:
                row["issues"].append({"code": "negative-atom-count", "element": atom, "value": value})
        if row["molar_mass_g_mol"] <= 0:
            row["issues"].append({"code": "nonpositive-molar-mass"})

    # A dependent record may have plausible composition while inheriting a bad
    # thermodynamic definition. Propagate quarantine transitively to a fixed point.
    changed = True
    while changed:
        changed = False
        for row in species.values():
            marked = {i.get("dependency") for i in row["issues"] if i["code"] == "quarantined-dependency"}
            for dep in row["dependencies"]:
                if dep in species and species[dep]["issues"] and dep not in marked:
                    row["issues"].append({"code": "quarantined-dependency", "dependency": dep})
                    changed = True
    alias_candidates = {}
    for row in species.values():
        row["status"] = "quarantined" if row["issues"] else "structurally-valid"
        short = short_identifier(row["id"])
        if short != row["id"]:
            alias_candidates.setdefault(short, []).append(row["id"])
    aliases = {k: v[0] for k, v in alias_candidates.items() if len(v) == 1 and k not in species}
    ambiguous_aliases = {k: sorted(v) for k, v in alias_candidates.items() if len(v) > 1}
    # Explicit convenience aliases; no automatic formula or synonym matching.
    for alias, target in {"HO-": "OH[-]", "CH3COOH": "Acide éthanoïque(aq)",
                          "CH3COOH(aq)": "Acide éthanoïque(aq)",
                          "CH3COO-": "Ethanoate(aq)"}.items():
        if target in species and alias not in species:
            aliases[alias] = target
    naming_bytes = (ROOT / "data/species-names-en.json").read_bytes()
    naming = json.loads(naming_bytes)
    public_aliases = {}
    for key, row in species.items():
        english = naming["translations"].get(key, key)
        row["public_id"] = public_identifier(english)
        if english != key:
            row["name_en"] = english
        name = row["public_id"]
        if name in public_aliases or (name in species and name != key):
            raise ValueError(f"Conflicting public species name: {name!r}")
        public_aliases[name] = key
    for alias, target in naming["formula_aliases"].items():
        if target in species:
            if alias in public_aliases and public_aliases[alias] != target:
                raise ValueError(f"Conflicting formula alias: {alias!r}")
            public_aliases[alias] = target
    # Only these explicitly reviewed formula aliases are added. Molecular
    # formulas alone do not identify an isomer or a solid polymorph.
    if "Halite(s)" in species:
        species["Halite(s)"]["formula_mhchem"] = "NaCl(s)"
    audit = {
        "source_record_count": len(originals), "species_count": len(species),
        "category_counts": dict(sorted(Counter(r["source_category"] for r in species.values()).items())),
        "duplicates": duplicates,
        "ambiguous_aliases": ambiguous_aliases,
        "english_translation_count": sum("name_en" in r for r in species.values()),
        "quarantined": [{"id": r["id"], "source_lines": r["source_lines"], "issues": r["issues"]}
                        for r in species.values() if r["issues"]],
        "limitations": ["No independent bibliographic validation of constants",
                        "No general formula-versus-composition audit",
                        "No equilibrium calculation", "No automatic correction"],
    }
    catalog = {
        "schema_version": SCHEMA, "id": "dozzzaqueux-153", "source_sha256": source_hash,
        "source_version": field(raw, "Version"), "source_date": field(raw, "Date"),
        "temperature_K": 298.15, "activity_convention": "legacy-molarity",
        "provenance": {"author": "Jean-Marie Biansan", "software_version": "3.53",
                       "source_file": "base.equ", "notice": "data/sources/dozzzaqueux-3.53/about.txt",
                       "license_notice": "data/sources/dozzzaqueux-3.53/gpl.txt",
                       "constant_bibliography": "not supplied per record"},
        "species": species, "aliases": aliases, "ambiguous_aliases": ambiguous_aliases,
        "public_aliases": public_aliases,
        "naming_sha256": hashlib.sha256(naming_bytes).hexdigest(),
    }
    canonical = json.dumps(catalog, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    catalog["content_sha256"] = hashlib.sha256(canonical.encode()).hexdigest()
    return catalog, audit


def lua(value):
    if value is None:
        return "nil"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        if not math.isfinite(value):
            raise ValueError("Cannot serialize nonfinite number")
        return repr(value)
    if isinstance(value, str):
        # JSON's ASCII-control escapes differ from Lua's. Preserve UTF-8 and
        # explicitly use fixed-width decimal escapes for control characters.
        return '"' + ''.join('\\' + c if c in '\\"' else f'\\{ord(c):03d}' if ord(c) < 32 else c for c in value) + '"'
    if isinstance(value, list):
        return "{" + ",".join(lua(x) for x in value) + "}"
    if isinstance(value, dict):
        return "{" + ",".join("[" + lua(k) + "]=" + lua(v) for k, v in sorted(value.items())) + "}"
    raise TypeError(type(value))


def products(source):
    manifest = {"source": "Dozzzaqueux 3.53 / database 153", "files": {}}
    for name in ["base.equ", "atomes.ato", "about.txt", "gpl.txt"]:
        data = (source / name).read_bytes()
        manifest["files"][name] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
    raw = (source / "base.equ").read_text(encoding="utf-8-sig")
    catalog, audit = convert(raw, manifest["files"]["base.equ"]["sha256"])
    apply_reviewed_corrections(catalog, audit)
    manifest["catalogue_sha256"] = catalog["content_sha256"]
    # Keep records on separate lines for reviewable generated diffs.
    metadata = {k: v for k, v in catalog.items() if k != "species"}
    lines = ["-- Generated by tools/import_dozzzaqueux.py; do not edit.",
             "-- Derived from Jean-Marie Biansan's Dozzzaqueux database; see data/NOTICE.md.",
             "local data = " + lua(metadata), "data.species = {"]
    lines.extend("[" + lua(k) + "]=" + lua(v) + "," for k, v in sorted(catalog["species"].items()))
    lines.extend(["}", "return data", ""])
    return {
        "tex/luatex/luatitration/lua/luatitration-data-dozzzaqueux.lua": "\n".join(lines),
        "data/dozzzaqueux-audit.json": json.dumps(audit, ensure_ascii=False, indent=2) + "\n",
        "data/dozzzaqueux-manifest.json": json.dumps(manifest, indent=2, sort_keys=True) + "\n",
    }


def apply_reviewed_corrections(catalog, audit):
    """Apply only pinned editorial corrections; keep the raw audit and fields."""
    path = ROOT / 'data/dozzzaqueux-reviewed-corrections.json'
    raw = path.read_bytes()
    review = json.loads(raw)
    if review['source_sha256'] != catalog['source_sha256']:
        raise ValueError('Reviewed corrections require the pinned Dozzzaqueux source')
    for correction in review['corrections']:
        row = catalog['species'][correction['id']]
        if (row['source_lines'] != correction['source_lines']
                or row['charge'] != correction['original_charge']
                or row['derived_charge'] != correction['reviewed_charge']
                or row['issues'] != [{'code': 'charge-mismatch',
                    'declared': correction['original_charge'], 'derived': correction['reviewed_charge']}]):
            raise ValueError('Correction no longer matches the original anomaly')
        row['source_status'] = row['status']
        row['source_issues'] = row['issues']
        row['reviewed_correction'] = correction
        row['charge'] = correction['reviewed_charge']
        row['status'] = 'structurally-valid'
        row['issues'] = []
    catalog['corrections_sha256'] = hashlib.sha256(raw).hexdigest()
    catalog['reviewed_corrections'] = review['corrections']
    audit['reviewed_runtime_corrections'] = review['corrections']
    audit['runtime_quarantined_count'] = sum(r['status'] == 'quarantined' for r in catalog['species'].values())
    del catalog['content_sha256']
    canonical = json.dumps(catalog, ensure_ascii=False, sort_keys=True, separators=(',', ':'))
    catalog['content_sha256'] = hashlib.sha256(canonical.encode()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT / "data/sources/dozzzaqueux-3.53")
    parser.add_argument("--output", type=Path, default=ROOT)
    parser.add_argument("--check", action="store_true", help="Verify committed products without writing")
    args = parser.parse_args()
    generated = products(args.source)
    for name, content in generated.items():
        path = args.output / name
        if args.check:
            if not path.exists() or path.read_bytes() != content.encode("utf-8"):
                raise SystemExit(f"Out-of-date generated product: {path}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding="utf-8", newline="\n")
    print("Catalogue products match sources." if args.check else "Generated catalogue, audit and source manifest.")


if __name__ == "__main__":
    main()
