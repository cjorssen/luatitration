#!/usr/bin/env python3
"""Import the pinned database 159 without changing the historical 153 converter.

Original code: LPPL 1.3c or later. Chemical data retain Dozzzaqueux's GPL terms.
Only explicitly reviewed identifier whitespace is normalized. Raw fields and
record hashes remain attached; structural validity is not reaction admission.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path
import re

import import_dozzzaqueux as legacy

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/sources/dozzzaqueux-4.02"
REVIEW = ROOT / "data/dozzzaqueux-159-review.json"
NAMES = ROOT / "data/dozzzaqueux-159-names.json"
ARTIFACT = "tex/luatex/luatitration/lua/luatitration-data-dozzzaqueux-159.lua"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def seal(catalogue):
    catalogue.pop("content_sha256", None)
    encoded = json.dumps(catalogue, ensure_ascii=False, sort_keys=True,
                         separators=(",", ":")).encode()
    catalogue["content_sha256"] = sha(encoded)


def normalize(raw, mapping):
    """Normalize declared identity/dependency tokens, preserving line numbers.

    Even identical records that collide after mapping are rejected. Unknown
    whitespace, dangling targets and many-to-one identities cannot be repaired
    by opportunistic trimming. Formula/synonym fields are never rewritten.
    """
    records, used = {}, set()
    def replace_record(match):
        block = match[0]
        identity = re.search(r"<Identifiant>\n([^\n]*)\n</Identifiant>", block)
        if not identity:
            raise ValueError("Missing single-line source identity")
        original = identity[1]
        if original != original.strip() and original not in mapping:
            raise ValueError("Unreviewed identifier whitespace: " + repr(original))
        key = mapping.get(original, original)
        if key in records:
            raise ValueError("Identity collision after normalization: " + key)
        if original in mapping:
            used.add(original)
        parsed = legacy.parse(block)[0]["raw"]
        parsed["Identifiant"] = original
        records[key] = {"source_fields": parsed,
                        "source_record_sha256": sha(block.encode()),
                        "source_id": original, "decisions": []}
        changes = []
        if key != original:
            changes.append((identity.start(1), identity.end(1), key))
            records[key]["decisions"].append({"field": "Identifiant", "raw": original, "normalized": key})
        composition = re.search(r"<Composition>\n(.*?)\n</Composition>", block, re.S)
        if composition:
            lines = composition[1].split("\n")
            if len(lines) % 2:
                raise ValueError("Incomplete source composition: " + key)
            for i in range(1, len(lines), 2):
                dep = lines[i]
                if dep != dep.strip() and dep not in mapping:
                    raise ValueError("Unreviewed dependency whitespace: " + repr(dep))
                target = mapping.get(dep, dep)
                if target != dep:
                    records[key]["decisions"].append({"field": "Composition", "raw": dep, "normalized": target})
                    lines[i] = target
            changes.append((composition.start(1), composition.end(1), "\n".join(lines)))
        for start, end, text in sorted(changes, reverse=True):
            block = block[:start] + text + block[end:]
        return block
    normalized = re.sub(r"<Element>.*?</Element>", replace_record, raw, flags=re.S)
    if used != set(mapping):
        raise ValueError("Unused reviewed identity mapping")
    if any(v != v.strip() or v not in records for v in mapping.values()):
        raise ValueError("Invalid normalization target")
    return normalized, records


def add_names(catalogue, naming):
    rows = catalogue["species"]
    aliases = catalogue["public_aliases"]
    for key, english in naming["translations"].items():
        row = rows[key]
        public = legacy.public_identifier(english)
        if (public in rows and public != key) or (public in aliases and aliases[public] != key):
            raise ValueError("Public identity collision: " + public)
        row.update(name_en=english, public_id=public)
        aliases[public] = key
    for alias, key in naming["aliases"].items():
        if key not in rows or (alias in rows and alias != key) or (alias in aliases and aliases[alias] != key):
            raise ValueError("Alias identity collision: " + alias)
        aliases[alias] = key


def build(source=SOURCE):
    review_bytes, names_bytes = REVIEW.read_bytes(), NAMES.read_bytes()
    review, naming = json.loads(review_bytes), json.loads(names_bytes)
    inputs = {}
    for name, expected in review["source_files"].items():
        data = (source / name).read_bytes()
        if sha(data) != expected:
            raise ValueError("Pinned database 159 input changed: " + name)
        inputs[name] = {"bytes": len(data), "sha256": sha(data)}
    raw = (source / "base.equ").read_text(encoding="utf-8-sig")
    if legacy.field(raw, "Version") != "159":
        raise ValueError("Expected database 159")
    normalized, evidence = normalize(raw, review["identifier_mapping"])
    raw_blocks = re.findall(rb"<Element>.*?</Element>", (source / "base.equ").read_bytes(), re.S)
    if len(raw_blocks) != len(evidence):
        raise ValueError("Raw record evidence mismatch")
    for origin, block in zip(evidence.values(), raw_blocks):
        origin["source_record_sha256"] = sha(block)
    catalogue, audit = legacy.convert(normalized, inputs["base.equ"]["sha256"])
    for key, row in catalogue["species"].items():
        origin = evidence[key]
        if origin["decisions"]:
            row["normalized_source_fields"] = copy.deepcopy(row["source_fields"])
            row["identifier_normalization"] = origin["decisions"]
        row["source_fields"] = origin["source_fields"]
        row["source_id"] = origin["source_id"]
        row["source_record_sha256"] = origin["source_record_sha256"]
    for correction in review["correction_review"]:
        row = catalogue["species"][correction["id"]]
        if row["source_lines"] != correction["source_lines"]:
            raise ValueError("Correction source location changed")
        if row["source_fields"][correction["field"]] != correction["raw_value"]:
            raise ValueError("Correction source evidence changed")
    add_names(catalogue, naming)
    catalogue.update(id="dozzzaqueux-159", runtime_calculations=False,
        calculation_limitation="Database 159 is imported for inspection; no calculation domain is qualified yet",
        provenance={"author": "Jean-Marie Biansan", "software_version": "4.02",
                    "source_file": "base.equ", "notice": "data/sources/dozzzaqueux-4.02/about.txt",
                    "license_notice": "data/sources/dozzzaqueux-4.02/gpl.txt",
                    "constant_bibliography": "not supplied per record"},
        import_review_sha256=sha(review_bytes), naming_overlay_sha256=sha(names_bytes),
        correction_review=review["correction_review"], applied_constant_corrections=[],
        identifier_mapping=review["identifier_mapping"])
    seal(catalogue)
    audit.update(id=catalogue["id"], source_sha256=catalogue["source_sha256"],
                 content_sha256=catalogue["content_sha256"],
                 identifier_normalization={k: v["decisions"] for k,v in evidence.items() if v["decisions"]},
                 english_translation_count=sum("name_en" in r for r in catalogue["species"].values()),
                 correction_review=review["correction_review"], runtime_calculations=False)
    manifest = {"id": catalogue["id"], "source": "Dozzzaqueux 4.02 / database 159",
                "files": inputs, "catalogue_sha256": catalogue["content_sha256"],
                "runtime_calculations": False, "source_record_count": audit["source_record_count"],
                "import_review_sha256": sha(review_bytes), "naming_overlay_sha256": sha(names_bytes),
                "naming_base_sha256": catalogue["naming_sha256"]}
    return catalogue, audit, manifest


def products(source=SOURCE):
    catalogue, audit, manifest = build(source)
    metadata = {k:v for k,v in catalogue.items() if k != "species"}
    lines = ["-- Generated by tools/import_dozzzaqueux_159.py; do not edit.",
             "-- Dozzzaqueux 4.02 / database 159, Jean-Marie Biansan; upstream GPL terms.",
             "-- Representation modified 2026-12-05 by Christophe Jorssen: see data/dozzzaqueux-159-NOTICE.md.",
             "local data = " + legacy.lua(metadata), "data.species = {"]
    lines.extend("[" + legacy.lua(k) + "]=" + legacy.lua(v) + ","
                 for k,v in sorted(catalogue["species"].items()))
    lines.extend(["}", "return data", ""])
    return {ARTIFACT: "\n".join(lines),
            "data/dozzzaqueux-159-audit.json": json.dumps(audit, ensure_ascii=False, indent=2) + "\n",
            "data/dozzzaqueux-159-manifest.json": json.dumps(manifest, ensure_ascii=False, indent=2) + "\n"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--source", type=Path, default=SOURCE)
    args = parser.parse_args()
    # Complete validation before any output; failed imports preserve valid files.
    generated = products(args.source)
    for name, content in generated.items():
        path = ROOT / name
        if args.check:
            if not path.is_file() or path.read_bytes() != content.encode():
                raise SystemExit("Stale database 159 product: " + name)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content.encode())
    print("Database 159 products " + ("verified" if args.check else "generated") + "; calculations remain disabled")


if __name__ == "__main__":
    main()
