#!/usr/bin/env python3
"""Rebuild the Dozzzaqueux edition without importing any supplemental data.

Run with --check to compare products byte for byte. Python helpers are shared
with the development extensions, but only the selected factories below are
called; their editable inputs are shipped in the data-source companion tree.
No scientific corrections or constants are introduced by this entrypoint.
"""
import argparse
from pathlib import Path
import json

import import_dozzzaqueux as legacy
import import_dozzzaqueux_159 as upstream
import import_silver_thiocyanate as fixed
import import_bertrand as bertrand
import import_combined_assays as combined
import import_legacy_edition as edition
from import_competition_extensions import emit

ROOT = Path(__file__).resolve().parents[1]


def products():
    result = legacy.products(ROOT / 'data/sources/dozzzaqueux-3.53')
    result.update(fixed.products())
    result.update(bertrand.products())
    for stem in ('legacy-ammines', 'legacy-sulfur-acids'):
        spec = json.loads((ROOT / ('data/' + stem + '-selection.json')).read_text())
        data, accounting = fixed.catalogue_data(spec)
        result.update(emit(data, accounting, stem))
    for stem in ('ethanol-final', 'ferrioxalate'):
        data, accounting = combined.catalogue_data(stem)
        generated = emit(data, accounting, stem)
        name = 'tex/luatex/luatitration/lua/luatitration-data-' + stem + '.lua'
        generated[name] = generated[name].replace(
            'tools/import_competition_extensions.py', 'tools/import_combined_assays.py', 1)
        result.update(generated)
    result.update(edition.products())
    result.update(upstream.products())
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    for name, content in products().items():
        path = ROOT / name
        if args.check:
            if path.read_bytes() != content.encode('utf-8'):
                raise SystemExit('Out-of-date Dozzzaqueux product: ' + name)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding='utf-8')
    print('Selected Dozzzaqueux catalogues ' + ('checked.' if args.check else 'generated.'))


if __name__ == '__main__':
    main()
