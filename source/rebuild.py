#!/usr/bin/env python3
"""Reproduce the distributed catalogues from their supplied editable sources.

Copyright 2026 Christophe Jorssen. LPPL 1.3c or later; maintained.
Installed as source/rebuild.py; standard-library Python 3.9 or later.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'generators'))
from rebuild_dozzzaqueux import products
from publication_data import published_bytes, published_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true', help='Verify every regenerated product in memory')
    mode.add_argument('--output', type=Path, help='Write regenerated products to this separate directory')
    args = parser.parse_args()
    expected = json.loads((ROOT / 'products.json').read_text())
    result = products()
    assert set(result) == set(expected), 'Unexpected or missing generated products'
    # Verify everything before writing anything. This also catches interpreter
    # rounding differences without overwriting a valid distribution.
    output = {}
    for name, content in result.items():
        assert hashlib.sha256(content.encode()).hexdigest() == expected[name]['original_sha256'], name
        data = published_bytes(name, content)
        target = published_path(name)
        assert target == expected[name]['output']
        assert hashlib.sha256(data).hexdigest() == expected[name]['sha256'], name
        output[target] = data
    if args.output:
        destination = args.output.resolve()
        assert destination != ROOT and ROOT not in destination.parents, 'Use a separate output directory'
        for name, data in output.items():
            target = destination / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
    print('Verified', len(output), 'Dozzzaqueux products, including fourteen Lua catalogues.')


if __name__ == '__main__':
    main()
