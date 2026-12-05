"""Pure presentation mapping for distributed data; no thermodynamic mutation.

Copyright 2026 Christophe Jorssen. LPPL 1.3c or later; maintained.
This helper also accompanies the data regeneration sources.
"""
from pathlib import PurePosixPath

MODIFIED = '2026-12-04'
DATA_PREFIX = 'tex/luatex/luatitration/lua/'


def published_path(name):
    if name.startswith(DATA_PREFIX) and name.endswith('.lua'):
        return 'tex/lua/' + PurePosixPath(name).name
    assert name.startswith('data/'), name
    return name


def published_bytes(name, content):
    """Add a dated attribution header; retain the complete original bytes."""
    if isinstance(content, str):
        content = content.encode('utf-8')
    if name.startswith(DATA_PREFIX) and name.endswith('.lua'):
        if name.endswith('luatitration-data-dozzzaqueux-159.lua'):
            return (b'-- Derived from Dozzzaqueux 4.02, database 159.\n'
                    b'-- Upstream copyright Jean-Marie Biansan, 2005-2026; GNU GPL.\n'
                    b'-- Modified representation by Christophe Jorssen, 2026-12-05.\n'
                    b'-- Numerical payload unchanged; see DATA-NOTICES.md and source/MODIFICATIONS.md.\n') + content
        return (f'-- Derived from Dozzzaqueux 3.53, database 153.\n'
                f'-- Upstream copyright Jean-Marie Biansan, 2005-2019; GNU GPL.\n'
                f'-- Modified representation by Christophe Jorssen, {MODIFIED}.\n'
                '-- Parsing, normalization, selections, aliases and explicit reviewed corrections.\n'
                '-- Numerical payload unchanged by this distribution notice.\n'
                '-- See DATA-NOTICES.md and source/MODIFICATIONS.md for terms and source.\n').encode() + content
    return content
