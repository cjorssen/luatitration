# Reproducing the Dozzzaqueux data

This directory supplies the editable inputs and the complete Python import
closure needed to reproduce the fifteen distributed Lua catalogues. It has no
MINTEQ input, additional literature species dataset, solver binary or network
dependency. The original upstream files and GPL notices are under
`data/sources/dozzzaqueux-3.53/` and `data/sources/dozzzaqueux-4.02/`; `MODIFICATIONS.md` identifies the derived files,
modification date and source mappings.

The Python generators are independently written original code, copyright 2026
Christophe Jorssen, maintained under LPPL 1.3c or later. The package's LICENSE
and LICENSE-LPPL.txt contain the terms. The chemical inputs and derived records
retain the upstream GNU GPL terms; their original license text is supplied
inside this directory.

From the package root, with standard-library Python 3.9 or later:

```sh
python3 source/rebuild.py --check
python3 source/rebuild.py --output regenerated-data
```

`--check` reconstructs every product in memory and checks its recorded hash.
`--output` first verifies all products, then writes a separate directory with
`tex/lua/` tables and `data/` manifests. It does not modify an installed package.
The generated Lua tables include the same dated attribution headers as the
runtime files. Python 3.9.6 and 3.15.2 were tested for these selected factories;
a byte mismatch is an explicit failure, never an automatic data update.

The helper closure includes unused functions for other source models. Their
presence does not ship those datasets or enable them in this edition. Only
`rebuild_dozzzaqueux.products()` and its fifteen selected factories are invoked.
The TeX runtime never invokes Python or these source-maintenance tools.
