# Dated modifications to Dozzzaqueux representations

Modifier: Christophe Jorssen. Database-153 representation date: 2026-12-04.
Database-159 representation date: 2026-12-05; raw constants unchanged.
Upstream: Jean-Marie Biansan, Dozzzaqueux 3.53/database 153 and 4.02/database 159, GNU GPL.
Raw inputs are unchanged. Parsing, normalization, selections, aliases and
the explicit glycinium/HI/HMnO4 corrections are described in DATA-NOTICES.md.
Lua table payloads and scientific content fingerprints remain unchanged by
the dated distribution headers. No other dataset is supplied.

| Distributed Lua file | Editable selection / source |
| --- | --- |
| `luatitration-data-dozzzaqueux.lua` | `data/dozzzaqueux-reviewed-corrections.json`, `data/sources/dozzzaqueux-3.53/base.equ` |
| `luatitration-data-dozzzaqueux-159.lua` | `data/dozzzaqueux-159-review.json`, `data/sources/dozzzaqueux-4.02/base.equ` |
| `luatitration-data-legacy-ammines.lua` | `data/legacy-ammines-selection.json` |
| `luatitration-data-bertrand.lua` | `data/bertrand-selection.json` |
| `luatitration-data-legacy-copper-triiodometry.lua` | `data/legacy-copper-triiodometry-selection.json` |
| `luatitration-data-ethanol-final.lua` | `data/ethanol-final-selection.json` |
| `luatitration-data-ferrioxalate.lua` | `data/ferrioxalate-selection.json` |
| `luatitration-data-legacy-fixed-pools.lua` | `data/legacy-fixed-pools-selection.json` |
| `luatitration-data-legacy-hypochlorite.lua` | `data/legacy-hypochlorite-selection.json` |
| `luatitration-data-legacy-peroxide.lua` | `data/legacy-peroxide-selection.json` |
| `luatitration-data-silver-thiocyanate.lua` | `data/silver-thiocyanate-selection.json` |
| `luatitration-data-legacy-sulfur-acids.lua` | `data/legacy-sulfur-acids-selection.json` |
| `luatitration-data-legacy-triiodometry.lua` | `data/legacy-triiodometry-selection.json` |
| `luatitration-data-legacy-phenanthroline.lua` | `data/legacy-phenanthroline-selection.json` |
| `luatitration-data-legacy-winkler.lua` | `data/legacy-winkler-selection.json` |

The per-file input and output hashes are recorded in `products.json`.
Manifests and authored selection metadata under `data/` accompany these
representations. `rebuild.py --check` reconstructs and checks every product.
