# luatitration 0.5.0

This version adds an explicit full-source Dozzzaqueux model alongside the
fourteen existing source interpretations. Select
`data source=dozzzaqueux-159, model=dozzzaqueux` to discover accessible species
from the beaker and burette, solve the permitted inventory, inspect the log,
and optionally make deliberate species exclusions. The default source and
existing protected molecular and oxidation-state contracts are preserved.

The full-source model uses ideal aqueous activities at 298.15 K, unit water
activity and finite ideal solids. Its `redox` option follows the upstream
water-redox discovery barriers; it does not mean the same oxidation-state
restriction as ordinary source profiles. All eligible phases and original
material, charge and solvent balances remain certified. Finite qualification
is not a guarantee of convergence for every mixture or of the accuracy of
every original chemical datum.

Preparations support aliquots, dilution, liquid/solid separation and reuse.
Declared external conversions add `protocol/conversion/sample atoms` with
neutral sample composition, balanced products/reagents, inferred reaction water
and feasible reagent extraction before products. Their yield is supplied by
the user; reaction kinetics and experimental selectivity are not predicted.

Numerical boundary handling now exposes nonnegative combinations of balances.
At the nitrate-only copper endpoint, six ammonia-bearing species are exactly
absent and the formerly artificial potential is undefined. Small positive
inventories retain their own balance scales. No acceptance tolerance is relaxed.

Additional interfaces provide solver continuation, inventory support diagnostics,
empirical threshold brackets, explicit-window Gran fits, ideal metal-electrode
response and potential relative to a supplied reference electrode. Conductivity
requires a mobility for every retained ion; missing values are never zero-filled.

The distribution includes systematic documentation, executable examples and a
full-source companion guide. It uses LuaTeX, PGF/TikZ and PGFPlots without runtime
shell escape, external solver or network access. Plain LuaTeX, LuaLaTeX and
ConTeXt MkIV are supported; LMTX and older dependency versions are unqualified.

The package was vibe-coded with OpenAI Codex and the Astra-6 model under
Christophe Jorssen's direction. Original code and documentation are maintained
under LPPL 1.3c or later; Dozzzaqueux data retain their separate GNU GPL terms
and complete corresponding sources. No scientific certification is implied.
