# Dozzzaqueux data notices

## Upstream material

Dozzzaqueux 3.53 (2 October 2019), database 153, is copyright Jean-Marie Biansan,
2005–2019. Its original author notice declares the GNU GPL. The complete supplied
version 2 license and author notice are preserved verbatim in
[source/data/sources/dozzzaqueux-3.53/gpl.txt](source/data/sources/dozzzaqueux-3.53/gpl.txt)
and [about.txt](source/data/sources/dozzzaqueux-3.53/about.txt).
The raw `base.equ` and `atomes.ato` files are unchanged. The source database does
not provide systematic per-record bibliographic attribution; retaining a value
does not independently certify its experimental origin or accuracy.

Dozzzaqueux 4.02 (5 December 2026), database 159, is additionally supplied,
copyright Jean-Marie Biansan, 2005–2026, under the same upstream GPL grant.
Its unmodified [author notice](source/data/sources/dozzzaqueux-4.02/about.txt),
[license](source/data/sources/dozzzaqueux-4.02/gpl.txt), atom table and reaction
file accompany the versioned representation. Its 2026-12-05 modifications
normalize explicitly reviewed identifier whitespace and add English aliases;
no raw constant is changed. The import review and record hashes are preserved.

## Modified representations

Christophe Jorssen's luatitration representations, dated 2026-12-04, parse the
original reactions, normalize formation equations, preserve source identities
and raw fields, add English aliases and mhchem-style charges, define explicit
conserved pools, select source-bound closures and serialize Lua data. The
applicable upstream GPL terms remain attached to these records. They are not
relicensed under LPPL. The dated per-file inventory is in
[source/MODIFICATIONS.md](source/MODIFICATIONS.md); editable inputs, manifests
and complete required generator sources accompany the package.

The full raw catalogue and thirteen bounded source interpretations are supplied.
These fourteen views of database 153 are accompanied by the full database-159
catalogue for the explicit atomic model. This does not certify every raw
chemical identity or guarantee convergence for every mixture. Molecular pools, oxidation permissions, source conditions and missing
pathways are documented in the manual and per-source selections.

Three existing corrections are explicit:

- The glycinium charge changes from -1 to +1 to agree with its own formula and
  reaction. The original field is retained in the correction evidence.
- Selected triiodide sources use the reviewed HI formation logarithm -9.5 instead
  of the raw +9.5. Their selection files retain the raw line, reaction and acidity
  reference. This does not invent an I2(aq) datum.
- Selected Mn sources use the reviewed HMnO4 protonation logarithm -2.25 instead
  of +2.2. The attribution is Shi et al., *Chemical Science* (2022),
  [DOI 10.1039/D2SC03089F](https://doi.org/10.1039/D2SC03089F), citing the earlier
  Bailey measurement; that older measurement was not independently retrieved.

All other retained numerical records keep their source values. Published Lua
headers add attribution and a modification date without changing the table
payload or scientific fingerprints. Earlier input values remain available in
the unmodified raw files and correction metadata.

## Deliberate limitations

The raw Boehmite record defines Al(OH)3 rather than the usual AlOOH formula.
The restricted iodine models omit I2(aq); the hypochlorite model also omits
Cl2(aq). Ligand protonation is absent from the phenanthroline comparison.
The database-153 raw peroxide data differ strongly from supplemented reference models.
These limitations remain explicit; they are not silently repaired using another
database. Numerical agreement with a solver using the same equations is not
experimental validation. No gas exchange, nonideal solids, kinetic model or
universal optical endpoint is supplied.

Original generation code has the separate LPPL terms in [LICENSE](LICENSE).
It is not the Dozzzaqueux Pascal solver. Standard-library Python regeneration is
optional and is described in [source/README.md](source/README.md). Runtime
compilation uses only LuaTeX and the selected local Lua tables.
