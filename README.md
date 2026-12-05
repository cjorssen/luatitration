# luatitration

Calculate aqueous titration equilibria in LuaTeX and draw the results with
PGFPlots. Describe what enters the beaker and burette, inspect the selected
species, and reuse one calculation for pH, concentrations, finite solids and
optional reaction-extent plots.

![Strong-acid titration calculated in LuaTeX](doc/images/acid-titration.png)

*Analytical preparation, dilution and an ordinary PGFPlots pH curve.*

![Net reaction extents during titration](doc/images/reaction-extents.png)

*Reaction coordinates in an explicitly chosen basis; they are not kinetic paths.*

The package was **vibe-coded with OpenAI Codex and the Astra-6 model** under
Christophe Jorssen's direction.

## First plot

```tex
\documentclass{article}
\usepackage{pgfplots}
\pgfplotsset{compat=1.18}
\usepgfplotslibrary{titration}
\begin{document}
\pgfplotsset{titration/build={
  name=acid,
  beaker={solution/HCl={concentration=0.1 mol/L,volume=10 mL},
          dilute to=50 mL},
  burette={solution/NaOH={concentration=0.1 mol/L}},
  volume max=20 mL}}
\begin{tikzpicture}
  \begin{axis}[titration axis,
    xlabel={Added volume (mL)},ylabel={pH}]
    \addtitration[blue,thick,mark=none]{acid};
  \end{axis}
\end{tikzpicture}
\end{document}
```

Compile with LuaLaTeX. A solution's concentration is the analytical
concentration of the solute used to prepare it. It is not a prescribed
individual equilibrium concentration. Mixing, dilution and finite additions
are accounted for before the equilibrium is solved.

## Installation and documentation

In the browsing archive, copy the contents of `tex/` (including `lua/`) into
`TEXMF/tex/luatex/luatitration/`. The optional TDS archive can instead be unpacked
at the root of a TEXMF tree. Refresh your distribution's filename database if
required. Keep all files together: the loader binds components to the selected
TeX library and rejects an incomplete installation. Load the library before
requiring its Lua modules; previously loaded modules have unverified ownership
and are rejected.

Dependencies are LuaTeX, PGF/TikZ and PGFPlots. There is no runtime shell escape,
network, external solver or PHREEQC dependency. Plain LuaTeX loads
`pgfplots.tex` and `\usepgfplotslibrary{titration}`; ConTeXt MkIV loads
`\usemodule[pgfplots]` and `\usepgfplotslibrary[titration]`. LMTX is not qualified.
The library does not set global compatibility, fonts or axis bounds.

The [user manual](doc/luatitration-manual.pdf) contains
52 inline executable examples, a systematic command/key reference, preparation
recipes, algorithms, approximations and data provenance. The supplied manual
PDF and index are built from those sources. After installing the package,
change to `doc/` in the browsing archive and run:

```sh
lualatex -no-shell-escape -halt-on-error luatitration-manual.tex
makeindex luatitration-manual.idx
```

Repeat both commands until cross-references and the index stabilize. Building
the manual also requires the matching PGF manual facilities, `ltxdoc`,
`geometry`, `amsmath`, `hyperref` and MakeIndex. All figures are calculated during
compilation. The data sources and optional regeneration tools are explained in
[source/README.md](source/README.md); they are never needed by a TeX run.

## Scientific scope

Ideal equilibrium is the default, with redox off. Accessible aqueous species
and solids are retained within the **selected source's** conservation and
reaction permissions. The inventory is logged, and explicit exclusions can
simplify a model. This is not unrestricted coverage of the upstream databases.

This data edition uses Dozzzaqueux only: fourteen existing database-153
interpretations plus the full database-159 catalogue. Select
`data source=dozzzaqueux-159, model=dozzzaqueux` for input-driven discovery
and ideal atomic equilibrium; see the [full-source guide](doc/luatitration-upstream.pdf).
Its redox switch controls water-redox discovery barriers, not general
oxidation-state exchange. Existing source defaults and protected pools remain
unchanged. The full-source guide has six executable examples.

The bounded source interpretations cover acid/base, precipitation, complexation, EDTA,
controlled redox and declared indirect assays. Restricted triiodide examples
omit neutral dissolved iodine; hypochlorite also omits dissolved chlorine.
Unprotonated phenanthroline and legacy peroxide examples are explicitly
incomplete or discrepant source comparisons, not experimentally validated assays.
Gas exchange, nonideal solid models, kinetics and universal optical endpoints
are not implemented. Some equilibrium constants are conditional or approximate.
A passed numerical certificate validates the declared equations to their
tolerances, not their experimental accuracy.

Optional reaction analysis gives net equilibrium coordinates with explicit
reference, basis and normalization. User equations receive ordered priority;
independent completion and dependent equations are reported. Plot filters do
not change the chemical model.

## Version, author and license

Runtime identifier: **0.5.0**. Tested formats: plain LuaTeX, LuaLaTeX and
ConTeXt MkIV with LuaTeX in TeX Live 2026 on macOS arm64 (LuaTeX/LuaHBTeX
1.24.0, PGF 3.1.12, PGFPlots 1.18.3, MkIV 2026.09.10).
Earlier dependency versions and other platforms are unqualified, not forcibly
rejected. See [the changes in this version](CHANGELOG.md). Repository: [cjorssen/luatitration](https://github.com/cjorssen/luatitration).

The documented TeX/PGF interface is preserved from `0.4.x` and stable throughout `0.5.x`: command and key
meanings, scopes, defaults, query fields and units are preserved. Scientific
corrections may change numerical results and are explicitly documented with
provenance and renewed validation. Fingerprints are opaque review stamps;
handles, automatic reaction IDs across different analyses and internal Lua
tables are not persistent interchange formats. Planned interface removals are
announced in a minor release and retained through at least the following minor
series when scientifically safe. Reproducibility requires the exact package
version, source and options. See the manual for the complete compatibility policy.

Author and Current Maintainer: **Christophe Jorssen
<christophe.jorssen@gmail.com>**. Maintenance status: **maintained**.
Original code and documentation: **LPPL 1.3c or later**, as specified in
[LICENSE](LICENSE) and [the license text](LICENSE-LPPL.txt).
Imported and derived chemical data have separate terms and attribution:
[THIRD-PARTY.md](THIRD-PARTY.md), [DATA-NOTICES.md](DATA-NOTICES.md).
The data retain the existing upstream GPL grant and corresponding-source
obligations.
