# Third-party material

Original solver, interface, documentation and Python regeneration code are
maintained by Christophe Jorssen under LPPL 1.3c or later. Chemical records
retain their own provenance and upstream terms.

| Material | Origin and supplied terms |
| --- | --- |
| Dozzzaqueux 3.53, database 153, and derived Lua catalogues | Jean-Marie Biansan, copyright 2005–2019; GNU GPL, with the supplied version 2 text and original author notice under `source/data/sources/dozzzaqueux-3.53/`. Dated modifications are listed in `source/MODIFICATIONS.md` and in the Lua file headers. |
| Dozzzaqueux 4.02, database 159 | Jean-Marie Biansan, copyright 2005–2026; GNU GPL. Original author and license notices are preserved under `source/data/sources/dozzzaqueux-4.02/`; representation changes are listed in `source/MODIFICATIONS.md`. |
| Reviewed corrections | The glycinium charge field is reconciled with its original equation. Source-scoped HI and HMnO4 corrections retain raw values and attributed references; see [DATA-NOTICES.md](DATA-NOTICES.md). They do not add another reaction database. |
| PGF/TikZ, PGFPlots, TeX engines and formats | Installed separately; not vendored. Their own licenses apply. |
| LPPL text | LaTeX3 Project, version 1.3c, 2008-05-04; included verbatim as [LICENSE-LPPL.txt](LICENSE-LPPL.txt). |

This edition contains no MINTEQ database, literature species supplement,
external solver, article text, third-party figure or PDF. The independently
written Lua solver is not a translation of the Pascal solver. The LPPL license
for original code does not replace the GPL terms of the data it reads.
Corresponding chemical-data sources and the necessary regeneration code are
included under `source/`; no future download or written source offer is needed
to obtain the files supplied with this package.
