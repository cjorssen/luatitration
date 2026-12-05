# Database 159: source and transformation notice

Jean-Marie Biansan's Dozzzaqueux 4.02, dated 2026-12-05, contains database 159,
dated 2026-12-04. The author's supplied source tree is the source of the four
unmodified files in `sources/dozzzaqueux-4.02/`. Preserve `about.txt` and
`gpl.txt`; the upstream GPL terms apply to these records and derived tables.
There is no new per-record bibliography or separate data license claim.

Representation modified on 2026-12-05 by Christophe Jorssen for luatitration:
versioned serialization, explicit collision-checked identity/dependency
whitespace mappings, original record hashes, derived atomic compositions,
formation constants, masses, mhchem charge names and reviewed English aliases.
The new importer reuses the unchanged 153 converter for structural derivation;
its inherited version/provenance metadata is replaced explicitly for 159.
Raw source fields and source locations remain attached. See the review and
audit JSON files. No chemical constant is locally modified by this import.

The glycinium correction is already present upstream. HI and HMnO4 corrections
remain explicitly documented, source-scoped candidates for future qualified
profiles, not global edits to this raw catalogue. Structural validity is not
thermodynamic validation, unrestricted discovery or permission to calculate.
The catalogue is data-only and is excluded from the fourteen-source edition.

The corresponding editable inputs are the four source files, the unchanged
`species-names-en.json`, `dozzzaqueux-159-names.json`,
`dozzzaqueux-159-review.json`, `tools/import_dozzzaqueux.py` and
`tools/import_dozzzaqueux_159.py`. Original tools are LPPL 1.3c or later;
this does not relicense upstream chemical records. Source bytes and all
database-153 products remain unchanged.
