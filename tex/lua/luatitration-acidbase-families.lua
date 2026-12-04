-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Reviewed protonation ladders, ordered from most to least protonated.
-- No constants are copied here: the profile derives them from its own source.
-- Adding an entry requires a chemical review, tests and documentation.
return {
  {name='acetate',species={'CH3COOH','CH3COO-'}},
  {name='ammonia',species={'NH4+','NH3(aq)'}},
  {name='carbonate',species={'CO2(aq)','HCO3-','CO3^2-'},water={-1,0}},
  {name='phosphate',species={'H3PO4(aq)','H2PO4-','HPO4^2-','PO4^3-'}},
  {name='lactate',species={'Lactic acid(aq)','Lactate-'}},
  {name='benzoate',species={'Benzoic acid(aq)','Benzoate-'},
    -- Conservative qualification domain, not a solubility-product model.
    maximum_total_mol_L=0.001},
  {name='methacrylate',species={'Methacrylic acid','Methacrylate'}},
  {name='glycine',species={'GlycH+','Glycine(aq)','Glyc-'}},
  {name='phthalate',species={'Phthalic acid(aq)','H(o-Phthalate)-','o-Phthalate^2-'}},
  {name='sulfate',species={'H2SO4(aq)','HSO4-','SO4^2-'}},
}
