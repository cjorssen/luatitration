-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Intact vitamin-C pool with proton-coupled, two-electron iodine exchange.
local util=require('luatitration-util')
local network=require('luatitration-network')
local M={catalogue='dozzzaqueux-ascorbate-iodine-25C'}
function M.profile(db,request)
 local meta=db.metadata();assert(meta.id==M.catalogue,'Ascorbate source mismatch')
 local mode=request.redox or 'off'
 assert(mode=='off' or mode=='on','Redox must be off or on')
 local constants=request.constants or {};util.fields(constants,{pKa=true},'ascorbate constants')
 assert(not constants.pKa or next(constants.pKa)==nil,'Ascorbate source constant overrides are not implemented')
 assert(mode=='on' or request.reference_potential_V==nil,'Reference potential requires redox=on')
 local reference=request.reference_potential_V or 0
 assert(type(reference)=='number' and reference==reference and math.abs(reference)<=5,
  'Reference potential must be between -5 and 5 V')
 local p={id='ascorbate-iodine-ideal-molar-v1',redox=mode,activity_model='ideal',temperature_K=298.15,
  concentration_scale='mol/L',water_activity=1,aqueous={},solids={},assignment={},masters={},
  components=mode=='on' and {'charge','iodine','ascorbate','reduced','oxidized'} or
   {'charge','iodide','iodine_zero','ascorbate_reduced','ascorbate_oxidized'},
  master_charges={1,0,0,0,0},redundant_balances=true,seed_from_species=true,
  charge_protons={},proton=db.resolve('H+'),hydroxide=db.resolve('OH-'),
  limitations=util.copy(meta.review_limitations),
  potential_reference='relative to I3-/I- standard potential, plus explicit reference offset',
  reference_potential_V=reference,slope_V=8.31446261815324*298.15*math.log(10)/96485.33212}
 local function row(name) return db.get(name) end
 p.pKw=-row('OH-').log_beta;p.association_logK=meta.association_logK
 p.exchange_logK=meta.ascorbate_exchange_logK
 p.pKas={row('C6H8O6(aq)').log_beta-row('C6H7O6-').log_beta,
  row('C6H7O6-').log_beta-row('C6H6O6^2-').log_beta}
 for _,name in ipairs({'Na+','K+','Cl-','NO3-'}) do
  local r=row(name);p.components[#p.components+1]=r.id;p.master_charges[#p.master_charges+1]=r.charge
 end
 local function add(name,on,off,beta,protons)
  local r=row(name);local coeff=mode=='on' and on or off
  network.append(db,p,r.id,coeff,{log_beta=beta or 0,source_reference=r.source_reference},r.phase=='aqueous')
  if protons then p.charge_protons[r.id]=protons end
 end
 add('H+',{},{});add('OH-',{},{},-p.pKw)
 for _,name in ipairs({'Na+','K+','Cl-','NO3-'}) do local id=db.resolve(name);add(name,{[id]=1},{[id]=1}) end
 add('I-',{iodine=1,reduced=1},{iodide=1})
 -- Acid forms have the same intact molecular and electron inventories. The
 -- explicit proton residuals allow charge rebasing without declaring them ionic.
 add('C6H8O6(aq)',{ascorbate=1,reduced=2},{ascorbate_reduced=1},0,2)
 add('C6H7O6-',{ascorbate=1,reduced=2},{ascorbate_reduced=1},-p.pKas[1],1)
 add('C6H6O6^2-',{ascorbate=1,reduced=2},{ascorbate_reduced=1},-p.pKas[1]-p.pKas[2])
 add('C6H6O6(aq)',{ascorbate=1,oxidized=1},{ascorbate_oxidized=1},mode=='on' and p.exchange_logK or 0)
 add('I2(aq)',{iodine=2,oxidized=1},{iodine_zero=1})
 add('I3-',{iodine=3,reduced=1,oxidized=1},{iodide=1,iodine_zero=1},p.association_logK)
 add('I2(s)',{iodine=2,oxidized=1},{iodine_zero=1},row('I2(s)').log_beta-row('I2(aq)').log_beta)
 p.ascorbate_species={db.resolve('C6H8O6(aq)'),db.resolve('C6H7O6-'),db.resolve('C6H6O6^2-'),db.resolve('C6H6O6(aq)')}
 if mode=='on' then
  p.rank_by_total={reduced=true,oxidized=true}
  p.balance_difference_window=.1
  p.balance_differences={reduced='iodine',oxidized='ascorbate'}
  p.redox_couples={
   {ox=db.resolve('I3-'),red=db.resolve('I-'),red_coefficient=3,electrons=2,E0=reference},
   {ox=db.resolve('I2(aq)'),red=db.resolve('I-'),red_coefficient=2,electrons=2,
    E0=reference+p.slope_V*p.association_logK/2},
   {ox=db.resolve('C6H6O6(aq)'),red=db.resolve('C6H8O6(aq)'),protons=2,electrons=2,
    E0=reference+p.slope_V*(p.association_logK-p.exchange_logK)/2}}
 end
 return p
end
return M
