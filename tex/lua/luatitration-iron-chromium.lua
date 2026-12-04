-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Native MINTEQ Fe(II/III)-Cr(III/VI) exchange; no free electron inventory.
local util=require('luatitration-util')
local molal=require('luatitration-molal')
local network=require('luatitration-network')
local M={catalogue='minteq-v4-iron-chromium-25C'}
function M.profile(db,request)
 assert(db.metadata().id==M.catalogue,'Fe/Cr source mismatch')
 local mode=request.redox or 'off'
 assert(mode=='on' or mode=='off','Redox must be off or on')
 local constants=request.constants or {};util.fields(constants,{pKa=true},'native-source constants')
 assert(not constants.pKa or next(constants.pKa)==nil,'Native-source constant overrides are not implemented')
 assert(mode=='on' or request.reference_potential_V==nil,'Reference potential requires redox=on')
 local p=molal.profile(db);p.limitations=util.copy(db.metadata().review_limitations)
 p.stop_on_strict_certificate=true
 p.phase_seed_fallback=true
 p.id='iron-chromium-ideal-molal-v1';p.redox=mode
 if mode=='off' then return p end
 local reference=request.reference_potential_V or 0
 assert(type(reference)=='number' and reference==reference and math.abs(reference)<=5,
  'Reference potential must be between -5 and 5 V')
 local fe2,fe3,cr3,cr6=db.resolve('Fe^2+'),db.resolve('Fe^3+'),db.resolve('Cr(OH)2+'),db.resolve('CrO4^2-')
 local exchange=db.get(cr3).source_record.log_k_25-3*db.get(fe2).source_record.log_k_25
 local potassium,nitrate=db.resolve('K+'),db.resolve('NO3-')
 network.rebase(db,p,{components={'charge','iron','chromium_capacity','reduced','oxidized',potassium,nitrate},
  master_charges={1,0,0,0,0,1,-1},pools={
   [fe2]={coefficients={iron=1,reduced=1}},[fe3]={coefficients={iron=1,oxidized=1}},
   [cr3]={coefficients={chromium_capacity=3,reduced=3},log_beta=exchange,protons=6},
   [cr6]={coefficients={chromium_capacity=3,oxidized=3}},
   [potassium]={coefficients={[potassium]=1}},[nitrate]={coefficients={[nitrate]=1}}}})
 p.redundant_balances=true;p.seed_from_species=true
 p.rank_by_total={reduced=true,oxidized=true}
 -- Preserve the trace-resolving residual R - 3 Cr = Fe(II) - 3 Cr(VI).
 p.balance_differences={reduced='chromium_capacity',oxidized='iron'};p.balance_difference_window=.1
 -- Fit seeds from simple ionic masters before hydrolysis or condensed species.
 local order={[p.proton]=1,[p.hydroxide]=2,[fe2]=3,[fe3]=4,[cr6]=5,[cr3]=6}
 table.sort(p.aqueous,function(a,b)
  local x,y=order[a.id] or 100,order[b.id] or 100
  return x<y or (x==y and a.id<b.id)
 end)
 p.exchange_logK=exchange
 p.slope_V=8.31446261815324*298.15*math.log(10)/96485.33212
 p.reference_potential_V=reference
 p.potential_reference='relative to native Fe(III)/Fe(II) standard potential, plus explicit reference offset'
 local chromium=exchange+db.get('Cr^3+').log_beta
 p.redox_couples={
  {ox=fe3,red=fe2,E0=reference},
  {ox=cr6,red=db.resolve('Cr^3+'),protons=8,electrons=3,E0=reference+p.slope_V*chromium/3},
  {ox=db.resolve('Cr2O7^2-'),red=db.resolve('Cr^3+'),red_coefficient=2,protons=14,electrons=6,
   E0=reference+p.slope_V*(2*chromium-db.get('Cr2O7^2-').log_beta)/6}}
 return p
end
return M
