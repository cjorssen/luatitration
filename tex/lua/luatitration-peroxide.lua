-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Controlled Mn redox and intact OO inventory; no water-redox pathway.
local util=require('luatitration-util')
local network=require('luatitration-network')
local M={catalogue='minteq-peroxide-permanganate-25C'}
function M.profile(db,request)
 local meta=db.metadata();assert(meta.id==M.catalogue,'Peroxide source mismatch')
 local mode=request.redox or 'off';assert(mode=='off' or mode=='on','Redox must be off or on')
 local constants=request.constants or {};util.fields(constants,{pKa=true},'peroxide constants')
 assert(not constants.pKa or next(constants.pKa)==nil,'Peroxide source constant overrides are not implemented')
 assert(mode=='on' or request.reference_potential_V==nil,'Reference potential requires redox=on')
 local reference=request.reference_potential_V or 0
 assert(type(reference)=='number' and reference==reference and math.abs(reference)<=5,'Reference potential must be between -5 and 5 V')
 local p={id='peroxide-permanganate-ideal-molal-v1',redox=mode,activity_model='ideal',temperature_K=298.15,
  concentration_scale='mol/kg water',water_activity=1,aqueous={},solids={},assignment={},masters={},
  components=mode=='on' and {'charge','manganese_capacity','oxygen_capacity','reduced','oxidized','potassium','nitrate'} or
   {'charge','Mn2','Mn3','Mn4','Mn6','Mn7','peroxide','dioxygen','potassium','nitrate'},
  stop_on_strict_certificate=true,phase_seed_fallback=true,master_charges={},redundant_balances=true,seed_from_species=true,charge_protons={},
  proton=db.resolve('H+'),hydroxide=db.resolve('OH-'),limitations=util.copy(meta.review_limitations),
  slope_V=8.31446261815324*298.15*math.log(10)/96485.33212,reference_potential_V=reference,
  potential_reference='relative to native MnO4-/Mn(II) standard potential, plus explicit reference offset'}
 for i=1,#p.components do p.master_charges[i]=i==1 and 1 or 0 end
 local anchor=-db.get('MnO4-').log_beta/5
 p.native_reference_logK=anchor;p.peroxide_reduction_logK=meta.peroxide_reduction_logK
 for _,id in ipairs(db.ids()) do if id~='H2O' and id~='e[-]' then
  local r=db.get(id);local b=r.basis;local mn=r.atoms.Mn or 0
  local oo=(id=='O2(aq)' or id=='H2O2(aq)' or id=='HO2[-]') and 1 or 0
  local peroxide=(id=='H2O2(aq)' or id=='HO2[-]') and 1 or 0
  local ox=0;for state,n in pairs(r.manganese_pools or {}) do ox=ox+(tonumber(state)-2)*n end
  local coeff={manganese_capacity=5*mn,oxygen_capacity=2*oo,reduced=5*mn-ox+2*peroxide,
   oxidized=ox+2*(oo-peroxide),potassium=b['K[+]'] or 0,nitrate=b['NO3[-]'] or 0,
   peroxide=peroxide,dioxygen=oo-peroxide}
  for state,n in pairs(r.manganese_pools or {}) do coeff['Mn'..state]=n end
  local selected={};for i=2,#p.components do selected[p.components[i]]=coeff[p.components[i]] or 0 end
  network.append(db,p,id,selected,{source_log_beta=r.log_beta,
   log_beta=r.log_beta-(b['e[-]'] or 0)*anchor},r.phase=='aqueous')
  p.charge_protons[id]=b[p.proton] or 0
 end end
 p.pKw=-db.get('OH-').log_beta
 if mode=='on' then
  p.rank_by_total={reduced=true,oxidized=true}
  p.balance_differences={reduced='manganese_capacity',oxidized='oxygen_capacity'};p.balance_difference_window=.1
  p.redox_couples={
   {ox=db.resolve('MnO4-'),red=db.resolve('Mn^2+'),protons=8,electrons=5,E0=reference},
   {ox=db.resolve('O2(aq)'),red=db.resolve('H2O2(aq)'),protons=2,electrons=2,
    E0=reference+p.slope_V*(meta.peroxide_reduction_logK/2-anchor)},
   {ox=db.resolve('Mn^3+'),red=db.resolve('Mn^2+'),electrons=1,
    E0=reference+p.slope_V*(-db.get('Mn^3+').log_beta-anchor)}}
 end
 -- Simple masters first, so seed fitting is not governed by trace hydrolysis.
 local order={[p.proton]=1,[p.hydroxide]=2,[db.resolve('Mn^2+')]=3,[db.resolve('MnO4-')]=6,
  [db.resolve('H2O2(aq)')]=4,[db.resolve('O2(aq)')]=5}
 table.sort(p.aqueous,function(a,b) local x,y=order[a.id] or 100,order[b.id] or 100;return x<y or (x==y and a.id<b.id) end)
 return p
end
return M
