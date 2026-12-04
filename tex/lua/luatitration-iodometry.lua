-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Restricted analytical iodometry network, compiled into the common ideal engine.
-- Sulfur is an intact S2O3 unit; oxygen/water are thermodynamic references only.
local util=require('luatitration-util')
local network=require('luatitration-network')
local M={catalogue='dozzzaqueux-iodometry-25C'}

function M.profile(db,request)
 local meta=db.metadata();assert(meta.id==M.catalogue,'Iodometry source mismatch')
 local mode=request.redox or 'off'
 assert(mode=='off' or mode=='on','Redox must be off or on')
 local constants=request.constants or {}
 util.fields(constants,{pKa=true},'iodometry constants')
 assert(not constants.pKa or next(constants.pKa)==nil,'Iodometry constant overrides are not implemented')
 assert(mode=='on' or request.reference_potential_V==nil,'Reference potential requires redox=on')
 local reference=request.reference_potential_V or 0
 assert(type(reference)=='number' and reference==reference and math.abs(reference)<=5,
  'Reference potential must be between -5 and 5 V')
 local p={id='iodometry-ideal-molar-v1',redox=mode,activity_model='ideal',temperature_K=298.15,
  concentration_scale='mol/L',water_activity=1,aqueous={},solids={},assignment={},masters={},
  components=mode=='on' and {'charge','iodine','sulfur_units','reduced','oxidized'} or
   {'charge','iodide','iodine_zero','thiosulfate','tetrathionate'},
  master_charges={1,0,0,0,0},redundant_balances=true,seed_from_species=true,
  proton=db.resolve('H+'),hydroxide=db.resolve('OH-'),
  limitations=util.copy(meta.review_limitations),qualified_pH={6,8},
  potential_reference='relative to I3-/I- standard potential, plus explicit reference offset',
  reference_potential_V=reference,slope_V=8.31446261815324*298.15*math.log(10)/96485.33212}
 local function row(name) return db.get(name) end
 local tri,iod,thio,tetra=row('I3-'),row('I-'),row('S2O3^2-'),row('S4O6^2-')
 local net={}
 for _,v in ipairs({{iod,3},{tetra,1},{tri,-1},{thio,-2}}) do util.add(net,v[1].basis,v[2]) end
 for _,v in pairs(net) do assert(math.abs(v)<1e-10,'Unreviewed iodometry exchange reaction') end
 local exchange=3*iod.log_beta+tetra.log_beta-tri.log_beta-2*thio.log_beta
 p.exchange_logK=exchange;p.association_logK=meta.association_logK
 p.pKw=-row('OH-').log_beta
 for _,name in ipairs({'Na+','K+','Cl-','NO3-'}) do
  local r=row(name);p.components[#p.components+1]=r.id;p.master_charges[#p.master_charges+1]=r.charge
 end
 local function add(name,on,off,beta)
  local r=row(name);local coeff=mode=='on' and on or off
  network.append(db,p,r.id,coeff,{log_beta=beta or 0,source_reference=r.source_reference},r.phase=='aqueous')
 end
 add('H+',{},{});add('OH-',{},{},-p.pKw)
 for _,name in ipairs({'Na+','K+','Cl-','NO3-'}) do local id=db.resolve(name);add(name,{[id]=1},{[id]=1}) end
 -- Both nonnegative electron inventories expose pure endpoints before rank
 -- reduction. Reduced + oxidized = iodine + sulfur_units is redundant.
 add('I-',{iodine=1,reduced=1},{iodide=1})
 local iodine_beta=mode=='on' and -exchange-p.association_logK or 0
 add('I2(aq)',{iodine=2,oxidized=2},{iodine_zero=1},iodine_beta)
 add('I3-',{iodine=3,reduced=1,oxidized=2},{iodide=1,iodine_zero=1},iodine_beta+p.association_logK)
 add('S2O3^2-',{sulfur_units=1,reduced=1},{thiosulfate=1})
 add('S4O6^2-',{sulfur_units=2,oxidized=2},{tetrathionate=1})
 add('I2(s)',{iodine=2,oxidized=2},{iodine_zero=1},
  iodine_beta+row('I2(s)').log_beta-row('I2(aq)').log_beta)
 if mode=='on' then
  p.balance_differences={reduced='iodine'}
  p.redox_couples={
   {ox=tri.id,red=iod.id,red_coefficient=3,electrons=2,E0=reference},
   {ox=db.resolve('I2(aq)'),red=iod.id,red_coefficient=2,electrons=2,
    E0=reference+p.slope_V*p.association_logK/2},
   {ox=tetra.id,red=thio.id,red_coefficient=2,electrons=2,E0=reference-p.slope_V*exchange/2}}
 end
 p.limitations[#p.limitations+1]='Restricted I-/I2(aq)/I3- and S2O3^2-/S4O6^2- network; iodine solid retained.'
 p.limitations[#p.limitations+1]='Qualified ionic approximation requires pH 6 to 8 in stocks and equilibria; no sulfur protonation, disproportionation, iodate, gases, starch or electrode kinetics.'
 return p
end
return M
