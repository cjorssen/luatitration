-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Common ideal reaction representation. Source catalogues are never blended.
-- This module builds equations; it does not calculate an equilibrium.
local util=require('luatitration-util')
local acidbase=require('luatitration-acidbase')
local legacy=require('luatitration-legacy')
local molal=require('luatitration-molal')
local redox=require('luatitration-redox')
local network=require('luatitration-network')
local M={}

function M.is_molal(db)
 return db.metadata().activity_convention=='native-phreeqc-molality'
end

local function ionic_redox(db,request)
 local raw=util.copy(request);raw.model='redox-couples'
 raw.phases=nil;raw.exclude_species=nil;raw.only_species=nil
 raw.phase_search=nil;raw.phase_search_limit=nil;raw.solver_continuation=nil
 local source=redox.profile(db,raw)
 local p={id='unified-ionic-redox-v1',redox='on',activity_model='ideal',
  temperature_K=298.15,water_activity=1,concentration_scale='mol/L',
  components={'charge','iron','cerium','reduced','oxidized'},master_charges={1,0,0,0,0},
  aqueous={},solids={},assignment={},masters={},proton=source.proton,hydroxide=source.hydroxide,
  redox_couples=source.pairs,reference_potential_V=source.reference_potential_V,
  potential_reference=source.potential_reference,slope_V=source.slope_V,
  exchange_logK=source.exchange_logK,redundant_balances=true,seed_from_species=true,
  balance_differences={reduced='cerium'},
  limitations={'Restricted ionic Fe/Ce reaction network; no hydrolysis, complexes, solids or water redox.',
   'Potential is relative to Fe(III)/Fe(II), plus the explicit reference offset.'}}
 for _,id in ipairs(util.keys(source.spectators)) do
  p.components[#p.components+1]=id;p.master_charges[#p.master_charges+1]=source.spectators[id]
 end
 local function add(name,coefficients,beta)
  network.append(db,p,name,coefficients,{log_beta=beta or 0},true)
 end
 add('H+',{});add('OH-',{},-source.pKw)
 for _,id in ipairs(util.keys(source.spectators)) do add(id,{[id]=1}) end
 -- Keeping both redox inventories exposes exact endpoint zeros. Their one
 -- redundant balance is removed only after zero-inventory species filtering.
 add('Fe^2+',{iron=1,reduced=1});add('Fe^3+',{iron=1,oxidized=1})
 add('Ce^3+',{cerium=1,reduced=1});add('Ce^4+',{cerium=1,oxidized=1},-source.exchange_logK)
 return p
end

function M.profile(db,request)
 if db.metadata().controlled_network then
  return require('luatitration-controlled').profile(db,request)
 end
 if db.metadata().id==require('luatitration-peroxide').catalogue then
  return require('luatitration-peroxide').profile(db,request)
 end
 if db.metadata().id==require('luatitration-iron-chromium').catalogue then
  return require('luatitration-iron-chromium').profile(db,request)
 end
 if db.metadata().id==require('luatitration-ascorbate').catalogue then
  return require('luatitration-ascorbate').profile(db,request)
 end
 if db.metadata().id==require('luatitration-iodometry').catalogue then
  return require('luatitration-iodometry').profile(db,request)
 end
 if request.redox=='on' then
  assert(not M.is_molal(db),'Redox is not reviewed for this source closure')
  return ionic_redox(db,request)
 end
 assert(request.reference_potential_V==nil,'Reference potential requires redox=on')
 if M.is_molal(db) then
  local constants=request.constants or {}
  util.fields(constants,{pKa=true},'native-source constant overrides')
  assert(not constants.pKa or next(constants.pKa)==nil,'Native-source constant overrides are not implemented')
  local p=molal.profile(db);p.id='unified/'..p.id
  p.limitations=util.copy(db.metadata().review_limitations or {})
  return p
 end
 db.require_calculation()
 local ab=acidbase.profile(db,request.constants)
 local p=legacy.profile(db)
 p.id='unified-legacy-v1';p.concentration_scale='mol/L';p.water_activity=1
 p.constants=ab.constants;p.pKw=ab.pKw;p.family_limits={};p.family_masters={}
 -- A molecular family's least protonated state is its conserved master.
 for _,family in ipairs(ab.families) do
  local id=family.states[#family.states].id
  p.family_masters[family.name]=id
  if not p.masters[id] then
   local r=db.get(id);p.components[#p.components+1]=id
   p.master_charges[#p.master_charges+1]=r.charge;p.masters[id]=r
  end
  if family.maximum_total_mol_L then p.family_limits[id]=family.maximum_total_mol_L end
 end
 local rows={}
 for _,kind in ipairs({'aqueous','solids'}) do
  for _,r in ipairs(p[kind]) do
   r.a={db.get(r.id).charge}
   for i=2,#p.components do r.a[i]=r.formation.pools[p.components[i]] or 0 end
   rows[r.id]=r
  end
 end
 for _,family in ipairs(ab.families) do
  local master=p.family_masters[family.name]
  for j,state in ipairs(family.states) do
   local beta,water=0,0
   for k=j,#family.pKas do
    beta=beta+family.pKas[k];water=water+p.constants[family.name].water_coefficients[k]
   end
   local r=db.get(state.id)
   rows[r.id]=network.equation(db,p,r.id,{[master]=1},{log_beta=beta,
    source_log_beta=r.log_beta,reviewed_correction=r.reviewed_correction,
    formation={pools={[master]=1},protons=#family.pKas-j+1,water=water}})
  end
 end
 rows[p.hydroxide].log_beta=-ab.pKw
 p.aqueous={};p.solids={};p.assignment={}
 for _,id in ipairs(util.keys(rows)) do
  local row=rows[id];local dest=row.phase=='solid' and p.solids or p.aqueous
  dest[#dest+1]=row;p.assignment[id]=row
 end
 p.limitations={'Reviewed legacy proton-transfer and metal reactions; no automatic mineralization or source blending.',
  'Unreviewed metal/ligand combinations are errors, even if individual species are known.',
  'Benzoate analytical total is limited to 0.001 mol/L per supplied liquid and mixture; no organic solubility model.',
  'Legacy AgOH(s) retains its source identity.'}
 return p
end

function M.validate_mixture(db,p,initial,rate)
 if p.network_compiler=='controlled-source-v1' then
  require('luatitration-controlled').validate_mixture(p,initial,rate);return
 end
 if p.id=='unified-ionic-redox-v1' then
  local present=false
  for i,name in ipairs(p.components) do
   if name=='iron' or name=='cerium' then present=present or initial[i]>0 or rate[i]>0 end
  end
  assert(present,'No reviewed redox couple was introduced')
 end
 if p.id=='peroxide-permanganate-ideal-molal-v1' and p.redox=='off' then
  for i,name in ipairs(p.components) do if name=='Mn4' then
   assert(initial[i]==0 and rate[i]==0,
    'Manganese(IV) solids require redox=on; no aqueous Mn(IV) dissolution species in this source')
  end end
 end
 if p.id=='iodometry-ideal-molar-v1' or p.id=='ascorbate-iodine-ideal-molar-v1' then return end
 if M.is_molal(db) or p.redox=='on' then return end
 local present={}
 for i=2,#p.components do if initial[i]>0 or rate[i]>0 then present[p.components[i]]=true end end
 local allowed={
  ['Ag+']={'Na+','K+','NO3-','Cl-','Br-','I-','CH3COO-','NH3(aq)','Ag+','Cu^2+'},
  ['Cu^2+']={'Na+','K+','NO3-','NH3(aq)','Ag+','Cu^2+'},
 }
 for metal,names in pairs(allowed) do if present[db.resolve(metal)] then
  local set={};for _,name in ipairs(names) do set[db.resolve(name)]=true end
  for id in pairs(present) do
   assert(set[id],'Unreviewed metal/ligand combination: '..metal..' with '..db.label(id)..'; missing cross-reaction review')
  end
 end end
end

function M.validate_liquid(p,totals,label)
 for i=2,#p.components do
  local maximum=(p.family_limits or {})[p.components[i]]
  assert(not maximum or totals[i]<=maximum*(1+1e-12),
   label..': analytical concentration exceeds the reviewed aqueous domain for '..p.components[i])
 end
end
function M.validate_state(p,state)
 if p.analytical_domain then require('luatitration-controlled').validate_state(p,state) end
 if p.ascorbate_species then
  local present=false
  for _,id in ipairs(p.ascorbate_species) do present=present or (state.concentrations[id] or 0)>0 end
  local pH=-math.log(state.concentrations[p.proton],10)
  assert(pH>=2 and pH<=(present and 5 or 8),
   'Ascorbate approximation requires pH 2 to 5 with vitamin-C species; other stocks require pH 2 to 8')
 end
 if p.qualified_pH then
  local pH=-math.log(state.concentrations[p.proton],10)
  assert(pH>=p.qualified_pH[1] and pH<=p.qualified_pH[2],
   'Iodometry ionic approximation requires pH 6 to 8 in every stock and equilibrium')
 end
end
return M
