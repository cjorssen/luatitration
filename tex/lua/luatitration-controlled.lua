-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Compile source-declared analytical networks, without recipe or catalogue gates.
local util=require('luatitration-util')
local network=require('luatitration-network')
local M={}
function M.profile(db,request)
 local meta=db.metadata();local contract=assert(meta.controlled_network,'Missing analytical reaction contract')
 assert(contract.schema==1 and meta.temperature_K==298.15,'Unsupported analytical reaction contract')
 assert(not contract.required_phases or request.phases==contract.required_phases,
  'This publication source requires phases='..tostring(contract.required_phases))
 local mode=request.redox or 'off';assert(mode=='on' or mode=='off','Redox must be off or on')
 local constants=request.constants or {};util.fields(constants,{pKa=true,parameters=true},'analytical source constants')
 assert(not constants.pKa or next(constants.pKa)==nil,'Analytical source constant overrides are not implemented')
 local parameters=constants.parameters or {};local definitions=contract.parameters or {}
 for name,value in pairs(parameters) do
  local d=assert(definitions[name],'Unknown source reaction parameter: '..name)
  assert(type(value)=='number' and value==value and value>=d.min and value<=d.max,
   'Source reaction parameter outside its allowed range: '..name)
 end
 for name,d in pairs(definitions) do
  assert(parameters[name]~=nil or (d.redox_only and mode=='off'),
   'Supply the source reaction parameter '..name..'; no reviewed default is available')
 end
 local function value(base,coefficients)
  for name,n in pairs(coefficients or {}) do base=base+n*assert(parameters[name],'Missing reaction parameter: '..name) end
  return base
 end
 assert(mode=='on' or request.reference_potential_V==nil,'Reference potential requires redox=on')
 local ref=request.reference_potential_V or 0
 assert(type(ref)=='number' and ref==ref and math.abs(ref)<=5,'Reference potential must be between -5 and 5 V')
 local selected=assert(contract[mode],'Redox mode '..mode..' is not supported by this source contract')
 local p={id=contract.profile,redox=mode,
  activity_model='ideal',temperature_K=298.15,concentration_scale='mol/L',water_activity=1,
  components=util.copy(selected.components),master_charges={},aqueous={},solids={},assignment={},masters={},
  charge_protons={},seed_from_species=true,redundant_balances=true,
  proton=db.resolve('H+'),hydroxide=db.resolve('OH-'),network_compiler='controlled-source-v1',
  limitations=util.copy(meta.review_limitations),analytical_domain=util.copy(contract.domain),
  reference_potential_V=ref,potential_reference=contract.potential_reference,
  slope_V=8.31446261815324*298.15*math.log(10)/96485.33212}
 if next(parameters) then
  p.source_parameters=util.copy(parameters)
  for _,name in ipairs(util.keys(parameters)) do
   p.limitations[#p.limitations+1]='User-supplied reaction parameter '..name..' = '..string.format('%.12g',parameters[name])..'; numerical scenario, not a certified default.'
  end
 end
 local definitions={};for _,id in ipairs(meta.reference_only_species or {}) do definitions[id]=true end
 for i=1,#p.components do p.master_charges[i]=i==1 and 1 or 0 end
 for _,id in ipairs(db.ids()) do
  local r=selected.rows[id]
  assert(r or definitions[id],'Unclassified analytical source record: '..id)
  if r then
   assert(not definitions[id],'Reaction species also declared reference-only: '..id)
   local source=db.get(id)
   network.append(db,p,id,r.coefficients,{log_beta=value(r.log_beta,r.parameters),
    source_log_beta=source.original_log_beta or source.log_beta,
    source_reference=source.source_reference,reviewed_correction=source.reviewed_correction},false)
   assert(type(r.protons)=='number' and r.protons==r.protons and math.abs(r.protons)<math.huge,
    'Invalid analytical proton coefficient: '..id)
   p.charge_protons[id]=r.protons
  end
 end
 for id in pairs(selected.rows) do assert(p.assignment[id],'Missing analytical source species: '..id) end
 local order={}
 for i,id in ipairs(contract.seed_order or {}) do assert(p.assignment[id],'Unresolved analytical seed reference');order[id]=i end
 table.sort(p.aqueous,function(a,b)
  local x,y=order[a.id] or math.huge,order[b.id] or math.huge
  return x<y or (x==y and a.id<b.id)
 end)
 p.phase_seed_fallback=true
 p.stop_on_strict_certificate=true
 if mode=='on' then
  p.rank_by_total={reduced=true,oxidized=true}
  p.balance_differences=util.copy(selected.balance_differences)
  p.balance_difference_window=.1
  p.redox_couples={}
  for _,pair in ipairs(contract.couples) do
   assert(p.assignment[pair.ox] and p.assignment[pair.red],'Unresolved analytical redox couple')
   local copy=util.copy(pair);copy.E0=ref+p.slope_V*value(copy.relative_logK,copy.parameters);copy.relative_logK=nil;copy.parameters=nil
   p.redox_couples[#p.redox_couples+1]=copy
  end
 end
 return p
end
function M.validate_mixture(p,initial,rate)
 if not p.analytical_domain then return end
 local a,b={},{}
 for i,k in ipairs(p.components) do a[k]=initial[i];b[k]=rate[i] end
 if p.analytical_domain.kind=='molecular-acids' then
  -- Check conserved inventories before exclusions or precipitation can hide a metal.
  assert(((a.aspirin or 0)==0 and (b.aspirin or 0)==0) or
   ((a.nickel_II or 0)==0 and (b.nickel_II or 0)==0),
   'Aspirin/nickel cross-complexes are not reviewed')
  return
 end
 if p.redox~='on' then return end
 if p.analytical_domain.kind=='copper-iodometry' then
  if a.copper>0 and (a.sulfur_units>0 or b.sulfur_units>0) then
   assert(a.iodine>2*a.copper,'Copper iodometry requires excess iodide before thiosulfate')
  end
  return
 end
 if p.analytical_domain.kind~='acidic-iodometry' then return end
 if a.chlorine>0 and a.oxidized>0 and (a.sulfur_units>0 or b.sulfur_units>0) then
  assert(a.iodine>a.oxidized,'Iodometric chlorine assay requires excess iodide before thiosulfate')
 end
end
function M.validate_state(p,state)
 local d=p.analytical_domain;if not d then return end
 local c=state.concentrations
 local function sum(ids) local n=0;for _,id in ipairs(ids) do n=n+(c[id] or 0) end;return n end
 if d.kind=='iodine-final' then
  if sum(d.iodine_species)>0 and (sum(d.iodine_zero_species)>0 or sum(d.thiosulfate_species)>0) then
   local pH=-math.log(c[p.proton],10)
   assert(pH>=d.pH_min and pH<=d.pH_max,'Final iodine assay requires pH 1 to 2.5')
  end
  return
 end
 if d.kind=='winkler-final' then
  if sum(d.iodine_zero_species)>0 or sum(d.thiosulfate_species)>0 then
   local pH=-math.log(c[p.proton],10)
   -- Thiosulfate-only reagent stocks are checked separately from an assay.
   local iodine=0
   for _,r in ipairs(p.aqueous) do
    for i,name in ipairs(p.components) do
     if name=='iodine' or name=='iodide' or name=='iodine_zero' then
      iodine=iodine+r.a[i]*(c[r.id] or 0)
     end
    end
   end
   assert(iodine==0 or (pH>=d.pH_min and pH<=d.pH_max),
    'Final Winkler iodine titration requires pH 1 to 2.5')
  end
  return
 end
 if d.kind=='thiol-iodometry' then
  local pH=-math.log(c[p.proton],10)
  assert(sum(d.iodine_zero_species)==0 or pH<=d.pH_max,
   'Iodine hydrolysis above pH 8 is outside the analytical source')
  return
 end
 if d.kind=='molecular-acids' then
  local aspirin=sum(d.aspirin_species)
  assert(aspirin<=d.aspirin_max_mol_L*(1+1e-9),'Aqueous aspirin exceeds 0.001 mol/L analytical total')
  assert(aspirin==0 or sum(d.nickel_species)==0,'Aspirin/nickel cross-complexes are not reviewed')
  return
 end
 assert(d.kind=='acidic-iodometry' or d.kind=='copper-iodometry','Unsupported analytical validity domain')
 local pH=-math.log(c[p.proton],10)
 assert(sum(d.iodine_zero_species)==0 or pH<=8,'Iodine hydrolysis above pH 8 is outside the analytical source')
 if d.kind=='copper-iodometry' then
  if sum(d.iodine_species)>0 and (sum(d.copper_species)>0 or sum(d.sulfur_species)>0) then
   assert(pH>=d.pH_min and pH<=d.pH_max,'Copper iodometry requires pH 3 to 4 in the analytical mixture')
  end
  return
 end
 if sum(d.sulfur_species)>0 and sum(d.halogen_species)>0 then
  assert(pH>=d.pH_min and pH<=d.pH_max,'Acidic iodometry requires pH 3 to 4 in sulfur/halogen mixtures')
  if p.redox=='on' then assert(sum(d.free_chlorine_species)<=d.free_chlorine_max_mol_L,
   'Residual free chlorine exceeds the iodometric domain; use excess iodide before thiosulfate') end
 end
end
return M
