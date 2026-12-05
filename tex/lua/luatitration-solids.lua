-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Shared ideal-solid workflow: reviewed legacy chemistry or explicit molal adapter.
local util=require('luatitration-util')
local preparation=require('luatitration-preparation')
local equilibrium=require('luatitration-equilibrium')
local molal=require('luatitration-molal')
local legacy=require('luatitration-legacy')
local chemistry=require('luatitration-chemistry')
local M={}
local function seal(s) local c=util.copy(s);c.fingerprint=nil;return 'solids-v1:'..util.sha256(util.canonical(c)) end
local function verify(db,s)
 assert(s.stage=='inspected' and s.fingerprint==seal(s),'Solid snapshot was modified or is not inspected')
 assert(s.database.content_sha256==db.metadata().content_sha256,'Snapshot/catalogue mismatch')
end
local function vector(p) local t={};for i=1,#p.components do t[i]=0 end;return t end
local function add_material(p,target,id,n)
 if p.network_compiler=='upstream-atomic-v1' and n==0 then return end
 local row=assert(p.assignment[id],'Unsupported complex-solid preparation species: '..id)
 for i=2,#target do target[i]=target[i]+row.a[i]*n;assert(target[i]==target[i] and math.abs(target[i])<math.huge,'Accumulated inventory overflow') end
end
local function liquid(p,solution)
 local t=vector(p)
 for _,part in ipairs(solution.recipes) do
  for id,n in pairs(part.recipe.composition) do add_material(p,t,id,n*part.concentration_mol_L) end
 end
 return t
end
function M.inspect(db,request)
 local upstream=request.model=='dozzzaqueux'
 local unified=request.model=='equilibrium' or upstream
 local is_molal=request.model=='molal-solid' or (unified and chemistry.is_molal(db))
 local source_model=is_molal and 'molal-solid' or request.model
 if not upstream and unified and (db.metadata().calculation_profiles or {}).equilibrium then source_model='equilibrium' end
 db.require_calculation(source_model)
 util.fields(request,{model=true,redox=true,temperature_K=true,beaker=true,burette=true,stocks=true,
  phase_search=true,phase_search_limit=true,solver_continuation=true,volume_max_L=true,exclude_species=true,only_species=true,constants=true,activity_model=true,solvent_kg_L=is_molal or nil,phases=unified or nil,reference_potential_V=unified or nil},'equilibrium request')
 assert(unified or is_molal or request.model=='complex-solid','Use model=complex-solid for the reviewed metal profile')
 assert(request.redox==nil or request.redox=='off' or (unified and request.redox=='on'),'Redox on is not implemented')
 if request.constants and not unified then
  util.fields(request.constants,{pKa=true},'solid constant overrides')
  assert(not request.constants.pKa or next(request.constants.pKa)==nil,'Solid-profile constant overrides are not implemented')
 end
 assert(request.activity_model==nil or request.activity_model=='ideal','Nonideal solids are not qualified')
 local raw=util.copy(request);raw.activity_model=nil;raw.model='element-equilibrium';raw.redox=nil;raw.constants=nil;raw.only_species=nil;raw.phases=nil;raw.reference_potential_V=nil
 raw.phase_search=nil;raw.phase_search_limit=nil;raw.solver_continuation=nil
 local transfer=raw.beaker.transfer;raw.beaker.transfer=nil
 if transfer then
  assert(unified,'Preparation transfers require the ideal equilibrium model')
  require('luatitration-protocol').verify(db,transfer)
  assert((transfer.reaction_contract and transfer.reaction_contract.redox or 'off')==(request.redox or 'off'),
   'Preparation redox mode mismatch; keep the same redox setting across steps')
  local water={kind='water',volume_L=transfer.volume_L}
  if is_molal and transfer.volume_L>0 then water.solvent_kg_L=transfer.solvent_mass_kg/transfer.volume_L end
  if transfer.volume_L>0 then table.insert(raw.beaker.additions,1,water) end
 end
 local prepared,solvent
 if is_molal then prepared,solvent=molal.prepare(db,raw) else prepared=preparation.normalize(db,raw) end
 prepared.model=request.model
 if upstream and transfer then prepared.beaker.transfer=util.copy(transfer) end
 local p=upstream and require('luatitration-upstream').profile(db,request,prepared) or unified and chemistry.profile(db,request) or is_molal and molal.profile(db) or legacy.profile(db);
 p.phases=request.phases or 'aqueous-solid'
 local search=request.phase_search or 'auto'
 assert(search=='auto' or search=='active-set' or search=='enumerate','Unknown phase search method')
 local limit=request.phase_search_limit or 4096
 util.number(limit,'Phase search limit',true)
 assert(limit%1==0 and limit>=1,'Phase search limit must be a positive integer')
 -- Explicit numerical overrides are sealed with the inspected problem and
 -- apply to stock checks. Absent overrides preserve inventory fingerprints.
 if request.phase_search then p.phase_search=search end
 if request.phase_search_limit then p.phase_search_limit=limit end
 local continuation=request.solver_continuation or 'auto'
 assert(continuation=='auto' or continuation=='off','Solver continuation must be auto or off')
 if request.solver_continuation then p.solver_continuation=continuation end
 if transfer then
  require('luatitration-protocol').check_receiver(db,transfer,p)
  prepared.beaker.transfer=util.copy(transfer)
  -- Solvent H/O is not an analytical pool. Do not expose the volume carrier's
  -- empty elemental tally as if it described the transferred material.
  if upstream then
   util.add(prepared.beaker.solute_atoms_mol,transfer.atomic_material.solute_atoms_mol,1)
  else
   prepared.beaker.solute_atoms_mol=nil
   prepared.solute_accounting='reviewed reaction pools; no elemental tally for transferred material'
  end
  for id,n in pairs(transfer.solids_mol) do
   if n>0 then prepared.beaker.initial_solids[id]=(prepared.beaker.initial_solids[id] or 0)+n end
  end
 end
 assert(p.phases=='aqueous-solid' or p.phases=='aqueous','Phases must be aqueous-solid or aqueous')
 assert(p.phases~='aqueous' or next(prepared.beaker.initial_solids)==nil,'An introduced solid requires phases=aqueous-solid')
 local initial=vector(p);local rate=liquid(p,prepared.burette);local liquids={util.copy(rate)}
 if transfer then initial=upstream and require('luatitration-upstream').transfer_amounts(p,transfer) or util.copy(transfer.amounts_mol) end
 for _,entry in ipairs(prepared.beaker.additions) do
  if entry.kind=='solute' then add_material(p,initial,entry.species,entry.amount_mol)
  elseif entry.kind=='solution' then
   local t=liquid(p,entry.solution);liquids[#liquids+1]=t
   for i=2,#t do initial[i]=initial[i]+t[i]*entry.volume_L;assert(initial[i]==initial[i] and math.abs(initial[i])<math.huge,'Mixed inventory overflow') end
  end
 end
 local copper
 if not is_molal and not unified then for i,id in ipairs(p.components) do if id==db.resolve('Cu^2+') then copper=i end end end
 if copper and (initial[copper]>0 or rate[copper]>0) then
  local unsupported={}
  for _,name in ipairs({'Cl-','Br-','I-','CH3COO-'}) do unsupported[db.resolve(name)]=true end
  for i,id in ipairs(p.components) do
   assert(not unsupported[id] or (initial[i]==0 and rate[i]==0),
    'Copper(II) requires nitrate/hydroxide/ammonia chemistry; unreviewed ligand: '..id)
  end
 end
 if unified then
  p.equilibrium_method='ideal matrix with convex KKT checks'
  if not upstream then chemistry.validate_mixture(db,p,initial,rate) end
  if not is_molal then for k,t in ipairs(liquids) do chemistry.validate_liquid(p,t,k==1 and 'Burette' or 'Prepared aliquot') end end
 end
 local candidates,omitted,inventory=require('luatitration-network').select(db,p,prepared,initial,rate,request)
 local meta=db.metadata()
 local s={stage='inspected',profile=p,preparation=prepared,initial_mol=initial,burette_mol_L=rate,
  solvent=solvent,liquids=liquids,candidates=candidates,excluded_species=omitted,inventory=inventory,
  database={id=meta.id,content_sha256=meta.content_sha256},
  limitations={'Reviewed silver(I) chemistry and copper(II) nitrate/hydroxide/ammonia only; no redox or gases.',
   'Ideal concentration activities, additive volumes and unit water activity.',
   'Legacy AgOH(s) is retained as named; no substitution by an unprovided Ag2O phase.'}}
 if upstream then
  prepared.beaker.atomic_water_reference_mol=prepared.beaker.volume_L*1000/18
  if transfer then
   prepared.beaker.atomic_water_reference_mol=transfer.atomic_material.water_reference_mol+
    (prepared.beaker.volume_L-transfer.volume_L)*1000/18
  end
  s.atomic_liquids={util.copy(prepared.burette.atoms_mol_L)}
  for _,entry in ipairs(prepared.beaker.additions) do if entry.kind=='solution' then
   s.atomic_liquids[#s.atomic_liquids+1]=util.copy(entry.solution.atoms_mol_L)
  end end
 end
 if is_molal then
  s.limitations={meta.id==molal.catalogue and 'Reviewed MINTEQ silver(I)/chloride closure only; fixed redox pools.' or 'Reviewed MINTEQ closure '..meta.id..'; fixed redox pools.',
   'Ideal molal activities and unit water activity; native activity parameters are not used.',
   'Explicit fixed solvent masses and additive volumes; no reaction-water mass change.',
   meta.id==molal.catalogue and 'Ag2O, Cerargyrite and Halite retain their source identities; no legacy constants.' or 'Named phases retain source identities and formula units; no legacy constants.'}
  for _,note in ipairs(meta.review_limitations or {}) do s.limitations[#s.limitations+1]=note end
  for k,t in ipairs(s.liquids) do for i=2,#t do t[i]=t[i]/solvent.liquid_kg_L[k] end end
 end
 if unified then
  s.limitations=util.copy(p.limitations or {})
  s.limitations[#s.limitations+1]=is_molal and 'Ideal molal activities with explicit fixed solvent masses; no reaction-water mass change.' or 'Ideal molar activities and additive volumes; unit water activity.'
  s.limitations[#s.limitations+1]='Phase policy: '..p.phases..'; selection constrains equilibrium.'
 end
 s.fingerprint=seal(s);return s
end
local function check_liquids(s,progress)
 util.progress(progress,{stage="stocks",completed=0,total=#s.liquids})
 for k,t in ipairs(s.liquids) do
  util.progress(progress,{stage="stocks",completed=k-1,total=#s.liquids})
  local solved=equilibrium.solve(s.profile,t,progress)
  chemistry.validate_state(s.profile,solved)
  if s.atomic_liquids then require('luatitration-upstream').certify_water(s.profile,solved,s.atomic_liquids[k]) end
  for _,r in ipairs(s.profile.solids) do
   local cap=math.huge;for i=2,#t do if r.a[i]>0 and not (s.profile.signed_components or {})[s.profile.components[i]] then cap=math.min(cap,t[i]/r.a[i]) end end
   assert((solved.solid_concentrations[r.id] or 0)<=2e-10*cap,
    (k==1 and 'Burette' or 'Prepared aliquot')..' is not homogeneous in the retained model: '..r.id)
  end
 end
end
function M.check(db,s,progress) verify(db,s);check_liquids(s,progress);return {ok=true,scope=s.profile.id,redox=s.profile.redox,fingerprint=s.fingerprint} end
-- A separate equilibrium reference for one litre of the homogeneous titrant.
-- Reporting only: never changes the inspected problem or its curve.
function M.burette_point(db,s)
 verify(db,s)
 local state=equilibrium.solve(s.profile,s.liquids[1])
 chemistry.validate_state(s.profile,state)
 if s.atomic_liquids then require('luatitration-upstream').certify_water(s.profile,state,s.atomic_liquids[1]) end
 for _,r in ipairs(s.profile.solids) do
  local cap=math.huge
  for i=2,#s.liquids[1] do if r.a[i]>0 and not (s.profile.signed_components or {})[s.profile.components[i]] then cap=math.min(cap,s.liquids[1][i]/r.a[i]) end end
  assert((state.solid_concentrations[r.id] or 0)<=2e-10*cap,'Burette is not homogeneous in the retained model: '..r.id)
 end
 local factor=s.solvent and s.solvent.burette_kg_L or 1
 local c={};for id,n in pairs(state.concentrations) do c[id]=n*factor end
 return {volume_L=1,concentrations_mol_L=c,solid_amounts_mol={}}
end
local function solve(s,v,progress,session)
 local at=preparation.at(s.preparation,v);local t=vector(s.profile);local amounts={}
 local denominator=s.solvent and (s.solvent.initial_kg+v*s.solvent.burette_kg_L) or at.volume_L
 util.number(denominator,'Equilibrium solvent scale',true)
 for i=2,#t do amounts[s.profile.components[i]]=s.initial_mol[i]+v*s.burette_mol_L[i];t[i]=amounts[s.profile.components[i]]/denominator end
 chemistry.validate_liquid(s.profile,t,'Equilibrium liquid')
 local state=session and session(t,progress) or equilibrium.solve(s.profile,t,progress)
 chemistry.validate_state(s.profile,state)
 if s.atomic_liquids then
  local atoms=util.copy(s.preparation.beaker.solute_atoms_mol)
  util.add(atoms,s.preparation.burette.atoms_mol_L,v)
  for id,n in pairs(atoms) do atoms[id]=n/at.volume_L end
  local water=(s.preparation.beaker.atomic_water_reference_mol+v*1000/18)/at.volume_L
  require('luatitration-upstream').certify_water(s.profile,state,atoms,water)
 end
 local solids,present={},{}
 for _,r in ipairs(s.profile.solids) do
  solids[r.id]=state.solid_concentrations[r.id]*denominator
  local cap=math.huge;for i=2,#t do if r.a[i]>0 and not (s.profile.signed_components or {})[s.profile.components[i]] then cap=math.min(cap,t[i]/r.a[i]) end end
  present[r.id]=state.solid_concentrations[r.id]>2e-10*cap
 end
 local concentrations=util.copy(state.concentrations)
 if s.solvent then
  for id,c in pairs(concentrations) do concentrations[id]=c*denominator/at.volume_L end
  state.diagnostics.charge_mol_kg=state.diagnostics.charge_mol_L;state.diagnostics.charge_mol_L=nil
  state.diagnostics.concentration_scale='mol/kg water'
 end
 local potential,undefined
 if s.profile.atomic_potential then
  potential,undefined=require('luatitration-upstream').potential(s.profile,state)
 elseif s.profile.redox_couples then
  local reduced,oxidized
  for i,name in ipairs(s.profile.components) do
   if name=='reduced' then reduced=t[i] elseif name=='oxidized' then oxidized=t[i] end
  end
  assert(reduced and oxidized,'Missing declared electron-inventory coordinates')
  if reduced==0 or oxidized==0 then undefined='pure redox endpoint: no finite common potential'
  else
   for _,pair in ipairs(s.profile.redox_couples) do
     -- Nernst uses the source activity scale, before molality-to-molarity
     -- conversion for plotting. They differ when solvent loading is not one.
     local ox,red=state.concentrations[pair.ox] or 0,state.concentrations[pair.red] or 0
    if ox>0 and red>0 then
     local E=pair.E0+s.profile.slope_V/(pair.electrons or 1)*
      (math.log(ox,10)-(pair.red_coefficient or 1)*math.log(red,10)+
       (pair.protons or 0)*math.log(state.concentrations[s.profile.proton],10))
     assert(not potential or math.abs(potential-E)<1e-9,'Common redox potential residual')
     potential=E
    end
   end
   assert(potential,'Missing finite redox potential')
  end
 end
 return {potential_V=potential,potential_undefined=undefined,solvent_mass_kg=s.solvent and denominator or nil,
  molalities_mol_kg=s.solvent and state.concentrations or nil,
  delivered_volume_L=v,volume_L=at.volume_L,pH=-math.log(state.concentrations[s.profile.proton],10),
  concentrations_mol_L=concentrations,solid_amounts_mol=solids,solid_present=present,
  component_amounts_mol=amounts,iterations=state.iterations,diagnostics=state.diagnostics}
end
function M.point(db,s,v) M.check(db,s);return solve(s,v) end
function M.calculate(db,s,options,progress)
 M.check(db,s,progress);options=util.copy(options or {})
 util.fields(options,{samples=true,pH_tolerance=true,max_points=true,quantity_tolerance=true,phase_volume_tolerance_L=true,sampling_resolution_L=true,potential_tolerance_V=(s.profile.redox_couples or s.profile.atomic_potential) and true or nil},'equilibrium sampling options')
 if options.sampling_resolution_L~=nil then util.number(options.sampling_resolution_L,'Sampling resolution') end
 local defaults={samples=41,pH_tolerance=0.002,max_points=10001,quantity_tolerance=0.002,phase_volume_tolerance_L=1e-8}
 if s.profile.redox_couples or s.profile.atomic_potential then defaults.potential_tolerance_V=.0002 end
 for k,v in pairs(defaults) do if options[k]==nil then options[k]=v end;util.number(options[k],k,true) end
 for _,k in ipairs({'samples','max_points'}) do assert(options[k]%1==0 and options[k]>=2,k..' must be an integer >= 2') end
 assert(options.samples<=options.max_points,'samples exceeds max points')
 local cache,count={},0;local vmax=s.preparation.volume_max_L
 -- Own the continuation state only for this curve; stocks, point queries,
 -- later builds and other sources cannot borrow it. Exact-zero faces reset it.
 local session=s.profile.solver_continuation~='off' and equilibrium.continuation(s.profile) or nil
 local unresolved={}
 local scales={};for _,r in ipairs(s.profile.solids) do
  local scale=math.huge
  for i=2,#r.a do if r.a[i]>0 and not (s.profile.signed_components or {})[s.profile.components[i]] then scale=math.min(scale,(s.initial_mol[i]+vmax*s.burette_mol_L[i])/r.a[i]) end end
  scales[r.id]=scale
 end
 local function point(v)
  if not cache[v] then assert(count<options.max_points,'Adaptive sampling exceeded max points');util.progress(progress,{stage="point",volume_L=v,points=count});cache[v]=solve(s,v,progress,session);count=count+1 end
  return cache[v]
 end
 local function refine(a,b,depth)
  local bad=false;local width=b.delivered_volume_L-a.delivered_volume_L
  for _,f in ipairs({0.25,0.5,0.75}) do
   local c=point(a.delivered_volume_L+f*width)
   if math.abs(c.pH-(1-f)*a.pH-f*b.pH)>options.pH_tolerance then bad=true end
   if c.potential_V and a.potential_V and b.potential_V and math.abs(c.potential_V-(1-f)*a.potential_V-f*b.potential_V)>options.potential_tolerance_V then bad=true end
   for id,scale in pairs(scales) do
    if math.abs(c.solid_amounts_mol[id]-(1-f)*a.solid_amounts_mol[id]-f*b.solid_amounts_mol[id])>options.quantity_tolerance*scale then bad=true end
    if width>options.phase_volume_tolerance_L and (a.solid_present[id]~=c.solid_present[id] or c.solid_present[id]~=b.solid_present[id]) then bad=true end
   end
   for _,field in ipairs({'concentrations_mol_L','molalities_mol_kg'}) do
    for id,value in pairs(c[field] or {}) do
     local av,bv=a[field][id],b[field][id]
     if math.abs(value-(1-f)*av-f*bv)>options.quantity_tolerance*math.max(value,av,bv,1e-14) then bad=true end
    end
   end
  end
  if bad and options.sampling_resolution_L and options.sampling_resolution_L>0 and width<=options.sampling_resolution_L then
   -- Every cached state has passed the full equilibrium certificate. Only
   -- interpolation is unresolved, with an explicit user-selected volume bound.
   unresolved[#unresolved+1]={lower_volume_L=a.delivered_volume_L,upper_volume_L=b.delivered_volume_L}
  elseif bad then
   assert(depth<40,'Adaptive refinement limit');local mid=point((a.delivered_volume_L+b.delivered_volume_L)/2)
   refine(a,mid,depth+1);refine(mid,b,depth+1)
  end
 end
 util.progress(progress,{stage='curve',completed=0,total=options.samples-1,points=count})
 for i=1,options.samples-1 do
  refine(point(vmax*(i-1)/(options.samples-1)),point(vmax*i/(options.samples-1)),0)
  util.progress(progress,{stage='curve',completed=i,total=options.samples-1,points=count})
 end
 local points,events={},{}
 for _,v in ipairs(util.keys(cache)) do
  local pt=cache[v];local previous=points[#points]
  if previous then for id,present in pairs(pt.solid_present) do
   if present~=previous.solid_present[id] then events[#events+1]={species=id,kind=present and 'appearance' or 'disappearance',
    lower_volume_L=previous.delivered_volume_L,upper_volume_L=v} end
  end end
  points[#points+1]=pt
 end
 local result={stage='calculated',inspection=util.copy(s),options=options,points=points,phase_events=events,
  sampling_guarantee='quarter/midpoint checks and detected phase-event brackets; not a continuum or event-completeness guarantee'}
 if options.sampling_resolution_L~=nil then
  result.unresolved_intervals=unresolved
  if #unresolved>0 then result.sampling_guarantee=result.sampling_guarantee..'; interpolation tolerances are not met inside the reported resolution intervals' end
 end
 result.fingerprint=seal(result);return result
end
function M.verify(db,s) verify(db,s);return true end
function M.verify_result(db,c)
 assert(c.stage=='calculated' and c.fingerprint==seal(c),'Calculation snapshot was modified')
 verify(db,c.inspection);return true
end
return M
