-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Physical preparation snapshots. No engine services or numerical solver here.
-- Conserved reaction pools, not equilibrium concentrations, cross step boundaries.
local util=require('luatitration-util')
local preparation=require('luatitration-preparation')
local M={}
local function seal(s)
 local c=util.copy(s);c.fingerprint=nil
 return 'protocol-v1:'..util.sha256(util.canonical(c))
end
function M.verify(db,s)
 assert(type(s)=='table' and s.fingerprint==seal(s),'Preparation snapshot was modified')
 assert(s.database.content_sha256==db.metadata().content_sha256 and s.database.id==db.metadata().id,
  'Preparation/catalogue mismatch; source blending is not supported')
 return true
end
local function finish(s) s.fingerprint=seal(s);return s end
local function scope(r)
 assert((r.model==nil or r.model=='equilibrium' or r.model=='dozzzaqueux') and (r.activity_model==nil or r.activity_model=='ideal'),
  'Physical protocols require the ideal equilibrium model')
 assert(r.redox==nil or r.redox=='off' or r.redox=='on','Redox must be off or on')
end
-- Source-bound conservation semantics, independent of activity constants,
-- potential offsets, numerical controls and deliberately retained species.
-- Capture the full assignment before selection so a filtered preparation can
-- subsequently re-equilibrate with all allowed phases.
function M.conservation_contract(p)
 if p.network_compiler=='upstream-atomic-v1' then
  -- The exact source is sealed separately. Discovery and spectator shifts
  -- depend on inputs, but atom conservation and the redox permission do not.
  return {kind='upstream-atomic-v1',profile=p.id,redox=p.redox or 'off'}
 end
 local rows={}
 for id,r in pairs(p.assignment) do rows[id]=util.copy(r.a) end
 if p.redox=='on' then
  local found={}
  for _,name in ipairs(p.components) do found[name]=true end
  assert(found.reduced and found.oxidized,'Redox protocols require explicit reduced and oxidized inventories')
 end
 return {redox=p.redox or 'off',profile=p.id,components=util.copy(p.components),
  coefficients_sha256=util.sha256(util.canonical(rows))}
end
function M.check_receiver(db,transfer,p)
 M.verify(db,transfer)
 local expected=M.conservation_contract(p)
 if expected.kind=='upstream-atomic-v1' then
  assert(transfer.atomic_material and transfer.material_species and
   util.canonical(transfer.reaction_contract)==util.canonical(expected),'Preparation atomic conservation contract mismatch')
  return
 end
 assert(not transfer.atomic_material,'Atomic material cannot enter a protected-pool model')
 assert(util.canonical(transfer.components)==util.canonical(p.components),'Preparation reaction-pool mismatch')
 if transfer.reaction_contract then
  assert(util.canonical(transfer.reaction_contract)==util.canonical(expected),
   'Preparation conservation contract mismatch')
 else
  -- Existing redox-off records are still usable with their historical exact
  -- source/basis checks. No old record may implicitly authorize electron transfer.
  assert(expected.redox=='off','Redox transfer requires an explicit conservation contract')
 end
end
local function event(s,record)
 s.history[#s.history+1]=record
 return finish(s)
end
local function compact(s)
 local c=util.copy(s);c.inspection=nil;c.point=nil;c.settings=nil
 return finish(c)
end
-- Transfer records remain source-bound and sealed, without recursively embedding
-- all past inspections. The full operation ledger travels with each material.
function M.transfer(db,s) M.verify(db,s);return compact(s) end
function M.prepare(db,request,before_solve)
 scope(request)
 assert(request.burette==nil and request.volume_max_L==nil,'Prepare has no burette or titration range')
 local r=util.copy(request);r.model=request.model or 'equilibrium'
 r.burette={composition={['H+']=1,['OH-']=1},concentration_mol_L=0}
 if db.metadata().activity_convention=='native-phreeqc-molality' then r.burette.solvent_kg_L=1 end
 r.volume_max_L=1 -- Internal dummy range; only the zero-delivery point is solved.
 local calc=require('luatitration-calculation')
 local inspection=calc.inspect(db,r)
 if before_solve then before_solve(util.copy(inspection)) end
 local pt=calc.point(db,inspection,0)
 local source=request.beaker.transfer
 local settings=util.copy(request);settings.beaker=nil;settings.stocks=nil
 local s={stage='prepared',reaction_contract=M.conservation_contract(inspection.profile),database=util.copy(inspection.database),settings=settings,
  components=util.copy(inspection.profile.components),amounts_mol=util.copy(inspection.initial_mol),
  volume_L=pt.volume_L,solvent_mass_kg=pt.solvent_mass_kg,
  solids_mol=util.copy(pt.solid_amounts_mol),inspection=inspection,point=pt,
  history=source and util.copy(source.history) or {}}
 if inspection.profile.network_compiler=='upstream-atomic-v1' then
  s.atomic_material={solute_atoms_mol=util.copy(inspection.preparation.beaker.solute_atoms_mol),
   water_reference_mol=inspection.preparation.beaker.atomic_water_reference_mol,
   shift=util.copy(inspection.profile.atomic_shift)}
  local present={}
  for id,n in pairs(pt.concentrations_mol_L) do if n>0 then present[id]=true end end
  for id,n in pairs(pt.solid_amounts_mol) do if n>0 then present[id]=true end end
  s.material_species=util.keys(present)
 end
 return event(s,{operation='prepare',parent=source and source.fingerprint or nil,
  additions=util.copy(request.beaker.additions or {}),final_volume_L=request.beaker.final_volume_L,
  volume_L=s.volume_L,solvent_mass_kg=s.solvent_mass_kg,amounts_mol=util.copy(s.amounts_mol),
  reaction_contract=util.copy(s.reaction_contract)})
end
local function rescale(s,f)
 local c=compact(s);c.volume_L=s.volume_L*f
 if s.solvent_mass_kg then c.solvent_mass_kg=s.solvent_mass_kg*f end
 for i,n in ipairs(c.amounts_mol) do c.amounts_mol[i]=n*f end
 for id,n in pairs(c.solids_mol) do c.solids_mol[id]=n*f end
 if c.atomic_material then
  for atom,n in pairs(c.atomic_material.solute_atoms_mol) do c.atomic_material.solute_atoms_mol[atom]=n*f end
  c.atomic_material.water_reference_mol=c.atomic_material.water_reference_mol*f
 end
 return finish(c)
end
local function reprepare(db,s,transfer,before_solve)
 local r=util.copy(assert(s.settings,'Operation requires an equilibrated preparation'))
 r.beaker={transfer=transfer,additions={}}
 return M.prepare(db,r,before_solve)
end
function M.aliquot(db,s,volume_L,before_solve)
 M.verify(db,s)
 if s.stage=='separated liquid' then s=reprepare(db,s,M.transfer(db,s),before_solve) end
 assert(s.point,'Aliquot requires an equilibrated liquid')
 util.number(volume_L,'Aliquot volume',true)
 assert(volume_L<s.volume_L,'Aliquot must be smaller than the preparation; use beaker/from for a whole transfer')
 for _,n in pairs(s.solids_mol) do assert(n==0,'Aliquot requires a homogeneous liquid; separate solids first') end
 local f=volume_L/s.volume_L
 local a,b=rescale(s,f),rescale(s,1-f)
 event(a,{operation='aliquot',parent=s.fingerprint,fraction=f,remaining_fraction=1-f})
 event(b,{operation='remainder',parent=s.fingerprint,fraction=1-f})
 return reprepare(db,s,a,before_solve),reprepare(db,s,b,before_solve)
end
function M.separate(db,s)
 M.verify(db,s);assert(s.point,'Separation requires an equilibrated preparation')
 local liquid,solid=compact(s),compact(s)
 solid.volume_L=0;if solid.solvent_mass_kg then solid.solvent_mass_kg=0 end
 for i=1,#solid.amounts_mol do solid.amounts_mol[i]=0 end
 for _,row in ipairs(s.inspection.profile.solids) do
  local n=s.solids_mol[row.id] or 0
  for i=2,#row.a do solid.amounts_mol[i]=solid.amounts_mol[i]+row.a[i]*n end
 end
 local rounding,cancellation={},{}
 for i=2,#liquid.amounts_mol do
  local n=s.amounts_mol[i]-solid.amounts_mol[i]
  local signed=(s.inspection.profile.signed_components or {})[s.components[i]]
  if not signed then
   assert(n>=-1e-12*s.amounts_mol[i],'Separation exceeds available material')
   if n<0 then rounding[i]=-n;n=0 end
  end
  -- Subtraction can erase a real dissolved trace after nearly complete
  -- precipitation. In this ill-conditioned case, sum the certified aqueous
  -- amounts directly; the threshold chooses arithmetic, never species.
  local aqueous=0
  for _,row in ipairs(s.inspection.profile.aqueous) do
   aqueous=aqueous+row.a[i]*(s.point.concentrations_mol_L[row.id] or 0)*s.volume_L
  end
  local signed_cancellation=signed and solid.amounts_mol[i]~=0 and aqueous~=0 and
   math.abs(aqueous)<1e-8*math.max(math.abs(s.amounts_mol[i]),math.abs(solid.amounts_mol[i]))
  if signed_cancellation or (not signed and aqueous>0 and aqueous<1e-8*s.amounts_mol[i]) then
   assert(math.abs(aqueous+solid.amounts_mol[i]-s.amounts_mol[i])<=
    2e-10*math.max(math.abs(s.amounts_mol[i]),math.abs(aqueous)+math.abs(solid.amounts_mol[i])),
    'Separated aqueous trace fails the original material balance')
   if n~=aqueous then cancellation[s.inspection.profile.components[i]]=aqueous-n end
   n=aqueous
  end
  liquid.amounts_mol[i]=n
 end
 if s.atomic_material then
  solid.atomic_material.solute_atoms_mol={};solid.atomic_material.water_reference_mol=0
  local solids={};local aqueous={}
  for id,n in pairs(s.solids_mol) do if n>0 then
   solids[id]=true
   util.add(solid.atomic_material.solute_atoms_mol,s.inspection.profile.atomic_atoms[id],n)
  end end
  util.add(liquid.atomic_material.solute_atoms_mol,solid.atomic_material.solute_atoms_mol,-1)
  -- Carry the certified dissolved traces selected by the subtraction recovery
  -- above. The same explicit correction must enter the atomic ledger.
  for i=3,#s.components do
   liquid.atomic_material.solute_atoms_mol[s.components[i]]=liquid.amounts_mol[i]
   solid.atomic_material.solute_atoms_mol[s.components[i]]=solid.amounts_mol[i]
  end
  for id,n in pairs(s.point.concentrations_mol_L) do if n>0 then aqueous[id]=true end end
  liquid.material_species=util.keys(aqueous);solid.material_species=util.keys(solids)
 end
 liquid.solids_mol={}
 event(liquid,{operation='separate liquid',parent=s.fingerprint,removed_mol=util.copy(solid.amounts_mol),
  rounding_mol=rounding,cancellation_corrections_mol=next(cancellation) and cancellation or nil,
  assumption='ideal complete separation; no entrained liquid or washing'})
 event(solid,{operation='separate solid',parent=s.fingerprint,
  assumption=s.atomic_material and 'dry residue; zero entrained liquid; hydrate atoms retained; reaction water tracked separately'
   or 'dry residue; zero entrained solution and solvent; hydrate reaction water remains ignored'})
 -- Do not immediately re-equilibrate the filtrate: this operation is a split.
 -- Subsequent prepare/build explicitly solves it, with every allowed phase.
 liquid.settings=util.copy(s.settings);liquid.stage='separated liquid'
 solid.settings=util.copy(s.settings);solid.stage='separated solid'
 return finish(liquid),finish(solid)
end
-- Boundary conversion: the external sample is an analytical amount, not a
-- chemical species in the vessel. Product recipe coefficients and recovery are
-- supplied assumptions. This does not model digestion, distillation or kinetics.
local function convert_atomic(db,s,options,amount,yield,volume,before_solve)
 local sample=options.sample_atoms
 assert(type(sample)=='table' and next(sample),'Atomic conversion requires the neutral external sample atom composition')
 local elements={}
 for _,id in ipairs(db.ids()) do for atom in pairs(db.get(id).atoms) do elements[atom]=true end end
 for atom,n in pairs(sample) do
  assert(elements[atom],'Unknown external sample element: '..tostring(atom))
  util.number(n,'External sample atom coefficient',true)
 end
 assert(options.solvent_kg_L==nil,'Solvent loading requires a native molal source')
 local p=assert(s.inspection,'Conversion requires an equilibrated receiver').profile
 local c=compact(s);local consumed,delivered,solid_products={},{},{}
 local debit,credit,net={},{},{};local product_species={}
 local function recipes(entries,atoms,units,mark)
  assert(type(entries or {})=='table','Conversion recipes must be a table')
  for _,name in ipairs(util.keys(entries or {})) do
   local factor=util.number(entries[name],'Conversion recipe coefficient',true)
   local recipe=preparation.recipe(db,name);units[name]=amount*yield*factor
   for id,k in pairs(recipe.composition) do
    local r=db.get(id);util.add(atoms,r.atoms,k*factor)
    if mark and units[name]>0 then product_species[id]=true end
   end
  end
 end
 recipes(options.consumes,debit,consumed,false);recipes(options.products,credit,delivered,true)
 for _,name in ipairs(util.keys(options.solid_products or {})) do
  local id=db.resolve(name);local r=db.get(id)
  assert(r.phase=='solid' and r.status=='structurally-valid','Solid product requires a valid source phase: '..id)
  assert(r.charge==0,'Atomic solid product must be neutral: '..id)
  assert(not solid_products[id],'Repeated solid product through aliases: '..id)
  local factor=util.number(options.solid_products[name],'Solid product coefficient',true)
  solid_products[id]=amount*yield*factor;util.add(credit,r.atoms,factor)
  if solid_products[id]>0 then product_species[id]=true end
 end
 util.add(net,credit,1);util.add(net,debit,-1)
 -- The neutral sample and neutral recipes fix charge. H-2O then fixes the
 -- electron inventory; water alone can complete H/O, never another element.
 local water=(sample.O or 0)-(net.O or 0)
 local names=util.copy(sample);for atom in pairs(net) do names[atom]=names[atom] or 0 end
 for atom in pairs(names) do
  local expected=sample[atom] or 0
  local actual=(net[atom] or 0)+(atom=='H' and 2 or atom=='O' and 1 or 0)*water
  assert(math.abs(actual-expected)<=1e-12*math.max(math.abs(actual),math.abs(expected)),
   'Atomic conversion stoichiometry/electron imbalance: '..atom)
 end
 local reacted=amount*yield;local removed={};for i=1,#c.amounts_mol do removed[i]=0 end
 local function change(atoms,factor)
  util.add(c.atomic_material.solute_atoms_mol,atoms,factor)
  local q=(atoms.H or 0)-2*(atoms.O or 0)
  for atom,alpha in pairs(c.atomic_material.shift) do q=q-alpha*(atoms[atom] or 0) end
  c.amounts_mol[2]=c.amounts_mol[2]+q*factor
  for i=3,#c.components do c.amounts_mol[i]=c.atomic_material.solute_atoms_mol[c.components[i]] or 0 end
 end
 if next(consumed) then
  for _,n in pairs(s.solids_mol) do assert(n==0,'Reagent consumption requires a homogeneous receiver; separate solids first') end
  for atom,n in pairs(debit) do if atom~='H' and atom~='O' then
   assert(n*reacted<=(s.atomic_material.solute_atoms_mol[atom] or 0),'Insufficient conversion reagent inventory: '..atom)
  end end
  change(debit,-reacted)
  for i=2,#removed do removed[i]=s.amounts_mol[i]-c.amounts_mol[i] end
  -- Certify a feasible remainder BEFORE products can provide any inventory.
  -- This is extraction under the atomic contract, not a protected molecular
  -- or oxidation-state inventory. Failure leaves the original snapshot intact.
  local ok,err=pcall(reprepare,db,s,finish(util.copy(c)))
  assert(ok,'Insufficient or infeasible atomic reagent remainder: '..tostring(err))
 end
 change(credit,reacted)
 c.atomic_material.water_reference_mol=c.atomic_material.water_reference_mol+water*reacted+volume*1000/18
 assert(c.atomic_material.water_reference_mol>=0,'Atomic conversion exceeds available reaction water')
 c.volume_L=c.volume_L+volume
 local material={};for _,id in ipairs(c.material_species) do material[id]=true end
 for id in pairs(product_species) do material[id]=true end;c.material_species=util.keys(material)
 for id,n in pairs(solid_products) do if n>0 then c.solids_mol[id]=(c.solids_mol[id] or 0)+n end end
 event(c,{operation='declared conversion',parent=s.fingerprint,sample=options.sample,
  sample_atoms=util.copy(sample),sample_charge=0,sample_amount_mol=amount,yield=yield,
  unrecovered_sample_mol=amount*(1-yield),product_formula_units_mol=delivered,
  solid_product_formula_units_mol=options.solid_products and solid_products or nil,
  consumed_formula_units_mol=options.consumes and consumed or nil,removed_amounts_mol=options.consumes and removed or nil,
  added_volume_L=volume,reaction_water_mol=water*reacted,
  sample_hydrogen_excess_mol=((sample.H or 0)-2*(sample.O or 0))*reacted,
  assumption='neutral external sample; atom/charge/electron-balanced declared conversion; feasible reagent debit before products; inferred reaction water; no kinetics'})
 return reprepare(db,s,c,before_solve)
end
function M.convert(db,s,options,before_solve)
 M.verify(db,s)
 util.fields(options,{sample=true,amount_mol=true,yield=true,products=true,solid_products=true,consumes=true,added_volume_L=true,
  sample_atoms=s.atomic_material and true or nil,solvent_kg_L=true},'declared conversion')
 assert(type(options.sample)=='string' and options.sample:match('%S'),'Conversion requires an external sample label')
 local amount=util.number(options.amount_mol,'Sample amount',true)
 local yield=util.number(options.yield,'Declared conversion yield');assert(yield<=1,'Yield must not exceed one')
 local volume=util.number(options.added_volume_L,'Declared added volume')
 local products=options.products;local solid_products=options.solid_products
 if products==nil then products={} end
 if solid_products==nil then solid_products={} end
 assert(type(products)=='table' and type(solid_products)=='table','Conversion products must be tables')
 assert(next(products) or next(solid_products),'Conversion needs product recipes or solid products')
 if s.atomic_material then return convert_atomic(db,s,options,amount,yield,volume,before_solve) end
 local c=compact(s);local p=assert(s.inspection,'Conversion requires an equilibrated receiver').profile
 local consumed,removed={},{}
 if options.consumes~=nil then
  assert(type(options.consumes)=='table' and next(options.consumes),'Conversion consumes needs reagent recipes')
  for _,n in pairs(s.solids_mol) do
   assert(n==0,'Reagent consumption requires a homogeneous receiver; separate solids first')
  end
  for i=1,#c.amounts_mol do removed[i]=0 end
  for _,name in ipairs(util.keys(options.consumes)) do
   local factor=util.number(options.consumes[name],'Consumed reagent coefficient',true)
   local recipe=preparation.recipe(db,name);local n=amount*yield*factor
   util.number(n,'Consumed formula units');consumed[name]=n
   for id,k in pairs(recipe.composition) do
    local row=assert(p.assignment[id],'Unreviewed consumed reagent: '..id)
    for i=2,#removed do removed[i]=removed[i]+row.a[i]*k*n end
   end
  end
  -- Debit before delivery: products cannot finance their own reagent demand.
  -- No concentration cutoff and no clipping of a negative conserved inventory.
  for i=2,#removed do
   assert(removed[i]<=s.amounts_mol[i],
    'Insufficient conversion reagent inventory: '..p.components[i])
   c.amounts_mol[i]=s.amounts_mol[i]-removed[i]
  end
 end
 local delivered={}
 for _,name in ipairs(util.keys(products)) do
  local factor=util.number(products[name],'Product recipe coefficient',true)
  local recipe=preparation.recipe(db,name);local n=amount*yield*factor
  util.number(n,'Delivered formula units');delivered[name]=n
  for id,k in pairs(recipe.composition) do
   local row=assert(p.assignment[id],'Unreviewed conversion product: '..id)
   for i=2,#c.amounts_mol do c.amounts_mol[i]=c.amounts_mol[i]+row.a[i]*k*n end
  end
 end
 local delivered_solids={}
 for _,name in ipairs(util.keys(solid_products)) do
  local factor=util.number(solid_products[name],'Solid product coefficient',true)
  local id=db.resolve(name);local source=db.get(id)
  assert(source.phase=='solid' and source.status=='structurally-valid','Solid product requires a reviewed solid: '..id)
  assert(not source.hydration_water_mol and not id:find(':',1,true),
   'Direct hydrated-solid products are not qualified: '..id)
  assert(not delivered_solids[id],'Repeated solid product through aliases: '..id)
  local row=assert(p.assignment[id],'Unreviewed solid conversion product: '..id)
  local n=amount*yield*factor;util.number(n,'Delivered solid formula units')
  delivered_solids[id]=n
  for i=2,#c.amounts_mol do c.amounts_mol[i]=c.amounts_mol[i]+row.a[i]*n end
  -- Preserve direct-solid selection constraints on the subsequent solve even
  -- when the solid ultimately dissolves completely.
  if n>0 then c.solids_mol[id]=(c.solids_mol[id] or 0)+n end
 end
 c.volume_L=c.volume_L+volume
 if c.solvent_mass_kg then
  if volume>0 then c.solvent_mass_kg=c.solvent_mass_kg+
   volume*util.number(options.solvent_kg_L,'Added liquid solvent kg/L',true)
  else assert(options.solvent_kg_L==nil,'Zero added volume must not specify solvent loading') end
 else assert(options.solvent_kg_L==nil,'Solvent loading requires a native molal source') end
 event(c,{operation='declared conversion',parent=s.fingerprint,sample=options.sample,
  sample_amount_mol=amount,yield=yield,unrecovered_sample_mol=amount*(1-yield),
  product_formula_units_mol=delivered,solid_product_formula_units_mol=options.solid_products and delivered_solids or nil,
  consumed_formula_units_mol=options.consumes and consumed or nil,
  removed_amounts_mol=options.consumes and removed or nil,added_volume_L=volume,
  assumption='externally supplied stoichiometry and recovery; no kinetic or gas-transfer calculation'})
 return reprepare(db,s,c,before_solve)
end
return M
