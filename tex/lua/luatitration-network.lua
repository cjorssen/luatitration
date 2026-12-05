-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Data-driven fixed-pool compilation and shared inventory selection.
-- A source reference is a thermodynamic coordinate, not a required solute.
local util=require('luatitration-util')
local M={}

-- Common equation contract for source-derived and controlled-redox builders.
-- Callers declare named nonnegative inventories and the thermodynamic gauge;
-- neither atomic support nor a species name grants permission for redox.
function M.equation(db,p,name,coefficients,metadata)
 local source=db.get(name)
 local context=source.id..' (source lines '..table.concat(source.source_lines,',')..')'
 assert(source.status=='structurally-valid','Unqualified network species: '..context)
 assert(source.phase=='aqueous' or source.phase=='solid','Unsupported network phase: '..context)
 assert(p.components[1]=='charge','First network coordinate must be charge')
 local known={charge=true};local a={source.charge}
 for i=2,#p.components do
  local id=p.components[i];assert(not known[id],'Duplicate network coordinate: '..id);known[id]=true
  a[i]=util.number(coefficients[id] or 0,'Conserved coefficient for '..context)
 end
 for id in pairs(coefficients) do assert(id~='charge' and known[id],'Undeclared network coordinate: '..id) end
 local row=util.copy(metadata or {})
 util.fields(row,{log_beta=true,source_log_beta=true,formation=true,source_formation=true,
  source_reference=true,reviewed_correction=true,source_formula=true},'equation metadata')
 local beta=row.log_beta
 assert(type(beta)=='number' and beta==beta and math.abs(beta)<math.huge,'Nonfinite formation constant: '..context)
 assert(source.phase~='solid' or source.charge==0,'Charged pure phase: '..context)
 row.id=source.id;row.a=a;row.phase=source.phase;row.source_lines=source.source_lines
 return row
end

function M.append(db,p,name,coefficients,metadata,protect)
 local row=M.equation(db,p,name,coefficients,metadata)
 assert(not p.assignment[row.id],'Duplicate network species: '..row.id)
 local dest=row.phase=='solid' and p.solids or p.aqueous
 dest[#dest+1]=row;p.assignment[row.id]=row
 if protect then p.masters[row.id]=db.get(row.id) end
 return row
end

-- Re-express legacy source potentials against declared chemical references.
-- Electron/oxidation conversions cannot hide in the solvent remainder.
function M.source_equation(db,p,name,pools)
 local r=db.get(name);local basis=util.copy(r.basis);local beta=r.log_beta;local h=r.charge
 for i=2,#p.components do
  local id=p.components[i];local n=pools[id] or 0
  local master=assert(p.masters[id],'Missing chemical reference: '..id)
  h=h-n*master.charge;util.add(basis,master.basis,-n);beta=beta-n*master.log_beta
 end
 util.add(basis,db.get('H+').basis,-h)
 for id,n in pairs(basis) do assert(id=='H2O' or math.abs(n)<1e-9,'Unreviewed net reaction: '..name..' / '..id) end
 return M.append(db,p,name,pools,{log_beta=beta,source_log_beta=r.log_beta,
  formation={protons=h,water=basis.H2O or 0,pools=pools}})
end

-- Linear coordinate and potential transformation of an already certified
-- source network. Columns are source pool IDs, not positional row indices.
function M.rebase(db,p,contract)
 assert(#contract.components==#contract.master_charges,'Rebased charge-coordinate size mismatch')
 local rows={};local protons={}
 local target={components=contract.components}
 for _,kind in ipairs({'aqueous','solids'}) do
  rows[kind]={}
  for _,old in ipairs(p[kind]) do
   local f=assert(old.formation,'Rebasing requires source formation coefficients')
   local coefficients={};local beta=old.log_beta;local h=f.protons
   for _,id in ipairs(util.keys(f.pools)) do
    local n=f.pools[id];local map=assert(contract.pools[id],'Undeclared rebasing pool: '..id)
    util.add(coefficients,map.coefficients,n)
    beta=beta+n*(map.log_beta or 0);h=h+n*(map.protons or 0)
   end
   local row=M.equation(db,target,old.id,coefficients,{log_beta=beta,
    source_log_beta=old.source_log_beta,source_formation=f,source_formula=old.source_formula})
   rows[kind][#rows[kind]+1]=row;protons[row.id]=h
  end
 end
 -- Commit only after the entire transformation has passed validation.
 p.components=util.copy(contract.components);p.master_charges=util.copy(contract.master_charges)
 p.aqueous=rows.aqueous;p.solids=rows.solids;p.assignment={};p.masters={};p.charge_protons=protons
 for _,kind in ipairs({'aqueous','solids'}) do for _,row in ipairs(p[kind]) do
  p.assignment[row.id]=row;if kind=='aqueous' then p.masters[row.id]=db.get(row.id) end
 end end
end

function M.compile(db,id)
 local meta=db.metadata()
 assert(meta.activity_convention=='native-phreeqc-molality' and type(meta.redox_pools)=='table',
  'Fixed-pool compiler requires catalogue with native molal conventions and declared conserved pools')
 assert(meta.temperature_K==298.15 and meta.standard_molality_mol_kg==1,
  'Fixed-pool compiler requires 25 C and the one mol/kg standard state')
 local p={id=id or ('fixed-pools/'..meta.id),redox='off',activity_model='ideal',
  temperature_K=298.15,components={'charge'},master_charges={1},aqueous={},solids={},
  -- Retry an unsuccessful enumeration with the existing saturation seed.
  -- Acceptance still checks every retained phase and original balance.
  phase_seed_fallback=true,
  assignment={},masters={},proton=db.resolve('H+'),hydroxide=db.resolve('OH-'),
  concentration_scale='mol/kg water',water_activity=1,redox_pools=meta.redox_pools,
  molecular_pools=meta.molecular_pools,network_compiler='fixed-pools-v1'}
 for _,name in ipairs({'H2O',p.proton}) do
  local r=db.get(name)
  local water=name=='H2O'
  assert(r.reference and r.status=='structurally-valid' and r.log_beta==0 and
   util.canonical(r.basis)==util.canonical({[name]=1}),'Invalid solvent reference: '..name)
  assert(r.phase==(water and 'solvent' or 'aqueous') and r.charge==(water and 0 or 1) and
   util.canonical(r.atoms)==util.canonical(water and {H=2,O=1} or {H=1}),
   'Invalid solvent reference composition: '..name)
 end
 local references={}
 for _,key in ipairs(db.ids()) do
  local r=db.get(key)
  if r.reference then
   assert(not references[r.source_id],'Duplicate source reference: '..tostring(r.source_id))
   references[r.source_id]=r
  end
 end
 local conserved=util.copy(meta.redox_pools)
 for name in pairs(meta.molecular_pools or {}) do
  assert(not conserved[name],'Molecular and oxidation pools overlap: '..name)
  conserved[name]=true
 end
 for _,name in ipairs(util.keys(conserved)) do
  local r=assert(references[name],'Missing source reference master: '..name)
  assert(r.status=='structurally-valid' and r.log_beta==0 and r.phase=='aqueous',
   'Pool reference must be a valid aqueous zero-beta definition: '..name)
  assert(util.canonical(r.basis)==util.canonical({[r.id]=1}),'Invalid reference basis: '..name)
  p.components[#p.components+1]=r.id;p.master_charges[#p.master_charges+1]=r.charge;p.masters[r.id]=r
 end
 -- Visit every record in the selected source, without a catalogue-ID or species
 -- whitelist. Source defects fail closed, even before numerical iteration.
 for _,key in ipairs(db.ids()) do
  if key~='H2O' then
   local r=db.get(key)
   local context=key..' (source lines '..table.concat(r.source_lines,',')..')'
   assert(r.status=='structurally-valid','Unqualified network species: '..context)
   assert(r.phase=='aqueous' or r.phase=='solid','Unsupported network phase: '..context)
   assert(type(r.log_beta)=='number' and r.log_beta==r.log_beta and math.abs(r.log_beta)<math.huge,
    'Nonfinite formation constant: '..context)
   local basis=util.copy(r.basis);local a={r.charge};local pools={}
   for i=2,#p.components do
    local master=p.components[i];local n=basis[master] or 0
    util.number(n,'Nonnegative conserved pool for '..context)
    a[i]=n;if n~=0 then pools[master]=n end;basis[master]=nil
   end
   local h=basis[p.proton] or 0;basis[p.proton]=nil
   local water=basis.H2O or 0;basis.H2O=nil
   assert(next(basis)==nil,'Unsupported fixed-pool reaction dependency: '..context)
   local atoms={H=h+2*water,O=water};local charge=h
   for i=2,#a do
    charge=charge+a[i]*p.master_charges[i]
    util.add(atoms,p.masters[p.components[i]].atoms,a[i])
   end
   assert(math.abs(charge-r.charge)<1e-12,'Network reaction charge mismatch: '..context)
   for atom,n in pairs(r.atoms) do
    assert(math.abs((atoms[atom] or 0)-n)<1e-10,'Network reaction composition mismatch: '..context)
    atoms[atom]=nil
   end
   for _,n in pairs(atoms) do assert(math.abs(n)<1e-10,'Network reaction composition mismatch: '..context) end
   local row=M.equation(db,p,key,pools,{log_beta=r.log_beta,source_log_beta=r.log_beta,
    formation={protons=h,water=water,pools=pools}})
   if meta.discovery_contract and r.phase=='solid' then
    row.source_formula=r.source_record.left[1][1]
   end
   local dest=r.phase=='solid' and p.solids or p.aqueous
   dest[#dest+1]=row;p.assignment[key]=row
  end
 end
 assert(p.assignment[p.proton] and p.assignment[p.hydroxide],'Missing solvent acid/base equations')
 return p
end

-- Reachability means support in nonnegative conserved pools, not predicted
-- abundance or a promise of simultaneous positive equilibrium concentrations.
function M.select(db,p,prepared,initial,rate,request)
 local upstream=p.network_compiler=='upstream-atomic-v1'
 local flexible=upstream or request.model=='equilibrium' and p.redox=='off' and p.network_compiler=='fixed-pools-v1'
 local only
 if request.only_species then
  assert(not request.exclude_species or #request.exclude_species==0,'Use either only species or exclude species')
  util.list(request.only_species,'Only species');assert(#request.only_species>0,'Only species must not be empty')
  only={}
  for _,name in ipairs(request.only_species) do
   local id=db.resolve(name);assert(p.assignment[id],'Only species outside the compiled network: '..name)
   assert(not only[id],'Duplicate only species');only[id]=true
  end
 end
 local excluded={};util.list(request.exclude_species or {},'Excluded species')
 for _,name in ipairs(request.exclude_species or {}) do
  local id=db.resolve(name);assert(p.assignment[id],'Excluded species outside the compiled network: '..name)
  assert(not excluded[id],'Duplicate excluded species')
  assert((flexible or not p.masters[id]) and id~=p.proton and id~=p.hydroxide,'Cannot exclude a balance master or solvent ion')
  assert(not prepared.beaker.initial_solids[id],'Cannot exclude an introduced solid')
  excluded[id]=true
 end
 local candidates,omitted,inventory,reachable_ids={},{},{},{}
 local removed_master=false
 for _,kind in ipairs({'aqueous','solids'}) do
  local retained={}
  for _,r in ipairs(p[kind]) do
   local reachable=true
   for i=2,#initial do if not upstream and r.a[i]>0 and initial[i]==0 and rate[i]==0 then reachable=false end end
   if reachable then
    reachable_ids[r.id]=true
    local required=(not flexible and p.masters[r.id]) or r.id==p.proton or r.id==p.hydroxide or prepared.beaker.initial_solids[r.id]
    local reason=prepared.beaker.initial_solids[r.id] and 'introduced solid' or required and 'balance master' or
     upstream and 'upstream reaction closure' or flexible and 'reachable in source reaction network' or 'reachable in reviewed profile'
    local phase_excluded=p.phases=='aqueous' and kind=='solids'
    assert(not phase_excluded or not (only and only[r.id]),'Selected solid conflicts with phases=aqueous')
    local omitted_here=phase_excluded or excluded[r.id] or (only and not only[r.id] and not required)
    local initial_support,burette_support=true,true
    for i=2,#initial do if r.a[i]>0 then
     initial_support=initial_support and initial[i]>0;burette_support=burette_support and rate[i]>0
    end end
    if upstream then initial_support=p.discovery_beaker[r.id];burette_support=p.discovery_burette[r.id] end
    inventory[#inventory+1]={id=r.id,required=not not required,
     status=omitted_here and 'excluded' or 'retained',
     reason=phase_excluded and 'phases=aqueous' or excluded[r.id] and 'explicit exclusion' or omitted_here and 'not in only species' or reason,
     support=(r.id==p.proton or r.id==p.hydroxide) and 'solvent' or
      initial_support and (burette_support and 'both vessels' or 'initial beaker') or burette_support and 'burette' or 'mixing required'}
    if omitted_here then
     omitted[#omitted+1]=r.id;removed_master=removed_master or not not p.masters[r.id]
    else retained[#retained+1]=r;candidates[#candidates+1]=r.id end
   end
  end
  p[kind]=retained
 end
 if only then for id in pairs(only) do assert(reachable_ids[id],'Only species is not a reachable candidate: '..id) end end
 for id in pairs(excluded) do assert(reachable_ids[id],'Excluded species is not a reachable candidate: '..id) end
 table.sort(candidates);table.sort(omitted)
 -- These options invoke the existing rank reduction and independent balance
 -- certificate. Original columns, definitions and analytical amounts survive.
 if flexible and removed_master and not upstream then
  p.redundant_balances=true;p.seed_from_species=true;p.charge_protons={}
  for _,r in ipairs(p.aqueous) do p.charge_protons[r.id]=r.formation.protons end
 end
 return candidates,omitted,inventory
end
return M
