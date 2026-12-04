-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Conservative candidate inventory, not an equilibrium solver.
local util = require("luatitration-util")
local preparation = require("luatitration-preparation")
local M = {}

local function fingerprint(result)
  local issues = {}
  for _,issue in ipairs(result.issues) do
    if issue.code ~= "inventory-review-mismatch" then issues[#issues+1] = issue end
  end
  local signature = {schema_version=1,database=result.database,preparation=result.preparation,
    elements=result.elements,initial_elements=result.initial_elements,
    element_sources=result.element_sources,candidate_scope=result.candidate_scope,
    candidates=result.candidates,reasons=result.reasons,
    implicit_species=result.implicit_species,retained=result.retained,excluded=result.excluded,
    quarantined=result.quarantined,definition_species=result.definition_species,issues=issues}
  return "inventory-v1:" .. util.sha256(util.canonical(signature))
end

local function selection(db, values, label)
  if values == nil then return nil end
  util.list(values,label)
  local result = {}
  for _,name in ipairs(values) do
    local id = db.resolve(name)
    assert(not result[id], "Duplicate " .. label .. " identifier: " .. name)
    result[id] = true
  end
  return result
end

function M.inspect(db, request)
  local prepared = preparation.normalize(db,request)
  local metadata = db.metadata()
  local excluded = selection(db,request.exclude_species,"excluded species") or {}
  local only = selection(db,request.only_species,"only species")
  local mandatory = {}
  for _,name in ipairs({"H2O","H+","OH-"}) do mandatory[db.resolve(name)] = true end
  for id in pairs(excluded) do
    assert(not mandatory[id],"Cannot exclude mandatory solvent species: " .. id)
    assert(not prepared.beaker.initial_solids[id],"Cannot exclude initially added solid: " .. id)
    assert(not (only and only[id]),"Contradictory species selectors: " .. id)
  end
  if only then
    for id in pairs(prepared.beaker.initial_solids) do
      assert(only[id],"Only-species list omits initially added solid: " .. id)
    end
  end
  local initial_elements = {H=true,O=true}
  for element,n in pairs(prepared.beaker.solute_atoms_mol) do if n > 0 then initial_elements[element]=true end end
  local elements = util.copy(initial_elements)
  for element,n in pairs(prepared.burette.atoms_mol_L) do if n > 0 then elements[element]=true end end
  local element_sources = {}
  for element in pairs(elements) do
    element_sources[element] = {
      solvent=element=="H" or element=="O",
      beaker_solute_mol=prepared.beaker.solute_atoms_mol[element] or 0,
      burette_solute_mol_L=prepared.burette.atoms_mol_L[element] or 0,
    }
  end
  local result = {schema_version=1,stage="inspected",database={id=metadata.id,
    content_sha256=metadata.content_sha256,source_sha256=metadata.source_sha256,
    activity_convention=metadata.activity_convention},
    preparation=prepared,elements=util.keys(elements),initial_elements=util.keys(initial_elements),
    element_sources=element_sources,candidate_scope={},candidates={},retained={},
    excluded={},quarantined={},issues={},implicit_species={},reasons={},
    limitations={"Candidate inventory is a conservative elemental-support superset, not a nonnegative feasibility proof.",
      "The explicit element-equilibrium model permits redox and organic transformations; no redox-off claim.",
      "No equilibrium, phase stability, stock homogeneity or solvent amount has been calculated.",
      "Structurally valid records have not undergone independent bibliographic validation."}}
  local candidate_set = {}
  for _,id in ipairs(db.ids()) do
    local row = db.get(id)
    local accessible = true
    if row.atoms then
      for element,coefficient in pairs(row.atoms) do
        if coefficient ~= 0 and not elements[element] then accessible=false end
      end
    end
    -- An unresolved composition cannot be declared irrelevant. Keep it visible
    -- with an indeterminate reason, so checking requires an explicit decision.
    if accessible then
      candidate_set[id] = true
      result.candidates[#result.candidates+1] = id
      result.reasons[id] = row.atoms and "element-support" or "unresolved-composition"
      local missing = {}
      for element,coefficient in pairs(row.atoms or {}) do
        if coefficient ~= 0 and not initial_elements[element] then missing[#missing+1]=element end
      end
      table.sort(missing)
      result.candidate_scope[id] = {
        support=not row.atoms and "indeterminate" or #missing==0 and "initial" or "requires-titrant",
        titrant_elements=missing,
      }
      local omit = excluded[id] and "explicit-exclusion"
        or only and not only[id] and not mandatory[id] and "only-species-list"
      if omit then
        result.excluded[#result.excluded+1] = {id=id,reason=omit}
      elseif row.status == "quarantined" then
        result.quarantined[#result.quarantined+1] = id
        result.issues[#result.issues+1] = {code="quarantined-candidate",id=id,details=row.issues,
          source_lines=row.source_lines}
      elseif row.phase == "gas" then
        result.issues[#result.issues+1] = {code="unsupported-gas-phase",id=id}
      else
        result.retained[#result.retained+1] = id
        if only and mandatory[id] and not only[id] then
          result.implicit_species[#result.implicit_species+1] = id
        end
      end
    end
  end
  for id in pairs(excluded) do assert(candidate_set[id],"Excluded species is outside this preparation: " .. id) end
  if only then
    for id in pairs(only) do assert(candidate_set[id],"Selected species is outside this preparation: " .. id) end
  end
  result.definition_species = db.dependencies(result.retained)
  result.fingerprint = fingerprint(result)
  if request.inventory_fingerprint ~= nil then
    assert(type(request.inventory_fingerprint)=="string", "Inventory fingerprint must be a string")
    if request.inventory_fingerprint ~= result.fingerprint then
      result.issues[#result.issues+1] = {code="inventory-review-mismatch",
        expected=request.inventory_fingerprint,actual=result.fingerprint}
    end
  end
  return result
end

-- Necessary linear consistency check. Positivity and equilibrium feasibility
-- remain the solver's job; a spanning vector is not a feasible composition.
local function in_span(db, names, elements, totals)
  local dimensions = util.copy(elements)
  dimensions[#dimensions+1] = "charge"
  local basis = {}
  local function reduce(vector, save)
    local scale = 0
    for _,v in ipairs(vector) do scale=math.max(scale,math.abs(v)) end
    if scale==0 then return true end
    for i,v in ipairs(vector) do vector[i]=v/scale end
    for i=1,#dimensions do
      if math.abs(vector[i])>1e-11 then
        if basis[i] then
          local factor=vector[i]
          for j=i,#dimensions do vector[j]=vector[j]-factor*basis[i][j] end
        elseif save then
          local pivot=vector[i]
          for j=i,#dimensions do vector[j]=vector[j]/pivot end
          basis[i]=vector
          return true
        else return false end
      end
    end
    return true
  end
  for _,id in ipairs(names) do
    local row = db.get(id)
    local v = {}
    for i,k in ipairs(dimensions) do v[i] = k=="charge" and row.charge or (row.atoms[k] or 0) end
    reduce(v,true)
  end
  local vector = {}
  for i,k in ipairs(dimensions) do vector[i] = totals[k] or 0 end
  return reduce(vector,false)
end

function M.check(db, snapshot)
  assert(snapshot.stage=="inspected","Checking requires an inspected inventory")
  assert(snapshot.fingerprint==fingerprint(snapshot),"Inventory snapshot was modified; inspect a new request")
  assert(snapshot.database.content_sha256==db.metadata().content_sha256,"Inventory/catalogue mismatch")
  local issues = util.copy(snapshot.issues)
  for _,entry in ipairs({{"beaker",snapshot.preparation.beaker.solute_atoms_mol},
                         {"burette",snapshot.preparation.burette.atoms_mol_L}}) do
    if not in_span(db,snapshot.retained,snapshot.elements,entry[2]) then
      issues[#issues+1] = {code="selection-cannot-represent-inventory",vessel=entry[1]}
    end
  end
  return {ok=#issues==0,issues=issues,scope="structural-and-linear-consistency",
    equilibrium_evaluated=false,homogeneity_evaluated=false,fingerprint=snapshot.fingerprint}
end

return M
