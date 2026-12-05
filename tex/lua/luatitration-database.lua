-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Catalogue access independent of source format, engine services and I/O.
local util = require("luatitration-util")
local M = {}

-- Validate and privately copy a schema-1 catalogue. The returned facade resolves
-- aliases to preserved source identities; get/metadata/ids return fresh data.
-- Ambiguous phase aliases fail instead of choosing a polymorph. Provenance and
-- structural validity do not by themselves authorize a calculation profile.
function M.new(input)
  assert(type(input) == "table" and input.schema_version == 1, "Unsupported catalogue schema")
  assert(type(input.id) == "string" and type(input.species) == "table", "Invalid catalogue metadata")
  assert(type(input.content_sha256) == "string", "Catalogue content hash is required")
  local data = util.copy(input)
  for id, row in pairs(data.species) do
    assert(id == row.id and type(row.source_lines) == "table", "Invalid species identity/provenance")
    assert(row.status == "structurally-valid" or row.status == "quarantined", "Invalid species status")
    if row.status == "structurally-valid" then
      assert(type(row.atoms) == "table" and type(row.basis) == "table", "Incomplete valid species " .. id)
      assert(type(row.reaction) == "table" or row.reference, "Missing thermodynamics for " .. id)
    end
  end
  local object = {}
  local function lookup(name)
    if data.species[name] then return name end
    -- Public mhchem spelling takes priority over legacy shortened charges:
    -- AlF2+ means AlF2[+]; AlF^2+ means AlF[2+].
    local id = (data.public_aliases or {})[name]
    if id then return id end
    local choices = (data.ambiguous_aliases or {})[name]
    assert(not choices, "Ambiguous species '" .. name .. "': " .. table.concat(choices or {}, ", "))
    return (data.aliases or {})[name]
  end
  function object.resolve(name)
    assert(type(name) == "string", "Species identifier must be a string")
    local normalized = name:match("^%s*(.-)%s*$")
      :gsub("%^{(%d*[+-])}", "^%1")
      :gsub("%^(1?[+-])", function(charge) return charge:gsub("1", "") end)
      :gsub("%s+%((%a+)%)$", function(phase)
        return (phase=="aq" or phase=="s" or phase=="g" or phase=="l")
          and "(" .. phase .. ")" or " (" .. phase .. ")"
      end)
    local id = lookup(normalized)
    if not id then
      -- Optional outer coordination brackets, e.g. [AgCl2]- or
      -- [Fe(CN)6]^3-. Lookup still requires a known catalogue identity.
      local unwrapped = normalized:gsub("^%[(.*)%](%^?%d*[+-])(.*)$", "%1%2%3")
      if unwrapped~=normalized then normalized=unwrapped; id=lookup(normalized) end
    end
    if not id and normalized:sub(-4) == "(aq)" then
      local aqueous = lookup(normalized:sub(1,-5))
      if aqueous and data.species[aqueous].phase == "aqueous" then id=aqueous end
    end
    assert(id and data.species[id], "Unknown species: " .. name)
    return id
  end
  function object.label(name) return data.species[object.resolve(name)].public_id or object.resolve(name) end
  function object.get(name) return util.copy(data.species[object.resolve(name)]) end
  function object.ids() return util.keys(data.species) end
  -- Source-native catalogues can be inspected before a compatible numerical
  -- model is implemented. Never reinterpret their standard state silently.
  function object.require_calculation(model)
    if model=="dozzzaqueux" then
      assert(data.id=="dozzzaqueux-159", "The upstream atomic model requires database 159")
      return
    end
    assert(not data.calculation_profiles or data.calculation_profiles[model],
      data.calculation_requirement or ("Catalogue " .. data.id .. " requires model=molal-solid"))
    assert(data.runtime_calculations ~= false,
      "Catalogue " .. data.id .. " is data-only: " .. (data.calculation_limitation or "No qualified calculation profile"))
  end
  function object.metadata()
    local copy = {}
    for k,v in pairs(data) do if k ~= "species" then copy[k] = util.copy(v) end end
    return copy
  end
  -- Reference-only dependencies remain available even if their species are
  -- excluded from the equilibrium unknowns. This does not re-include species.
  function object.dependencies(names)
    local included = {}
    local function visit(id)
      if included[id] then return end
      included[id] = true
      for dep in pairs(data.species[id].dependencies) do
        assert(data.species[dep], "Missing thermodynamic definition: " .. dep)
        visit(dep)
      end
    end
    for _,name in ipairs(names) do visit(object.resolve(name)) end
    return util.keys(included)
  end
  return object
end

return M
