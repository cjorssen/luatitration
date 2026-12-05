-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Normalize analytical preparation into conserved solute inventories.
-- Numeric Lua API uses L, mol/L, mol and g. TeX units belong to the future bridge.
local util = require("luatitration-util")
local M = {}
local recipes = {
  H3BO3 = {['B(OH)3(aq)']=1}, KIO3 = {['K+']=1,['IO3-']=1},
  ['Ce(NO3)4'] = {['Ce^4+']=1,['NO3-']=4},
  Phen = {['Phen(aq)']=1},
  ['K3[Fe(C2O4)3]'] = {['K+']=3,['Fe(C2O4)3^3-']=1},
  H2C2O4 = {['H2C2O4(aq)']=1},
  ['Cr2(SO4)3'] = {['Cr^3+']=2,['SO4^2-']=3},
  K2SO4 = {['K+']=2,['SO4^2-']=1},
  ['Gluconic acid'] = {['Gluconic acid(aq)']=1},
  CuSO4 = {['Cu^2+']=1,['SO4^2-']=1},
  FeSO4 = {['Fe^2+']=1,['SO4^2-']=1},
  ['Fe2(SO4)3'] = {['Fe^3+']=2,['SO4^2-']=3},
  KSCN = {['K+']=1,['SCN-']=1}, NaSCN = {['Na+']=1,['SCN-']=1},
  NaClO = {['Na+']=1,['ClO-']=1}, NaOCl = {['Na+']=1,['ClO-']=1},
  ['HClO(aq)'] = {['HClO(aq)']=1}, ['Cl2(aq)'] = {['Cl2(aq)']=1},
  KMnO4 = {["K+"]=1,["MnO4-"]=1},
  ["Mn(NO3)2"] = {["Mn^2+"]=1,["NO3-"]=2},
  H2O2 = {["H2O2(aq)"]=1},
  ['Fe(NO3)2'] = {['Fe^2+']=1,['NO3-']=2},
  ['Cr(NO3)3'] = {['Cr^3+']=1,['NO3-']=3},
  ['Ascorbic acid'] = {['C6H8O6(aq)']=1}, ['C6H8O6'] = {['C6H8O6(aq)']=1},
  ['Sodium ascorbate'] = {['Na+']=1,['C6H7O6-']=1},
  ['Dehydroascorbic acid'] = {['C6H6O6(aq)']=1},
  KI = {['K+']=1,['I-']=1}, NaI = {['Na+']=1,['I-']=1},
  HI = {['H+']=1,['I-']=1},
  MnSO4 = {['Mn^2+']=1,['SO4^2-']=1},
  MnCl2 = {['Mn^2+']=1,['Cl-']=2},
  ['I2(aq)'] = {['I2(aq)']=1},
  KI3 = {['K+']=1,['I3-']=1},
  Na2S2O3 = {['Na+']=2,['S2O3^2-']=1}, Na2S4O6 = {['Na+']=2,['S4O6^2-']=1},
  K2Cr2O7 = {['K+']=2,['Cr2O7^2-']=1}, Na2Cr2O7 = {['Na+']=2,['Cr2O7^2-']=1},
  K2CrO4 = {['K+']=2,['CrO4^2-']=1}, Na2CrO4 = {['Na+']=2,['CrO4^2-']=1},
  ['Al(NO3)3'] = {['Al^3+']=1,['NO3-']=3},
  ['Ba(NO3)2'] = {['Ba^2+']=1,['NO3-']=2},
  ['BaCl2'] = {['Ba^2+']=1,['Cl-']=2},
  HCl = {["H+"]=1,["Cl-"]=1}, NaOH = {["Na+"]=1,["OH-"]=1},
  KOH = {["K+"]=1,["OH-"]=1}, NaCl = {["Na+"]=1,["Cl-"]=1},
  CaCl2 = {["Ca^2+"]=1,["Cl-"]=2}, AgNO3 = {["Ag+"]=1,["NO3-"]=1},
  ["Ni(NO3)2"] = {["Ni^2+"]=1,["NO3-"]=2},
  ["Co(NO3)2"] = {["Co^2+"]=1,["NO3-"]=2},
  ["Na2SO3"] = {["Na+"]=2,["SO3^2-"]=1},
  ["NaHSO3"] = {["Na+"]=1,["HSO3-"]=1},
  ["Na2S"] = {["Na+"]=2,["S^2-"]=1},
  ["NaHS"] = {["Na+"]=1,["HS-"]=1},
  ["Zn(NO3)2"] = {["Zn^2+"]=1,["NO3-"]=2},
  HNO3 = {["H+"]=1,["NO3-"]=1}, ["Cu(NO3)2"] = {["Cu^2+"]=1,["NO3-"]=2},
  NH4Cl = {["NH4+"]=1,["Cl-"]=1}, NH3 = {["NH3(aq)"]=1},
  NaHCO3 = {["Na+"]=1,["HCO3-"]=1}, Na2CO3 = {["Na+"]=2,["CO3^2-"]=1},
  ["Ca(NO3)2"] = {["Ca^2+"]=1,["NO3-"]=2}, H2CO3 = {["H2CO3(aq)"]=1},
  ["Fe(NO3)3"] = {["Fe^3+"]=1,["NO3-"]=3},
  ["Mg(NO3)2"] = {["Mg^2+"]=1,["NO3-"]=2}, MgCl2 = {["Mg^2+"]=1,["Cl-"]=2},
  NH4NO3 = {["NH4+"]=1,["NO3-"]=1},
  Na2H2EDTA = {["Na+"]=2,["H2(EDTA)^2-"]=1},
  Na4EDTA = {["Na+"]=4,["EDTA^4-"]=1},
  H3PO4 = {["H3PO4(aq)"]=1}, ["CO2(aq)"] = {["CO2(aq)"]=1},
  CH3COOH = {CH3COOH=1}, NaCH3COO = {["Na+"]=1,["CH3COO-"]=1},
  ['Lactic acid'] = {['Lactic acid(aq)']=1},
  ['Sodium lactate'] = {['Na+']=1,['Lactate-']=1},
  ['Benzoic acid'] = {['Benzoic acid(aq)']=1},
  ['Sodium benzoate'] = {['Na+']=1,['Benzoate-']=1},
  ['Methacrylic acid'] = {['Methacrylic acid']=1},
  ['Sodium methacrylate'] = {['Na+']=1,['Methacrylate']=1},
  Glycine = {['Glycine(aq)']=1},
  ['Glycine hydrochloride'] = {['GlycH+']=1,['Cl-']=1},
  ['Sodium glycinate'] = {['Na+']=1,['Glyc-']=1},
  ['Phthalic acid'] = {['Phthalic acid(aq)']=1},
  KHP = {['K+']=1,['H(o-Phthalate)-']=1},
  Na2Phthalate = {['Na+']=2,['o-Phthalate^2-']=1},
  H2SO4 = {['H2SO4(aq)']=1},
  NaHSO4 = {['Na+']=1,['HSO4-']=1},
  Na2SO4 = {['Na+']=2,['SO4^2-']=1},
}

function M.recipe(db, name, composition)
  assert(name == nil or type(name) == "string", "Recipe name must be a string")
  local source = composition
  if source == nil then source = recipes[name] end
  assert(type(source) == "table" and next(source), "Unknown or empty preparation recipe: " .. tostring(name))
  local result, atoms, charge = {}, {}, 0
  for _,species in ipairs(util.keys(source)) do
    local coefficient = source[species]
    util.number(coefficient, "Recipe coefficient", true)
    local id = db.resolve(species)
    assert(not result[id], "Repeated species through aliases in composition: " .. id)
    local row = db.get(id)
    assert(row.status == "structurally-valid", "Quarantined preparation component: " .. id)
    assert(row.phase == "aqueous", "Prepared-solution components must be aqueous: " .. id)
    result[id] = coefficient
    util.add(atoms, row.atoms, coefficient)
    charge = charge + coefficient * row.charge
  end
  local scale = 0
  for id, coefficient in pairs(result) do scale = scale + coefficient*math.abs(db.get(id).charge) end
  util.number(scale, "Recipe charge scale")
  assert(math.abs(charge) <= 1e-12*scale, "Preparation recipe is not charge-balanced")
  if composition and recipes[name] then
    local known = M.recipe(db, name)
    assert(util.canonical(result) == util.canonical(known.composition), "Composition conflicts with known recipe: " .. name)
  end
  return {name=name, composition=result, atoms=atoms, charge=charge}
end

local solution_fields = {recipe=true,composition=true,concentration_mol_L=true,stock=true}
local function liquid(db, input, stocks)
  util.fields(input, solution_fields, "solution")
  if input.stock ~= nil then
    assert(not input.recipe and not input.composition and input.concentration_mol_L == nil,
      "A stock reference cannot also specify composition or concentration")
    assert(type(input.stock) == "string" and stocks[input.stock], "Unknown stock: " .. tostring(input.stock))
    return util.copy(stocks[input.stock])
  end
  local c = util.number(input.concentration_mol_L, "Preparation concentration")
  local recipe = M.recipe(db, input.recipe, input.composition)
  local atoms = {}
  util.add(atoms, recipe.atoms, c)
  return {atoms_mol_L=atoms, recipes={{recipe=recipe, concentration_mol_L=c}}, homogeneity="not-evaluated"}
end

function M.normalize(db, request)
  util.fields(request, {model=true,temperature_K=true,beaker=true,burette=true,stocks=true,
    volume_max_L=true,exclude_species=true,only_species=true,inventory_fingerprint=true}, "request")
  assert(request.model == "element-equilibrium",
    "Element inventory requires model='element-equilibrium'; restricted redox/reaction models use the calculation API")
  local temperature = request.temperature_K
  if temperature == nil then temperature = 298.15 end
  util.number(temperature, "Temperature", true)
  assert(temperature == db.metadata().temperature_K, "Catalogue has no validated temperature extrapolation")
  local max_volume = util.number(request.volume_max_L, "Maximum delivered volume", true)
  local stocks = {}
  if request.stocks ~= nil then
    assert(type(request.stocks) == "table", "Stocks must be a name-to-definition table")
    for name, stock in pairs(request.stocks) do
      assert(type(name) == "string" and #name>0, "Invalid stock name")
      util.fields(stock, {recipes=true}, "stock")
      local normalized = {atoms_mol_L={}, recipes={}, homogeneity="not-evaluated"}
      local recipe_names = {}
      util.list(stock.recipes, "Stock recipes")
      assert(#stock.recipes > 0, "Stock recipes must not be empty")
      for _,item in ipairs(stock.recipes) do
        assert(not item.stock, "Nested stock references are not supported")
        if item.recipe then
          assert(not recipe_names[item.recipe], "Repeated recipe in normalized stock; resolve key overrides first")
          recipe_names[item.recipe] = true
        end
        local part = liquid(db,item,{})
        util.add(normalized.atoms_mol_L,part.atoms_mol_L,1)
        normalized.recipes[#normalized.recipes+1] = part.recipes[1]
      end
      stocks[name] = normalized
    end
  end
  util.fields(request.beaker, {additions=true,final_volume_L=true}, "beaker")
  util.list(request.beaker.additions, "Beaker additions")
  local beaker = {solute_atoms_mol={},volume_L=0, additions={},initial_solids={}}
  local addition_ids = {}
  for index, item in ipairs(request.beaker.additions) do
    util.fields(item, {kind=true,recipe=true,composition=true,concentration_mol_L=true,
      stock=true,volume_L=true,species=true,amount_mol=true,mass_g=true,id=true}, "addition")
    if item.id then
      assert(type(item.id) == "string" and not addition_ids[item.id], "Duplicate/invalid addition ID")
      addition_ids[item.id] = true
    end
    local entry = {kind=item.kind, id=item.id or tostring(index)}
    if item.kind == "solution" then
      assert(not item.species and not item.amount_mol and not item.mass_g, "Solution addition has material-only fields")
      entry.volume_L = util.number(item.volume_L, "Aliquot volume", true)
      entry.solution = liquid(db,{recipe=item.recipe,composition=item.composition,
        concentration_mol_L=item.concentration_mol_L,stock=item.stock},stocks)
      util.add(beaker.solute_atoms_mol,entry.solution.atoms_mol_L,entry.volume_L)
      beaker.volume_L = beaker.volume_L + entry.volume_L
    elseif item.kind == "solute" then
      assert(not item.recipe and not item.composition and not item.stock and not item.volume_L
        and not item.concentration_mol_L, "Direct solute addition has solution-only fields")
      assert((item.amount_mol ~= nil) ~= (item.mass_g ~= nil), "Specify exactly one of amount_mol or mass_g")
      local row = db.get(item.species)
      assert(row.status == "structurally-valid", "Quarantined introduced material: " .. row.id)
      assert(row.phase == "solid", "Element-inventory direct additions require a known solid phase; no gas-transfer model")
      entry.species = row.id
      entry.amount_mol = item.amount_mol and util.number(item.amount_mol, "Solute amount")
        or util.number(item.mass_g, "Solute mass") / row.molar_mass_g_mol
      util.number(entry.amount_mol, "Converted solute amount")
      util.add(beaker.solute_atoms_mol,row.atoms,entry.amount_mol)
      if entry.amount_mol > 0 then
        beaker.initial_solids[row.id] = (beaker.initial_solids[row.id] or 0) + entry.amount_mol
      end
    elseif item.kind == "water" then
      util.fields(item, {kind=true,volume_L=true,id=true}, "water addition")
      entry.volume_L = util.number(item.volume_L, "Water volume")
      beaker.volume_L = beaker.volume_L + entry.volume_L
    else
      error("Unknown addition kind: " .. tostring(item.kind))
    end
    beaker.additions[#beaker.additions+1] = entry
  end
  if request.beaker.final_volume_L ~= nil then
    local final = util.number(request.beaker.final_volume_L,"Final preparation volume",true)
    local slack = 1e-12*math.max(final,beaker.volume_L)
    assert(final + slack >= beaker.volume_L, "Final volume is smaller than the liquid additions")
    beaker.makeup_water_L = math.max(0, final-beaker.volume_L)
    beaker.volume_L = final
  end
  util.number(beaker.volume_L,"Initial aqueous volume",true)
  return {schema_version=1,model=request.model,temperature_K=temperature,
    volume_max_L=max_volume,beaker=beaker,burette=liquid(db,request.burette,stocks),
    volume_model="additive", solvent="water",solvent_amount="not-evaluated"}
end

function M.at(prepared, volume_L)
  util.number(volume_L,"Delivered volume")
  assert(volume_L <= prepared.volume_max_L, "Delivered volume outside declared range")
  local atoms
  if prepared.beaker.solute_atoms_mol then
    atoms = util.copy(prepared.beaker.solute_atoms_mol)
    util.add(atoms,prepared.burette.atoms_mol_L,volume_L)
  end
  local total_volume = util.number(prepared.beaker.volume_L+volume_L,"Combined aqueous volume",true)
  return {solute_atoms_mol=atoms,volume_L=total_volume,
    delivered_volume_L=volume_L, solvent_amount="not-evaluated"}
end

return M
