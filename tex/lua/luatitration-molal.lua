-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Explicit ideal-molal adapter for the reviewed, fixed-redox MINTEQ closure.
-- Source constants are unchanged; water activity is fixed at one. No engine I/O.
local util=require('luatitration-util')
local preparation=require('luatitration-preparation')
local M={catalogue='minteq-v4-silver-chloride-25C'}
local profiles={
 ['minteq-v4-iron-chromium-25C']='minteq-iron-chromium-fixed-ideal-molal-v1',
 ['minteq-v4-chromate-25C']='minteq-chromate-ideal-molal-v1',
 ['minteq-v4-barium-chromate-25C']='minteq-barium-chromate-ideal-molal-v1',

 ['minteq-v4-aluminium-hydroxide-25C']='minteq-aluminium-hydroxide-ideal-molal-v1',
 ['minteq-v4-barium-sulfate-25C']='minteq-barium-sulfate-ideal-molal-v1',
 ['minteq-v4-silver-chloride-25C']='minteq-silver-chloride-ideal-molal-v1',
 ['minteq-v4-silver-ammonia-25C']='minteq-silver-ammonia-ideal-molal-v1',
 ['minteq-v4-copper-hydroxide-25C']='minteq-copper-hydroxide-ideal-molal-v1',
 ['minteq-v4-calcium-carbonate-25C']='minteq-calcium-carbonate-ideal-molal-v1',
 ['minteq-v4-iron-hydroxide-25C']='minteq-iron-hydroxide-ideal-molal-v1',
 ['minteq-v4-iron-copper-25C']='minteq-iron-copper-ideal-molal-v1',
 ['minteq-v4-calcium-magnesium-edta-25C']='minteq-calcium-magnesium-edta-ideal-molal-v1',
}
function M.profile(db)
 -- Historical names preserve diagnostics; they do not grant compilation
 -- permission. The compiler validates the source's declared pool contract.
 return require('luatitration-network').compile(db,profiles[db.metadata().id])
end

-- Water loading is kg solvent per litre of solution, NOT solution density.
-- A supplied default applies to water/make-up and any liquid without an override.
-- Fixed solvent masses define this ideal-reservoir approximation; reaction water
-- does not change them. Volumes still determine analytical solute amounts.
function M.prepare(db,raw)
 local default=raw.solvent_kg_L;raw.solvent_kg_L=nil
 if default~=nil then util.number(default,'Default solvent kg/L',true) end
 local function loading(record)
  local value=record.solvent_kg_L;record.solvent_kg_L=nil
  if value==nil then value=default end
  return util.number(value,'Explicit solvent kg/L is required for every liquid',true)
 end
 local stock_loadings={}
 for name,stock in pairs(raw.stocks or {}) do stock_loadings[name]=loading(stock) end
 local function solution(record)
  if record.stock then
   assert(record.solvent_kg_L==nil,'A stock reference cannot override its solvent loading')
   return assert(stock_loadings[record.stock],'Unknown stock solvent loading')
  end
  return loading(record)
 end
 local rates={solution(raw.burette)};local mass=0;local added_volume=0
 for _,entry in ipairs(raw.beaker.additions) do
  if entry.kind=='solution' then
   local w=solution(entry);rates[#rates+1]=w
   mass=mass+w*util.number(entry.volume_L,'Aliquot volume',true);added_volume=added_volume+entry.volume_L
  elseif entry.kind=='solute' then
   local r=db.get(entry.species)
   assert(not r.hydration_water_mol,'Direct hydrated-solid additions are not qualified: '..r.id)
  elseif entry.kind=='water' then
   mass=mass+loading(entry)*util.number(entry.volume_L,'Water volume');added_volume=added_volume+entry.volume_L
  end
 end
 if raw.beaker.final_volume_L and raw.beaker.final_volume_L>added_volume then
  mass=mass+util.number(default,'Make-up water requires default solvent kg/L',true)*(raw.beaker.final_volume_L-added_volume)
 end
 local prepared=preparation.normalize(db,raw)
 util.number(mass,'Initial solvent mass',true)
 local solvent={initial_kg=mass,burette_kg_L=rates[1],liquid_kg_L=rates,
  model='fixed solvent inventories; no reaction-water correction'}
 prepared.solvent_amount='explicit fixed mass';prepared.solvent_mass=util.copy(solvent)
 return prepared,solvent
end
return M
