-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Default common equilibrium workflow, with explicit compatibility routes.
local acidbase=require('luatitration-acidbase')
local solids=require('luatitration-solids')
local redox=require('luatitration-redox')
local M={}
local function backend(model)
 if model=='redox-couples' then return redox end
 if model=='acid-base' then return acidbase end
 assert(model==nil or model=='equilibrium' or model=='complex-solid' or model=='molal-solid' or model=='dozzzaqueux','Unknown calculation model: '..tostring(model))
 return solids
end
-- Copy a preparation request and compile a source-bound inspected snapshot.
-- Numeric request fields carry explicit units in their names (L, mol/L, kg/L).
-- Reviewed selection is checked before a snapshot is returned; neither the
-- caller's request nor its catalogue is modified. Unsupported physics fails.
function M.inspect(db,request)
 local util=require('luatitration-util');local raw=util.copy(request)
 raw.model=raw.model or 'equilibrium'
 if raw.model=='equilibrium' then
  assert(raw.activity_model==nil or raw.activity_model=='ideal' or raw.activity_model=='debye-huckel',
   'Unknown activity model: '..tostring(raw.activity_model))
 end
 if raw.model=='equilibrium' and raw.activity_model=='debye-huckel' then
  assert(raw.phases==nil or raw.phases=='aqueous' or raw.phases=='aqueous-solid','Unknown phase policy')
  raw.phases=nil;raw.model='acid-base'
 end
 local policy=raw.species_policy or 'all';local expected=raw.inventory_fingerprint
 raw.species_policy=nil;raw.inventory_fingerprint=nil
 assert(policy=='all' or policy=='reviewed','Species policy must be all or reviewed')
 assert(policy=='reviewed' or expected==nil,'Inventory fingerprint requires species policy=reviewed')
 if policy=='reviewed' then assert(type(expected)=='string' and expected~='','Reviewed policy requires an inventory fingerprint') end
 local s=backend(raw.model).inspect(db,raw)
 if policy=='reviewed' then
  local actual=require('luatitration-selection').describe(db,s).fingerprint
  assert(actual==expected,'Reviewed inventory changed; inspect and review again. Current fingerprint: '..actual)
 end
 return s
end
-- Verification rejects mutated snapshots or a different source. It does not
-- solve an equilibrium. check additionally validates the supplied stocks.
function M.verify(db,s) return backend(s.preparation.model).verify(db,s) end
function M.verify_result(db,c) return backend(c.inspection.preparation.model).verify_result(db,c) end
function M.check(db,s) return backend(s.preparation.model).check(db,s) end
-- v is delivered volume in litres, not total vessel volume. A point is a fresh
-- certified equilibrium result; failed solves never become interpolated data.
function M.point(db,s,v) return backend(s.preparation.model).point(db,s,v) end
-- Homogeneous titrant reference expressed for one litre, used by net extents.
function M.burette_point(db,s) return backend(s.preparation.model).burette_point(db,s) end
-- Return a new adaptive curve from a verified inspection and scoped options.
-- progress is an optional observer, deliberately outside scientific hashes;
-- dispatch and notifications must not change model equations or tolerances.
function M.calculate(db,s,options,progress)
 local util=require('luatitration-util')
 util.progress(progress,{stage='start'})
 local result=backend(s.preparation.model).calculate(db,s,options,progress)
 util.progress(progress,{stage='done',points=#result.points})
 return result
end
return M
