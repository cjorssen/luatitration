-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Engine adapter: fixed Lua entry points read unexpanded macro replacement text.
-- Module ownership is process-wide; scientific snapshots remain immutable and
-- independent of this loader state. All modules belong to the selected bridge.
-- The TeX entry passes its own directory as a chunk argument. Restricted
-- LuaTeX deliberately removes debug.getinfo; no debug API is required here.
local tex_directory = assert(..., 'luatitration bridge requires its selected TeX directory')
local directory = tex_directory .. '/lua'
local function find(name)
 local path = directory .. '/' .. name
 local file, reason = io.open(path, 'rb')
 assert(file, 'Incomplete selected luatitration installation: ' .. path .. ': ' .. tostring(reason))
 file:close()
 return path
end
local function bind(name)
 assert(not package.loaded[name], 'luatitration refuses an already loaded module: ' .. name)
 local path = find(name .. '.lua')
 package.preload[name] = function() return dofile(path) end
end
-- Check the complete component set before loading any scientific module. A
-- foreign package.preload entry is replaced, never used as a fallback.
bind('luatitration')
bind('luatitration-protocol')
bind('luatitration-sources')
local sources=require('luatitration-sources')
assert(type(sources)=='table' and type(sources.edition)=='string'
 and type(sources.catalogues)=='table', 'Invalid luatitration source registry')
assert(sources.catalogues['dozzzaqueux-153']=='dozzzaqueux',
 'The selected luatitration installation must include its default source')
-- Copy the registry before exposing the Lua bridge: later user mutation of a
-- require() result must not admit an unbound catalogue from another tree.
local source_names,seen,catalogue_modules={},{},{}
local edition=sources.edition
for id,suffix in pairs(sources.catalogues) do
 assert(type(id)=='string' and type(suffix)=='string'
  and suffix:match('^[a-z0-9][a-z0-9%-]*$') and not seen[suffix],
  'Invalid or duplicate luatitration source module')
 seen[suffix]=true;source_names[#source_names+1]=suffix;catalogue_modules[id]=suffix
end
table.sort(source_names)
for _,suffix in ipairs(source_names) do bind('luatitration-data-'..suffix) end
for _,suffix in ipairs({'upstream','reactions','reaction-tex','controlled','phase-search','progress','network','peroxide','iron-chromium','ascorbate','util','database','preparation','inventory','observables','iodometry','redox','acidbase-families','acidbase','equilibrium','molal','legacy','chemistry','solids','calculation','selection','units'}) do
 local name='luatitration-'..suffix
 bind(name)
end
local util=require('luatitration-util')
local databases={}
local function catalogue(id)
 local suffix=assert(catalogue_modules[id],
  'Data source is not included in this luatitration installation ('..edition..'): '..tostring(id))
 if not databases[id] then
  local data=require('luatitration-data-'..suffix)
  assert(data.id==id, 'Catalogue identity differs from the selected source registry: '..id)
  databases[id]=require('luatitration-database').new(data)
 end
 return databases[id]
end
local ab=require('luatitration-calculation')
local units=require('luatitration-units')
local obs=require('luatitration-observables')
local selection=require('luatitration-selection')
local protocol=require('luatitration-protocol')
local M={version='0.5.0'}
-- Only fixed sibling filenames are emitted. Catcode -2 prevents spaces and
-- special filename characters from becoming TeX control sequences or groups.
local reaction_file = tex_directory .. '/luatitration-reactions.tex'
do
 local file = assert(io.open(reaction_file, 'rb'),
  'Incomplete selected luatitration installation: ' .. reaction_file)
 file:close()
end
function M.input_reactions()
 tex.sprint('\\input{')
 tex.sprint(-2, reaction_file)
 tex.sprint('}')
end
local registry,drafts={},{}
local function read(name) return token.get_macro('luatitration'..name) or '' end
local function set(name,value) token.set_macro('luatitration'..name,tostring(value)) end
local function report(e) tex.error('luatitration: '..tostring(e),{'No snapshot or name was changed. Check the declared model and inputs.'}) end
local function guarded(fn)
 local ok,e=pcall(fn)
 if not ok then if drafts[#drafts] then drafts[#drafts].invalid=true end;report(e) end
end
local function optional(text,dimension) if text=='' then return nil end;return units.parse(text,dimension) end
local function namehash(name)
 name=name:match('^%s*(.-)%s*$');assert(name~='','A nonempty titration name is required')
 return util.sha256(name)
end
local function publish(entry,name)
 local hash=namehash(name)
 registry[#registry+1]=util.copy(entry)
 set('result',#registry);set('namehash',hash)
end
local function resolve(name)
 local lookup=name or read('lookupname')
 local h=tonumber(token.get_macro('luatitrationnamed'..namehash(lookup)))
 assert(h and registry[h],'Unknown titration name: '..lookup)
 return h,registry[h]
end
function M.get(handle) return util.copy(assert(registry[tonumber(handle)],'Unknown titration handle')) end
function M.begin() set('namehash','');drafts[#drafts+1]={beaker={additions={}},burette=nil};set('result','') end
function M.invalidate() if drafts[#drafts] then drafts[#drafts].invalid=true end end
function M.vessel()
 local d=assert(drafts[#drafts],'A preparation block requires a declaration')
 if read('vessel')=='beaker' then d.beaker={additions={}} else d.burette=nil end
end
function M.address()
 set('recordvalid','0')
 guarded(function()
  local vessel,kind,id=read('address'):match('^/pgfplots/titration/(%a+)/([^/]+)/(.+)$')
  assert((vessel=='beaker' or vessel=='burette') and (kind=='solution' or kind=='solute'),'Unknown preparation key: '..read('address'))
  set('vessel',vessel);set('kind',kind);set('identity',id);set('recordvalid','1')
  drafts[#drafts].composition=nil
 end)
end
function M.component()
 guarded(function()
  local d=drafts[#drafts];d.composition=d.composition or {}
  local id=read('component');assert(not d.composition[id],'Repeated composition key: '..id)
  d.composition[id]=units.parse(read('coefficient'),'number')
 end)
end
function M.add()
 guarded(function()
  local d=drafts[#drafts];local item={kind=read('kind')}
  if item.kind=='solute' then
   assert(read('concentration')=='' and read('volume')=='' and read('materialsolvent')=='' and not d.composition,'Direct solute has solution-only fields')
   item.species=read('identity');item.mass_g=optional(read('mass'),'mass');item.amount_mol=optional(read('amount'),'amount')
   assert(read('vessel')=='beaker','A burette requires a prepared solution')
  else
   assert(read('mass')=='' and read('amount')=='','Solution has direct-solute fields')
   item.recipe=read('identity');item.concentration_mol_L=units.parse(read('concentration'),'concentration')
   item.composition=d.composition;item.solvent_kg_L=optional(read('materialsolvent'),'solvent_loading')
  end
  if read('vessel')=='beaker' then
   if item.kind=='solution' then item.volume_L=units.parse(read('volume'),'volume') end
   d.beaker.additions[#d.beaker.additions+1]=item
  else
   assert(not d.burette,'The burette accepts exactly one solution record')
   assert(read('volume')=='','Burette solution volume is specified by volume max')
   item.kind=nil;d.burette=item
  end
 end)
end
function M.water()
 guarded(function() local d=drafts[#drafts];d.beaker.additions[#d.beaker.additions+1]={kind='water',volume_L=units.parse(read('water'),'volume')} end)
end
function M.dilute()
 guarded(function() drafts[#drafts].beaker.final_volume_L=units.parse(read('diluteto'),'volume') end)
end
function M.transfer()
 guarded(function()
  local _,old=resolve();assert(old.prepared,'beaker/from requires a physical preparation')
  local d=assert(drafts[#drafts]);assert(not d.beaker.transfer,'Only one beaker/from is allowed; add prepared solutions normally')
  d.beaker.transfer=protocol.transfer(catalogue(old.data_source),old.prepared)
 end)
end
local function species_list(value)
 if value=='' then return nil end
 local list={}
 for name in (value..','):gmatch('(.-),') do
  name=name:match('^%s*(.-)%s*$');assert(name~='','Empty species-list entry')
  list[#list+1]=name
 end
 return list
end
local function inventory_logger(db)
 return function(s) texio.write_nl('log',selection.report(db,s)) end
end
local function calculate(db,s,options,mode)
 return require('luatitration-progress').run(function(observer)
  return ab.calculate(db,s,options,observer)
 end,mode or 'bar',function(line) texio.write_nl('term',line) end,os.clock)
end
local function build(db,request,sampling,mode)
 local s=ab.inspect(db,request)
 inventory_logger(db)(s)
 return {stage='calculated',calculation=calculate(db,s,sampling,mode),inspection=s,sampling=sampling,request=util.copy(request)}
end
function M.finish()
 local d=table.remove(drafts);set('result','')
 if d.invalid then return end
 guarded(function()
  d.invalid=nil;d.composition=nil
  local progress=read('progress');assert(progress=='bar' or progress=='off','Progress must be bar or off')
  if read('mode')=='prepare' then
   assert(read('volumemax')=='' and not d.burette,'Prepare has no burette or volume max')
  else d.volume_max_L=units.parse(read('volumemax'),'volume') end
  d.temperature_K=units.parse(read('temperature'),'temperature');d.redox=read('redox')
  local source=read('datasource');local db=catalogue(source)
  d.model=read('model');d.activity_model=read('activitymodel')
  d.solvent_kg_L=optional(read('solventloading'),'solvent_loading')
  local search=read('phasesearch');local limit=units.parse(read('phasesearchlimit'),'number')
  if search~='auto' then d.phase_search=search end
  if limit~=4096 then d.phase_search_limit=limit end
  local continuation=read('solvercontinuation')
  assert(continuation=='auto' or continuation=='off','Solver continuation must be auto or off')
  if continuation~='auto' then d.solver_continuation=continuation end
  if d.model=='equilibrium' or d.model=='dozzzaqueux' then d.phases=read('phases')
  else assert(read('phases')=='aqueous-solid','Phase policy requires the default equilibrium model') end
  if d.model=='redox-couples' or (d.model=='equilibrium' and d.redox=='on') then d.reference_potential_V=optional(read('referencepotential'),'potential')
  else assert(read('referencepotential')=='','Reference potential requires reviewed redox chemistry') end
  d.exclude_species=species_list(read('excluded'));d.only_species=species_list(read('onlyspecies'))
  d.species_policy=read('speciespolicy')
  if read('inventoryfingerprint')~='' then d.inventory_fingerprint=read('inventoryfingerprint') end
  d.constants={pKw=optional(read('pkw'),'number'),pKa={acetate=optional(read('pkaacetate'),'number'),ammonia=optional(read('pkaammonia'),'number')}}
  local parameters={['disulfide pKa 1']=optional(read('disulfidepkaone'),'number'),
   ['disulfide pKa 2']=optional(read('disulfidepkatwo'),'number'),
   ['thiol iodine log K']=optional(read('thioliodinelogk'),'number')}
  if next(parameters) then d.constants.parameters=parameters end
  for _,family in ipairs({'lactate','benzoate','methacrylate'}) do
   d.constants.pKa[family]=optional(read('pka'..family),'number')
  end
  for family,n in pairs({carbonate=2,phosphate=3,glycine=2,phthalate=2,sulfate=2}) do
   local values={}
   for i=1,n do values[i]=optional(read('pka'..family..string.char(96+i)),'number') end
   if next(values) then d.constants.pKa[family]=values end
  end
  local sampling={samples=units.parse(read('samples'),'number'),pH_tolerance=units.parse(read('phtolerance'),'number'),max_points=units.parse(read('maxpoints'),'number')}
  if d.model=='dozzzaqueux' or d.model=='complex-solid' or d.model=='molal-solid' or (d.model=='equilibrium' and d.activity_model=='ideal') then
   sampling.quantity_tolerance=units.parse(read('quantitytolerance'),'number')
   sampling.phase_volume_tolerance_L=units.parse(read('phasevolumetolerance'),'volume')
  end
  if d.model=='dozzzaqueux' or d.model=='redox-couples' or (d.model=='equilibrium' and d.redox=='on') then sampling.potential_tolerance_V=units.parse(read('potentialtolerance'),'potential') end
  local resolution=units.parse(read('samplingresolution'),'volume')
  if resolution~=0 then sampling.sampling_resolution_L=resolution end
  local entry
  if read('mode')=='prepare' then
   local s=protocol.prepare(db,d,inventory_logger(db))
   entry={stage='prepared',prepared=s,inspection=s.inspection,request=d}
  elseif read('mode')=='build' then entry=build(db,d,sampling,progress)
  else ab.inspect(db,d);entry={stage='declared',request=d,sampling=sampling} end
  entry.progress=progress;entry.data_source=source
  publish(entry,read('name'))
 end)
end
function M.product()
 guarded(function()
  local d=assert(drafts[#drafts]);d.products=d.products or {}
  local name=read('component');assert(not d.products[name],'Duplicate product recipe')
  d.products[name]=units.parse(read('coefficient'),'number')
 end)
end
function M.sample_atom()
 guarded(function()
  local d=assert(drafts[#drafts]);d.sample_atoms=d.sample_atoms or {}
  local atom=read('component');assert(not d.sample_atoms[atom],'Duplicate external sample atom')
  d.sample_atoms[atom]=units.parse(read('coefficient'),'number')
 end)
end
function M.solid_product()
 guarded(function()
  local d=assert(drafts[#drafts]);d.solid_products=d.solid_products or {}
  local name=read('component');assert(not d.solid_products[name],'Duplicate solid product')
  d.solid_products[name]=units.parse(read('coefficient'),'number')
 end)
end
function M.consumed_reagent()
 guarded(function()
  local d=assert(drafts[#drafts]);d.consumes=d.consumes or {}
  local name=read('component');assert(not d.consumes[name],'Duplicate consumed reagent recipe')
  d.consumes[name]=units.parse(read('coefficient'),'number')
 end)
end
function M.protocol_step()
 local d=table.remove(drafts);set('result','');set('namehash','');set('secondresult','');set('secondhash','')
 if d.invalid then return end
 guarded(function()
  local _,old=resolve();local db=catalogue(old.data_source)
  local s=assert(old.prepared,'Protocol step requires a physical preparation')
  local first,second;local op=read('operation')
  local name,other=read('name'),read('secondname')
  local hash=namehash(name);local otherhash=other~='' and namehash(other) or nil
  assert(not otherhash or otherhash~=hash,'Protocol outputs need distinct names')
  if op=='aliquot' then
   assert(otherhash,'Aliquot requires a named remainder')
   first,second=protocol.aliquot(db,s,units.parse(read('volume'),'volume'),inventory_logger(db))
  elseif op=='separate' then
   assert(otherhash,'Separation requires named liquid and solid outputs')
   first,second=protocol.separate(db,s)
  elseif op=='conversion' then
   assert(not otherhash,'Conversion has one output')
   assert(read('yield')~='','Conversion requires an explicit yield between zero and one')
   assert(read('volume')~='','Conversion requires an explicit added volume, including zero')
   first=protocol.convert(db,s,{sample=read('sample'),amount_mol=units.parse(read('amount'),'amount'),
    yield=units.parse(read('yield'),'number'),products=d.products,solid_products=d.solid_products,consumes=d.consumes,sample_atoms=d.sample_atoms,
    added_volume_L=units.parse(read('volume'),'volume'),solvent_kg_L=optional(read('materialsolvent'),'solvent_loading')},inventory_logger(db))
  else error('Unknown physical protocol operation') end
  local function entry(x)
   return {stage=x.stage,prepared=x,inspection=x.inspection,data_source=old.data_source,
    request=x.inspection and util.copy(x.settings) or nil}
  end
  -- Validate both outputs before publishing either alias. TeX commits the pair
  -- in the caller's group only after all computations and name checks succeed.
  if second then
   publish(entry(second),other);set('secondresult',read('result'));set('secondhash',read('namehash'))
  end
  publish(entry(first),name)
 end)
end
function M.advance()
 set('result','');set('namehash','')
 guarded(function()
  local _,old=resolve();local db=catalogue(old.data_source);local op=read('operation');local entry
  if op=='inspect' then
   assert(old.stage=='declared','Inspect requires a declared titration')
   entry={stage='inspected',inspection=ab.inspect(db,old.request),sampling=old.sampling,request=util.copy(old.request),progress=old.progress}
  elseif op=='check' then
   assert(old.stage=='inspected','Check requires an inspected titration')
   texio.write_nl('log',selection.report(db,old.inspection));ab.check(db,old.inspection)
   entry=util.copy(old);entry.stage='checked'
  elseif op=='calculate' then
   assert(old.stage=='checked','Calculate requires a checked titration')
   texio.write_nl('log',selection.report(db,old.inspection))
   entry=util.copy(old);entry.stage='calculated';entry.calculation=calculate(db,old.inspection,old.sampling,old.progress)
  else error('Unknown operation') end
  entry.data_source=old.data_source
  publish(entry,read('lookupname'))
 end)
end
function M.lookup() set('result','');guarded(function() local h=resolve();set('result',h) end) end
local function emit_data(path,value)
 -- Catcode -2 turns arbitrary labels into inert character tokens, including
 -- braces, percent, backslashes and charge markers. Only library paths execute.
 tex.sprint('\\pgfkeyssetvalue{'..path..'}{');tex.sprint(-2,tostring(value));tex.sprint('}')
end
function M.export()
 local h=tonumber(read('result'));local e=assert(registry[h]);local db=catalogue(e.data_source);local data={stage=e.stage,['data source']=e.data_source}
 if e.inspection then
  data['candidate count']=#e.inspection.candidates;data['model']=e.inspection.preparation.model;data.redox=e.inspection.profile.redox;data['activity model']=e.inspection.profile.activity_model;data.fingerprint=e.inspection.fingerprint
  data['chemical network']=e.inspection.profile.id
  data['equilibrium method']=e.inspection.profile.equilibrium_method or 'specialized compatibility solver'
  data.phases=e.inspection.profile.phases or 'aqueous'
 end
 if e.calculation then
  local pts=e.calculation.points;data['point count']=#pts;data['initial pH']=pts[1].pH;data['final pH']=pts[#pts].pH
  data.fingerprint=e.calculation.fingerprint
  data['phase event count']=#(e.calculation.phase_events or {})
  data['unresolved interval count']=#(e.calculation.unresolved_intervals or {})
  for i,interval in ipairs(e.calculation.unresolved_intervals or {}) do
   data['unresolved interval/'..i..'/lower volume']=interval.lower_volume_L
   data['unresolved interval/'..i..'/upper volume']=interval.upper_volume_L
   texio.write_nl('term and log',string.format('luatitration: unresolved interpolation in [%.12g, %.12g] L; certified points, requested interpolation tolerances not met',interval.lower_volume_L,interval.upper_volume_L))
  end
 end
 if e.observation then
  local o=e.observation;data['observation/method']=o.method
  data['observation/fingerprint']=o.fingerprint;data['observation/scope']=o.scope
  if o.method=='threshold' then
   data['observation/status']=o.status;data['observation/crossing count']=#o.crossings
   data['observation/unresolved count']=#o.unresolved;data['observation/unit']=o.y_unit
   data['observation/threshold']=o.options.threshold;data['observation/calibration']=o.options.calibration
   for i,r in ipairs(o.crossings) do
    for _,pair in ipairs({{'lower volume','lower_volume_L'},{'upper volume','upper_volume_L'},
     {'lower bias','bias_lower_L'},{'upper bias','bias_upper_L'},{'direction','direction'},{'status','status'}}) do
     data['observation/crossing/'..i..'/'..pair[1]]=r[pair[2]]
    end
   end
   for i,r in ipairs(o.unresolved) do
    data['observation/unresolved/'..i..'/lower volume']=r.lower_volume_L
    data['observation/unresolved/'..i..'/upper volume']=r.upper_volume_L
    data['observation/unresolved/'..i..'/reason']=r.reason
   end
  else
   data['observation/equivalence volume']=o.equivalence_volume_L
   data['observation/slope']=o.slope;data['observation/intercept']=o.intercept_L
   data['observation/r squared']=o.r_squared;data['observation/sample count']=o.samples
  end
 end
 local path='/pgfplots/titration/data/'..h..'/'
 local material=e.prepared or (e.request and e.request.beaker and e.request.beaker.transfer)
 if material then
  local s=material;data['preparation fingerprint']=s.fingerprint
  local inspection=e.inspection
  data['volume']=inspection and inspection.preparation.beaker.volume_L or s.volume_L
  data['protocol step count']=#s.history;data['material count']=#s.components
  data['preparation redox']=s.reaction_contract and s.reaction_contract.redox or 'off'
  data['solvent mass']=(inspection and inspection.solvent and inspection.solvent.initial_kg)
   or s.solvent_mass_kg or 'not tracked in molar model'
  if s.point then data['initial pH']=s.point.pH end
  for i,id in ipairs(s.components) do
   emit_data(path..'material/'..i..'/component',id)
   local amount=inspection and inspection.initial_mol[i] or s.amounts_mol[i]
   emit_data(path..'material/'..i..'/amount',amount)
   if id=='reduced' or id=='oxidized' then data[id..' inventory']=amount end
  end
  if e.prepared then
   data['solid count']=#util.keys(s.solids_mol)
   for i,id in ipairs(util.keys(s.solids_mol)) do
    emit_data(path..'solid/'..i..'/species',db.label(id));emit_data(path..'solid/'..i..'/amount',s.solids_mol[id])
   end
  end
  for i,step in ipairs(s.history) do
   emit_data(path..'protocol/'..i..'/operation',step.operation)
   emit_data(path..'protocol/'..i..'/record',util.canonical(step))
   for _,key in ipairs({'sample','sample_amount_mol','yield','unrecovered_sample_mol','added_volume_L','fraction'}) do
    if step[key]~=nil then emit_data(path..'protocol/'..i..'/'..key,step[key]) end
   end
   texio.write_nl('log','luatitration protocol: '..step.operation..'; '..(step.assumption or 'conserved reaction pools'))
   if step.sample then
    if step.sample_atoms then
     local composition={}
     for _,atom in ipairs(util.keys(step.sample_atoms)) do
      composition[#composition+1]=string.format('%s=%.17g',atom,step.sample_atoms[atom])
     end
     texio.write_nl('log','luatitration atomic conversion: neutral sample atoms {'..table.concat(composition,', ')..'}'..
      '; reaction water '..tostring(step.reaction_water_mol)..' mol; H-2O inventory '..tostring(step.sample_hydrogen_excess_mol)..' mol.')
    end
    texio.write_nl('log',string.format('luatitration conversion: %s; sample %.12g mol; yield %.12g; unrecovered %.12g mol; added volume %.12g L.',
     step.sample,step.sample_amount_mol,step.yield,step.unrecovered_sample_mol,step.added_volume_L))
    for _,recipe in ipairs(util.keys(step.product_formula_units_mol)) do
     texio.write_nl('log',string.format('luatitration delivered product: %s %.12g mol formula units.',recipe,step.product_formula_units_mol[recipe]))
    end
    for _,id in ipairs(util.keys(step.solid_product_formula_units_mol or {})) do
     texio.write_nl('log',string.format('luatitration delivered solid product: %s %.12g mol formula units.',
      id,step.solid_product_formula_units_mol[id]))
    end
    for _,recipe in ipairs(util.keys(step.consumed_formula_units_mol or {})) do
     texio.write_nl('log',string.format('luatitration consumed reagent: %s %.12g mol formula units.',
      recipe,step.consumed_formula_units_mol[recipe]))
    end
   end
  end
 end
 if e.inspection then
  if e.inspection.preparation.model=='equilibrium' or e.inspection.preparation.model=='dozzzaqueux' then
   texio.write_nl('log','luatitration: '..e.inspection.profile.equilibrium_method..'; '..e.inspection.profile.id)
   for _,note in ipairs(e.inspection.limitations) do texio.write_nl('log','luatitration scope: '..note) end
  end
  local review=selection.describe(db,e.inspection)
  data['inventory count']=#review.rows;data['excluded count']=review.excluded
  data['inventory fingerprint']=review.fingerprint
  data['inventory scope']=review.scope;data['definition count']=#review.definitions
  for i,row in ipairs(review.definitions) do
   emit_data(path..'definition/'..i..'/species',row.species)
   emit_data(path..'definition/'..i..'/phase',row.phase)
   emit_data(path..'definition/'..i..'/source lines',table.concat(row.source_lines,','))
  end
  data['species policy']=e.request and e.request.species_policy or 'all'
  for i,row in ipairs(review.rows) do
   for _,key in ipairs({'species','phase','status','reason','support','required'}) do emit_data(path..'inventory/'..i..'/'..key,row[key]) end
   emit_data(path..'inventory/'..i..'/source lines',table.concat(row.source_lines,','))
   if row.source_reference then
    local reference=row.source_reference
    emit_data(path..'inventory/'..i..'/source reference',reference.doi or
     (reference.association and reference.association.doi) or reference.url or util.canonical(reference))
   end
  end
  texio.write_nl('log','luatitration: inventory fingerprint: '..review.fingerprint)
 end
 if e.comparison then
  local c=e.comparison
  for key,value in pairs({['probe count']=c.probe_count,['max pH difference']=c.max_pH_difference,
   ['max concentration difference']=c.max_concentration_difference_mol_L,
   ['max solid amount difference']=c.max_solid_amount_difference_mol,
   ['max aqueous amount difference']=c.max_aqueous_amount_difference_mol,
   ['phase presence differences']=c.phase_presence_differences,['phase event count']=#c.phase_events,
   ['species count']=#c.species}) do
   emit_data(path..'comparison/'..key,value)
  end
  for i,event in ipairs(c.phase_events) do
   local ep=path..'comparison/event/'..i..'/'
   emit_data(ep..'species',db.label(event.species))
   for _,key in ipairs({'kind','status'}) do emit_data(ep..key,event[key]) end
   if event.shift_lower_L then
    emit_data(ep..'shift lower',event.shift_lower_L);emit_data(ep..'shift upper',event.shift_upper_L)
   end
   for _,side in ipairs({'reference','alternative'}) do if event[side] then
    emit_data(ep..side..' lower',event[side].lower_volume_L)
    emit_data(ep..side..' upper',event[side].upper_volume_L)
   end end
  end
  for i,row in ipairs(c.species) do
   local sp=path..'comparison/species/'..i..'/'
   emit_data(sp..'species',db.label(row.id));emit_data(sp..'phase',row.phase)
   emit_data(sp..'max difference',row.max_difference);emit_data(sp..'volume',row.volume_L)
  end
  texio.write_nl('log',string.format('luatitration simplification: %d probes; max pH change %.8g; max solid amount change %.8g mol; %d phase-presence differences.',c.probe_count,c.max_pH_difference,c.max_solid_amount_difference_mol,c.phase_presence_differences))
  for _,event in ipairs(c.phase_events) do
   texio.write_nl('log','luatitration phase comparison: '..db.label(event.species)..' '..event.kind..' '..event.status..
    (event.shift_lower_L and string.format('; shift [%.12g, %.12g] L',event.shift_lower_L,event.shift_upper_L) or ''))
  end
  texio.write_nl('log','luatitration simplification scope: '..c.scope)
 end
 if M.export_reactions then M.export_reactions(e,data) end
 for _,key in ipairs(util.keys(data)) do emit_data(path..key,data[key]) end
 texio.write_nl('log','luatitration: handle '..h..', '..e.stage..', '..(e.inspection and e.inspection.profile.id or 'declared')..', redox '..(e.inspection and e.inspection.profile.redox or 'undeclared'))
 if e.inspection then
  for _,note in ipairs(db.metadata().review_limitations or {}) do texio.write_nl('log','luatitration source limitation: '..note) end
  local names={};for _,id in ipairs(e.inspection.candidates) do names[#names+1]=db.label(id) end
  texio.write_nl('log','luatitration: candidates: '..table.concat(names,', '))
  if e.inspection.excluded_species and #e.inspection.excluded_species>0 then texio.write_nl('log','luatitration: excluded by selection: '..table.concat(e.inspection.excluded_species,', ')) end
  if e.calculation then for _,event in ipairs(e.calculation.phase_events or {}) do
   texio.write_nl('log',string.format('luatitration: %s %s in [%.12g, %.12g] L',db.label(event.species),event.kind,event.lower_volume_L,event.upper_volume_L))
  end end
 end
end
function M.report()
 guarded(function()
  local _,e=resolve();local db=catalogue(e.data_source);assert(e.inspection,'Report requires an inspected or calculated titration')
  texio.write_nl('log','luatitration inventory report:\n'..obs.report(db,e.inspection))
  texio.write_nl('log',selection.report(db,e.inspection,e.calculation))
  if e.observation then texio.write_nl('log','luatitration observation: '..util.canonical(e.observation)) end
  for _,r in ipairs(selection.describe(db,e.inspection).rows) do
   texio.write_nl('log',r.species..': '..r.status..'; '..r.reason..'; '..r.support)
  end
 end)
end
function M.begin_trial()
 drafts[#drafts+1]={trial=true};set('result','');set('namehash','')
end
function M.simplify()
 local d=table.remove(drafts);if d.invalid then return end
 guarded(function()
  local _,old=resolve();assert(old.stage=='calculated','Simplification requires a calculated reference')
  assert(read('name'):match('^%s*(.-)%s*$')~=read('lookupname'):match('^%s*(.-)%s*$'),
   'Give the trial a different name to preserve the reference')
  local db=catalogue(old.data_source)
  local entry=selection.simplify(db,old.calculation,old.request,species_list(read('excluded')) or {},
   {samples=units.parse(read('comparisonsamples'),'number')},
   inventory_logger(db))
  entry.stage='calculated';entry.data_source=old.data_source;entry.sampling=util.copy(old.sampling)
  publish(entry,read('name'))
 end)
end
-- Observations do not mutate a trajectory or install a chemical constraint.
function M.observe()
 local draft=table.remove(drafts);if draft.invalid then return end
 guarded(function()
  local _,old=resolve();assert(old.stage=='calculated','Observation requires a calculated titration')
  assert(read('name'):match('%S'),'Observation requires a new name')
  assert(read('name'):match('^%s*(.-)%s*$')~=read('lookupname'):match('^%s*(.-)%s*$'),
   'Give the observation a different name to preserve the reference')
  local db=catalogue(old.data_source);local entry=util.copy(old)
  local method=read('observationmethod')
  if method=='threshold' then
   assert(read('granbranch')=='' and read('lowerfitvolume')=='' and read('upperfitvolume')=='','Gran options require method=gran')
   entry.observation=obs.endpoint(db,old.calculation,{quantity=read('quantity'),species=read('species'),y_unit=read('yunit'),
    observation={threshold=units.parse(read('threshold'),'number'),direction=read('direction'),calibration=read('calibration'),
     volume_tolerance_L=units.parse(read('observationtolerance'),'volume'),max_evaluations=units.parse(read('observationbudget'),'number'),
     reference_volume_L=optional(read('referencevolume'),'volume')}})
  elseif method=='gran' then
   assert(read('direction')=='either' and read('observationbudget')=='1000' and read('observationtolerance')=='0.00001 mL' and read('quantity')=='pH' and read('threshold')=='' and read('calibration')=='' and read('referencevolume')=='' and read('yunit')=='' and read('species')=='',
    'Threshold-specific options are not valid for method=gran')
   entry.observation=obs.gran_fit(db,old.calculation,{branch=read('granbranch'),
    lower_volume_L=units.parse(read('lowerfitvolume'),'volume'),upper_volume_L=units.parse(read('upperfitvolume'),'volume')})
  else error('Observation method must be threshold or gran') end
  texio.write_nl('log','luatitration observation: '..util.canonical(entry.observation))
  publish(entry,read('name'))
 end)
end
local plot_conductivities,plot_invalid={},false
function M.begin_plot() plot_conductivities={};plot_invalid=false end
function M.conductivity()
 local ok,e=pcall(function()
  local id=read('component');assert(not plot_conductivities[id],'Duplicate conductivity override')
  plot_conductivities[id]=units.parse(read('coefficient'),'conductivity_molar')
 end)
 if not ok then plot_invalid=true;report(e) end
end
function M.coordinates()
 set('coordinates','');set('plotvalid','0')
 if plot_invalid then return end
 guarded(function()
  local h,e=resolve();local db=catalogue(e.data_source)
  if read('plotkind')~='curve' or read('reactionanalysisname')~='' then
   assert(read('electrodestandard')=='' and read('electrodereference')=='' and read('electrodepotential')=='',
    'Reaction views do not accept electrode settings')
   return M.reaction_coordinates(h,e)
  end
  assert(e.stage=='calculated','Plotting requires a calculated titration')
  local special=read('quantity')
  if special=='threshold brackets' or special=='gran fit' then
   local o=assert(e.observation,'This plot requires a named observation')
   assert(read('electrodestandard')=='' and read('electrodereference')=='' and read('electrodepotential')=='' and read('derivative')=='0' and read('species')=='' and next(plot_conductivities)==nil,'Observation view does not accept electrode settings, species, derivative or conductivities')
   local scale=assert(({L=1,mL=1000,uL=1e6})[read('xunit')],'Unsupported x unit')
   local out={}
   local function point(x,y) out[#out+1]='('..string.format('%.17g',x*scale)..','..string.format('%.17g',y)..')' end
   if special=='threshold brackets' then
    assert(o.method=='threshold','Threshold bracket view requires a threshold observation')
    assert(read('yunit')=='' or read('yunit')==o.y_unit,'Use the observation unit for threshold brackets')
    for _,r in ipairs(o.crossings) do
     if r.status~='unresolved' then
      point(r.lower_volume_L,o.options.threshold);point(r.upper_volume_L,o.options.threshold);out[#out+1]='(nan,nan)'
     end
    end
   else
    assert(o.method=='gran','Gran fit view requires a Gran observation')
    local factor=assert(({['']=1,L=1,mL=1000})[read('yunit')],'Gran ordinate unit must be L or mL')
    local a=math.min(o.lower_volume_L,o.equivalence_volume_L)
    local b=math.max(o.upper_volume_L,o.equivalence_volume_L)
    point(a,(o.intercept_L+o.slope*a)*factor);point(b,(o.intercept_L+o.slope*b)*factor)
   end
   set('coordinates',table.concat(out,' '));set('plothandle',h);set('plotvalid','1');return
  end
  local unit=read('yunit');if unit=='' then unit=nil end
  local series=obs.series(db,e.calculation,{quantity=read('quantity'),species=read('species'),
   x_unit=read('xunit'),y_unit=unit,derivative=units.parse(read('derivative'),'number'),conductivities=plot_conductivities,
   standard_potential_V=optional(read('electrodestandard'),'potential'),
   reference_electrode_potential_V=optional(read('electrodepotential'),'potential'),
   electrode_reference=read('electrodereference')~='' and read('electrodereference') or nil})
  local out={}
  for _,point in ipairs(series.points) do
   out[#out+1]='('..string.format('%.17g',point.x)..','..(point.y and string.format('%.17g',point.y) or 'nan')..')'
  end
  texio.write_nl('log','luatitration observable '..series.quantity..', fingerprint '..series.fingerprint)
  if series.electrode then texio.write_nl('log','luatitration electrode: '..util.canonical(series.electrode)) end
  set('coordinates',table.concat(out,' '));set('plothandle',h);set('plotvalid','1')
 end)
end
require('luatitration-reaction-tex')(M,{read=read,set=set,guarded=guarded,resolve=resolve,
 catalogue=catalogue,publish=publish,registry=registry,drafts=drafts})
texio.write_nl('log','luatitration '..M.version..' loaded')
return M
