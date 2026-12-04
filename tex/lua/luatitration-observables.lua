-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Projections of immutable equilibrium trajectories; no engine services.
local util=require('luatitration-util')
local M={}
function M.conductivities(db,inspection,overrides)
 local values,sources={},{}
 for name,value in pairs(overrides or {}) do
  local id=db.resolve(name);assert(not values[id],'Duplicate conductivity identity')
  util.number(value,'Molar ionic conductivity',true)
  values[id]=value;sources[id]={origin='explicit override',unit='S m^2/mol',value=value}
 end
 local retained={}
 for _,id in ipairs(inspection.candidates) do
  retained[id]=true;local row=db.get(id)
  if row.phase=='aqueous' and row.charge~=0 then
   if not values[id] then
    local legacy=tonumber((row.source_fields or {}).Conductivite)
    assert(legacy and legacy>0,'Missing positive ionic conductivity for '..db.label(id)..'; provide an explicit molar conductivity')
    -- Legacy equivalent ionic conductivity in S cm^2 per mol of charge.
    values[id]=legacy*math.abs(row.charge)*1e-4
    sources[id]={origin='Dozzzaqueux equivalent ionic conductivity',source_lines=row.source_lines,
     source_value=legacy,charge_factor=math.abs(row.charge),unit='S m^2/mol',value=values[id]}
   end
  else assert(not values[id],'Conductivity override requires a retained aqueous ion') end
 end
 for id in pairs(values) do assert(retained[id],'Conductivity override outside retained inventory') end
 return values,sources
end
function M.series(db,calculation,options)
 options=options or {};util.fields(options,{quantity=true,species=true,x_unit=true,y_unit=true,derivative=true,conductivities=true},'observable options')
 assert(calculation.stage=='calculated','A calculated trajectory is required')
 assert(calculation.inspection.database.content_sha256==db.metadata().content_sha256,
  'Observable/catalogue mismatch')
 local quantity=options.quantity or 'pH';local id
 local species_quantity=quantity=='concentration' or quantity=='molality' or quantity=='amount'
 if species_quantity then
  id=db.resolve(options.species);local found=false
  for _,candidate in ipairs(calculation.inspection.candidates) do if candidate==id then found=true end end
  assert(found,'Plot species is not retained in this snapshot')
 end
 local defaults={pH='1',concentration='mol/L',molality='mol/kg',amount='mol',conductivity='S/m',['ionic strength']='mol/L',potential='V'}
 local units={pH={['1']=1},molality={['mol/kg']=1,['mmol/kg']=1000},concentration={['mol/L']=1,['mmol/L']=1000},amount={mol=1,mmol=1000},
  conductivity={['S/m']=1,['mS/cm']=10,['uS/cm']=10000},['ionic strength']={['mol/L']=1,['mmol/L']=1000},potential={V=1,mV=1000}}
 assert(defaults[quantity],'Unknown plot quantity')
 local yunit=options.y_unit or defaults[quantity]
 local factor=assert(units[quantity][yunit],'Unsupported y unit for quantity')
 local xunit=options.x_unit or 'mL';local scale=assert(({mL=1000,L=1,uL=1e6})[xunit],'Unsupported x unit')
 local derivative=options.derivative or 0;assert(derivative==0 or derivative==1,'Only derivative 0 or 1 is supported')
 local lambdas,sources
 if quantity=='conductivity' then lambdas,sources=M.conductivities(db,calculation.inspection,options.conductivities)
 else assert(not options.conductivities or next(options.conductivities)==nil,'Conductivity overrides require quantity=conductivity') end
 local points={}
 for _,pt in ipairs(calculation.points) do
  local value
  if quantity=='pH' then value=pt.pH
  elseif quantity=='potential' then
   assert(calculation.inspection.preparation.model=='redox-couples' or calculation.inspection.profile.redox_couples,'Potential requires reviewed redox couples')
   value=pt.potential_V -- nil is an explicitly undefined redox endpoint.
  elseif quantity=='molality' then
   assert(pt.molalities_mol_kg,'Molality requires the molal-solid profile')
   assert(db.get(id).phase=='aqueous','Molality requires an aqueous species');value=pt.molalities_mol_kg[id] or 0
  elseif quantity=='concentration' then
   assert(db.get(id).phase=='aqueous','Concentration requires an aqueous species');value=pt.concentrations_mol_L[id] or 0
  elseif quantity=='amount' then
   value=pt.solid_amounts_mol and pt.solid_amounts_mol[id]
   if value==nil then assert(db.get(id).phase=='aqueous','Missing solid amount');value=(pt.concentrations_mol_L[id] or 0)*pt.volume_L end
  elseif quantity=='conductivity' then
   value=0;for ion,lambda in pairs(lambdas) do value=value+1000*lambda*(pt.concentrations_mol_L[ion] or 0) end
  else
   value=0;for ion,c in pairs(pt.concentrations_mol_L) do value=value+c*db.get(ion).charge^2/2 end
  end
  if value then assert(value==value and math.abs(value)<math.huge,'Nonfinite observable') end
  points[#points+1]={x=pt.delivered_volume_L*scale,y=value and value*factor,volume_L=pt.delivered_volume_L}
 end
 if derivative==1 then
  -- Adaptive branches may produce volume nodes separated only by floating
  -- roundoff. Coalesce these before differencing (never a failed equilibrium).
  local distinct={};local separation=32*2^-52*points[#points].volume_L
  for _,point in ipairs(points) do
   if #distinct==0 or point.volume_L-distinct[#distinct].volume_L>separation then distinct[#distinct+1]=point
   else distinct[#distinct]=point end
  end
  points=distinct
  local slopes={}
  for i=2,#points do
   local a,b=points[i-1],points[i];local gap=not a.y or not b.y
   for _,event in ipairs(calculation.phase_events or {}) do
    if a.volume_L<=event.upper_volume_L and b.volume_L>=event.lower_volume_L then gap=true end
   end
   local dx=(b.volume_L-a.volume_L)*scale
   assert(dx>0,'Derivative requires strictly increasing volumes')
   slopes[#slopes+1]={x=(a.x+b.x)/2,y=not gap and (b.y-a.y)/dx or nil}
  end
  points=slopes
 end
 local result={points=points,quantity=quantity,x_unit=xunit,y_unit=yunit,derivative=derivative,
  conductivity_sources=sources,calculation_fingerprint=calculation.fingerprint,
  derivative_method=derivative==1 and 'interval secants at midpoints; phase-event intervals omitted' or nil}
 result.fingerprint=util.sha256(util.canonical(result));return result
end
function M.report(db,s)
 local lines={'Model: '..s.preparation.model,'Profile: '..s.profile.id,'Redox: '..s.profile.redox,
  'Activity model: '..s.profile.activity_model,'Database: '..s.database.id,
  'Fingerprint: '..s.fingerprint,'Initial volume (L): '..s.preparation.beaker.volume_L,
  'Retained species (whole experiment; not necessarily present initially):'}
 for _,id in ipairs(s.candidates) do
  local r=db.get(id);lines[#lines+1]='  '..db.label(id)..' ['..r.phase..']; source lines '..table.concat(r.source_lines,',')
  if r.source_reference then
   lines[#lines+1]='    Supplement: '..(r.source_reference.doi or r.source_reference.association.doi)..'; '..
    (r.source_reference.note or 'explicit molal-to-molar standard-state conversion.')
  end
 end
 lines[#lines+1]='Explicit exclusions: '..table.concat(s.excluded_species or {},', ')
 lines[#lines+1]=s.preparation.model=='redox-couples' and 'Initial preparation species contributions (mol; oxidation states may react):' or 'Initial conserved amounts (mol):'
 for _,k in ipairs(util.keys(s.initial_mol)) do
  local label=type(k)=='number' and s.profile.components[k] or k
  if s.initial_mol[k]~=0 then lines[#lines+1]='  '..label..' = '..string.format('%.12g',s.initial_mol[k]) end
 end
 lines[#lines+1]=s.preparation.model=='redox-couples' and 'Burette preparation species contributions (mol/L):' or 'Burette conserved amounts per litre (mol/L):'
 for _,k in ipairs(util.keys(s.burette_mol_L)) do
  local label=type(k)=='number' and s.profile.components[k] or k
  if s.burette_mol_L[k]~=0 then lines[#lines+1]='  '..label..' = '..string.format('%.12g',s.burette_mol_L[k]) end
 end
 if s.solvent then
  lines[#lines+1]='Initial solvent mass (kg water): '..s.solvent.initial_kg
  lines[#lines+1]='Burette solvent mass per volume (kg water/L solution): '..s.solvent.burette_kg_L
 end
 for _,line in ipairs(s.limitations or {}) do lines[#lines+1]='Scope: '..line end
 return table.concat(lines,'\n')
end
return M
