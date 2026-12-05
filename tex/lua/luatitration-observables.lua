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
 options=options or {};util.fields(options,{quantity=true,species=true,x_unit=true,y_unit=true,derivative=true,conductivities=true,standard_potential_V=true,electrode_reference=true,reference_electrode_potential_V=true},'observable options')
 assert(calculation.stage=='calculated','A calculated trajectory is required')
 assert(calculation.inspection.database.content_sha256==db.metadata().content_sha256,
  'Observable/catalogue mismatch')
 local quantity=options.quantity or 'pH';local id
 local species_quantity=quantity=='concentration' or quantity=='molality' or quantity=='amount' or quantity=='metal electrode'
 if species_quantity then
  id=db.resolve(options.species);local found=false
  for _,candidate in ipairs(calculation.inspection.candidates) do if candidate==id then found=true end end
  assert(found,'Plot species is not retained in this snapshot')
 end
 local defaults={['metal electrode']='V',['gran acid']='L',['gran base']='L',pH='1',concentration='mol/L',molality='mol/kg',amount='mol',conductivity='S/m',['ionic strength']='mol/L',potential='V'}
 local units={['metal electrode']={V=1,mV=1000},['gran acid']={L=1,mL=1000},['gran base']={L=1,mL=1000},pH={['1']=1},molality={['mol/kg']=1,['mmol/kg']=1000},concentration={['mol/L']=1,['mmol/L']=1000},amount={mol=1,mmol=1000},
  conductivity={['S/m']=1,['mS/cm']=10,['uS/cm']=10000},['ionic strength']={['mol/L']=1,['mmol/L']=1000},potential={V=1,mV=1000}}
 assert(defaults[quantity],'Unknown plot quantity')
 local yunit=options.y_unit or defaults[quantity]
 local factor=assert(units[quantity][yunit],'Unsupported y unit for quantity')
 local xunit=options.x_unit or 'mL';local scale=assert(({mL=1000,L=1,uL=1e6})[xunit],'Unsupported x unit')
 local derivative=options.derivative or 0;assert(derivative==0 or derivative==1,'Only derivative 0 or 1 is supported')
 local lambdas,sources
 if quantity=='conductivity' then lambdas,sources=M.conductivities(db,calculation.inspection,options.conductivities)
 else assert(not options.conductivities or next(options.conductivities)==nil,'Conductivity overrides require quantity=conductivity') end
 local reference=options.reference_electrode_potential_V
 if reference~=nil then
  assert(quantity=='potential' or quantity=='metal electrode','Reference electrode potential requires a potential view')
  assert(type(reference)=='number' and reference==reference and math.abs(reference)<math.huge,
   'Reference electrode potential must be finite')
  assert(type(options.electrode_reference)=='string' and options.electrode_reference:match('%S'),
   'Supply the reference electrode identity and conditions')
 end
 local electrode
 if quantity=='metal electrode' then
  local row=db.get(id);local atoms=util.keys(row.atoms)
  assert(row.phase=='aqueous' and row.charge>0 and #atoms==1 and row.atoms[atoms[1]]==1 and atoms[1]~='H',
   'Metal electrode requires a retained monatomic metal cation')
  assert(calculation.inspection.profile.activity_model=='ideal','Metal electrode currently requires ideal activities')
  assert(type(options.standard_potential_V)=='number' and options.standard_potential_V==options.standard_potential_V and math.abs(options.standard_potential_V)<math.huge,
   'Supply a finite standard electrode potential')
  assert(type(options.electrode_reference)=='string' and options.electrode_reference:match('%S'),'Supply the electrode reference and conditions')
  electrode={standard_potential_V=options.standard_potential_V,reference=options.electrode_reference,
   electrons=row.charge,species=id,activity_scale=calculation.inspection.profile.concentration_scale or 'mol/L',
   scope='Nonperturbing source-native ideal M(z+)/M electrode at unit metal activity; no kinetics or junction potential'}
 elseif quantity=='potential' then
  assert(options.standard_potential_V==nil,'Standard potential requires quantity=metal electrode')
  assert(options.electrode_reference==nil or reference~=nil,'Electrode reference requires a reference electrode potential')
  if reference~=nil then
   electrode={reference=options.electrode_reference,
    source_reference=calculation.inspection.profile.potential_reference,
    source_offset_V=calculation.inspection.profile.reference_potential_V,
    scope='Common equilibrium potential minus supplied electrode potential on the same declared scale; no junction or kinetic correction'}
  end
 else assert(options.standard_potential_V==nil and options.electrode_reference==nil,'Electrode parameters require a potential view') end
 if electrode and reference~=nil then electrode.reference_electrode_potential_V=reference end
 local points={}
 for _,pt in ipairs(calculation.points) do
  local value
  if quantity=='metal electrode' then
   local values=electrode.activity_scale=='mol/kg water' and assert(pt.molalities_mol_kg,'Missing native molal activities') or pt.concentrations_mol_L
   local c=values[id] or 0
   if c>0 then value=electrode.standard_potential_V+8.31446261815324*calculation.inspection.preparation.temperature_K/96485.33212/electrode.electrons*math.log(c) end
  elseif quantity=='gran acid' then value=pt.volume_L*10^(-pt.pH)
  elseif quantity=='gran base' then value=pt.volume_L*10^(pt.pH)
  elseif quantity=='pH' then value=pt.pH
  elseif quantity=='potential' then
   assert(calculation.inspection.preparation.model=='redox-couples' or calculation.inspection.profile.redox_couples or calculation.inspection.profile.atomic_potential,'Potential requires a reviewed redox or atomic calibration')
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
  -- A display-only reference shift never fills an undefined endpoint or
  -- changes the underlying activities, phase certificate or snapshot.
  if value and reference~=nil then value=value-reference end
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
  conductivity_sources=sources,electrode=electrode,calculation_fingerprint=calculation.fingerprint,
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
-- Empirical nonperturbing observation. Brackets are based on evaluated signs;
-- continuity is an explicit assumption, and finite sampling is not an exhaustive
-- root isolation proof. Failed fresh equilibria remain unresolved intervals.
function M.threshold_search(samples,evaluate,options)
 local o=util.copy(options)
 util.fields(o,{threshold=true,direction=true,calibration=true,volume_tolerance_L=true,max_evaluations=true,reference_volume_L=true},'threshold observation')
 assert(type(o.threshold)=='number' and o.threshold==o.threshold and math.abs(o.threshold)<math.huge,'A finite threshold is required')
 assert(type(o.calibration)=='string' and o.calibration:match('%S'),'Calibration conditions must be explicit')
 o.direction=o.direction or 'either';assert(o.direction=='either' or o.direction=='rising' or o.direction=='falling','Unknown crossing direction')
 o.volume_tolerance_L=o.volume_tolerance_L or 1e-8;util.number(o.volume_tolerance_L,'Observation volume tolerance',true)
 o.max_evaluations=o.max_evaluations or 1000;util.number(o.max_evaluations,'Observation evaluation budget',true)
 assert(o.max_evaluations%1==0,'Observation evaluation budget must be an integer')
 if o.reference_volume_L~=nil then util.number(o.reference_volume_L,'Stoichiometric reference volume') end
 assert(#samples>=2,'Observation needs at least two sampled volumes')
 local result={crossings={},unresolved={},evaluations=0,options=o,
  scope='Finite sign search with fresh equilibrium refinement; continuity assumed; unobserved crossings remain possible'}
 local function append(a,b,direction,status)
  if o.direction~='either' and direction~=o.direction then return end
  local r={lower_volume_L=a,upper_volume_L=b,direction=direction,status=status}
  if o.reference_volume_L then r.bias_lower_L=a-o.reference_volume_L;r.bias_upper_L=b-o.reference_volume_L end
  result.crossings[#result.crossings+1]=r
 end
 for i,p in ipairs(samples) do
  util.number(p.volume_L,'Sample volume')
  if i>1 then assert(p.volume_L>samples[i-1].volume_L,'Observation volumes must strictly increase') end
  if p.y~=nil then assert(type(p.y)=='number' and p.y==p.y and math.abs(p.y)<math.huge,'Nonfinite observation sample') end
  if i>1 and (p.y==nil or samples[i-1].y==nil) then
   result.unresolved[#result.unresolved+1]={lower_volume_L=samples[i-1].volume_L,
    upper_volume_L=p.volume_L,reason='undefined observable'}
  end
 end
 local i=1
 while i<=#samples do
  local a=samples[i]
  if a.y==o.threshold then
   local j=i;while j<#samples and samples[j+1].y==o.threshold do j=j+1 end
   local left,right=samples[i-1],samples[j+1]
   local direction='undetermined'
   if left and right and left.y and right.y then
    if left.y<o.threshold and right.y>o.threshold then direction='rising'
    elseif left.y>o.threshold and right.y<o.threshold then direction='falling' end
   end
   append(a.volume_L,samples[j].volume_L,direction,direction=='undetermined' and 'unresolved' or
    j==i and 'sample at threshold' or 'threshold plateau')
   if direction=='undetermined' then result.unresolved[#result.unresolved+1]={lower_volume_L=a.volume_L,
    upper_volume_L=samples[j].volume_L,reason='threshold contact or boundary; crossing direction undetermined'} end
   i=j+1
  else
   local b=samples[i+1]
   if b then
    if a.y~=nil and b.y~=nil and b.y~=o.threshold and ((a.y<o.threshold)~=(b.y<o.threshold)) then
     local direction=a.y<b.y and 'rising' or 'falling'
     if o.direction=='either' or direction==o.direction then
      local lo,hi,yl=a.volume_L,b.volume_L,a.y;local reason
      while hi-lo>o.volume_tolerance_L do
       if result.evaluations>=o.max_evaluations then reason='evaluation budget exhausted';break end
       local mid=(lo+hi)/2
       if mid==lo or mid==hi then reason='floating-point volume resolution';break end
       result.evaluations=result.evaluations+1
       local ok,y=pcall(evaluate,mid)
       if not ok or type(y)~='number' or y~=y or math.abs(y)==math.huge then
        reason=ok and 'undefined observable at refinement' or tostring(y);break
       end
       if y==o.threshold then lo=mid;hi=mid;break end
       if (y<o.threshold)==(yl<o.threshold) then lo=mid;yl=y else hi=mid end
      end
      append(lo,hi,direction,reason and 'unresolved' or 'refined sign bracket')
      if reason then result.unresolved[#result.unresolved+1]={lower_volume_L=lo,upper_volume_L=hi,reason=reason} end
     end
    end
   end
   i=i+1
  end
 end
 result.status=#result.unresolved>0 and 'unresolved' or #result.crossings==0 and 'no sampled crossing' or 'crossings found'
 return result
end

function M.endpoint(db,c,options)
 require('luatitration-calculation').verify_result(db,c)
 local o=util.copy(options);local observation=o.observation;o.observation=nil
 assert(type(observation)=='table','Threshold observation options are required')
 assert(o.y_unit and o.y_unit~='','Threshold unit must be explicitly supplied as y_unit')
 assert(not o.derivative or o.derivative==0,'Threshold observations require an undifferentiated quantity')
 local series=M.series(db,c,o)
 local function evaluate(v)
  local point=require('luatitration-calculation').point(db,c.inspection,v)
  local one={stage='calculated',inspection=c.inspection,points={point},fingerprint=c.fingerprint}
  return M.series(db,one,o).points[1].y
 end
 local result=M.threshold_search(series.points,evaluate,observation)
 result.method='threshold';result.quantity=series.quantity;result.species=o.species;result.y_unit=series.y_unit
 result.calculation_fingerprint=c.fingerprint
 result.trajectory_unresolved_intervals=util.copy(c.unresolved_intervals or {})
 if #result.trajectory_unresolved_intervals>0 then
  result.status='unresolved'
  for _,gap in ipairs(result.trajectory_unresolved_intervals) do
   result.unresolved[#result.unresolved+1]={lower_volume_L=gap.lower_volume_L,upper_volume_L=gap.upper_volume_L,
    reason='source trajectory has unresolved interpolation; root completeness unavailable'}
  end
 end
 result.fingerprint=util.sha256(util.canonical(result));return result
end

-- Unweighted least squares on an explicitly selected Gran branch/window.
-- The fitted root is an extrapolation, not a certified chemical equivalence.
function M.gran_fit(db,c,options)
 require('luatitration-calculation').verify_result(db,c)
 local o=util.copy(options)
 util.fields(o,{branch=true,lower_volume_L=true,upper_volume_L=true},'Gran fit')
 assert(o.branch=='acid' or o.branch=='base','Gran branch must be acid or base')
 util.number(o.lower_volume_L,'Lower fit volume');util.number(o.upper_volume_L,'Upper fit volume',true)
 assert(o.upper_volume_L>o.lower_volume_L and o.upper_volume_L<=c.inspection.preparation.volume_max_L,'Invalid Gran fit window')
 for _,gap in ipairs(c.unresolved_intervals or {}) do
  assert(gap.upper_volume_L<o.lower_volume_L or gap.lower_volume_L>o.upper_volume_L,'Gran window overlaps unresolved trajectory')
 end
 assert(c.inspection.profile.activity_model=='ideal' and c.inspection.profile.concentration_scale=='mol/L',
  'Gran fits currently require ideal molar activities')
 for _,pt in ipairs(c.points) do if pt.delivered_volume_L>=o.lower_volume_L and pt.delivered_volume_L<=o.upper_volume_L then
  local h=pt.concentrations_mol_L[db.resolve('H+')];local oh=pt.concentrations_mol_L[db.resolve('OH-')]
  assert(o.branch=='acid' and h>oh or o.branch=='base' and oh>h,'Gran window is outside the chosen acid/base branch')
 end end
 local series=M.series(db,c,{quantity='gran '..o.branch,x_unit='L',y_unit='L'})
 local pts={};local sx,sy=0,0
 for _,p in ipairs(series.points) do if p.volume_L>=o.lower_volume_L and p.volume_L<=o.upper_volume_L then
  assert(p.y,'Undefined Gran ordinate');pts[#pts+1]=p;sx=sx+p.x;sy=sy+p.y
 end end
 assert(#pts>=3,'Gran fit needs at least three points in the explicit window')
 local mx,my=sx/#pts,sy/#pts;local xx,xy,yy=0,0,0
 for _,p in ipairs(pts) do xx=xx+(p.x-mx)^2;xy=xy+(p.x-mx)*(p.y-my);yy=yy+(p.y-my)^2 end
 assert(xx>0 and xy~=0,'Degenerate Gran regression')
 local slope=xy/xx;local intercept=my-slope*mx;local root=-intercept/slope
 assert((o.branch=='acid' and slope<0) or (o.branch=='base' and slope>0),'Gran slope contradicts the selected branch')
 assert(root>=0 and root<math.huge,'Gran fit has no finite nonnegative intercept volume')
 assert(o.branch=='acid' and root>=o.upper_volume_L or o.branch=='base' and root<=o.lower_volume_L,'Gran root is on the wrong side of the fit window')
 local residual=0;for _,p in ipairs(pts) do residual=residual+(p.y-intercept-slope*p.x)^2 end
 local result={method='gran',branch=o.branch,lower_volume_L=o.lower_volume_L,upper_volume_L=o.upper_volume_L,
  slope=slope,intercept_L=intercept,equivalence_volume_L=root,samples=#pts,
  residual_sum_squares_L2=residual,r_squared=yy>0 and 1-residual/yy or nil,
  calculation_fingerprint=c.fingerprint,
  scope='Unweighted fit to selected adaptive nodes; dilute strong acid/base approximation; no endpoint confidence interval'}
 result.fingerprint=util.sha256(util.canonical(result));return result
end

return M
