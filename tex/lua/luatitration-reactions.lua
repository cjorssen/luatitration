-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Net equilibrium reaction coordinates. Pure Lua, no engine or I/O services.
-- A basis is fixed for the whole experiment; it is not a kinetic mechanism.
local util=require('luatitration-util')
local calc=require('luatitration-calculation')
local M={}
local RANK=2e-11
local function finite(x,label)
 assert(type(x)=='number' and x==x and math.abs(x)<math.huge,(label or 'Coefficient')..' must be finite')
 return x
end
local function norm(v) local m=0;for _,x in ipairs(v) do m=math.max(m,math.abs(x)) end;return m end
local function zeros(n) local v={};for i=1,n do v[i]=0 end;return v end
local function signature(a)
 local copy=util.copy(a);copy.fingerprint=nil
 return 'reactions-v1:'..util.sha256(util.canonical(copy))
end
function M.verify(a)
 assert(a.stage=='reaction-analysis' and a.fingerprint==signature(a),'Reaction analysis was modified')
 return true
end
-- Pivoted incremental elimination, retaining the transformation to original
-- independent columns. No normal equations or arbitrary pseudoinverse.
local function factor(dimension)
 local f={rows={},dimension=dimension,amplification=1}
 function f.reduce(v)
  local r=util.copy(v);local weights=zeros(#f.rows)
  for _,b in ipairs(f.rows) do
   local x=r[b.pivot]
   for j=1,dimension do r[j]=r[j]-x*b.row[j] end
   for j,n in ipairs(b.combination) do weights[j]=weights[j]+x*n end
  end
  return weights,r
 end
 function f.add(v)
  local weights,r=f.reduce(v);local scale=norm(v)
  local pivot=1;for j=2,dimension do if math.abs(r[j])>math.abs(r[pivot]) then pivot=j end end
  if norm(r)<=RANK*math.max(scale,1e-300) then return false,weights end
  local divisor=r[pivot];local combination={}
  for i=1,#f.rows do combination[i]=-weights[i]/divisor end
  combination[#f.rows+1]=1/divisor
  for j=1,dimension do r[j]=r[j]/divisor end
  f.rows[#f.rows+1]={pivot=pivot,row=r,combination=combination}
  local sum=0;for _,x in ipairs(combination) do sum=sum+math.abs(x) end
  f.amplification=math.max(f.amplification,sum*math.max(scale,1))
  assert(f.amplification<1e10,'Ill-conditioned reaction coordinates; change the requested basis or normalization')
  return true
 end
 return f
end

-- Scalar compatibility profiles expose the same conservation relations,
-- without changing their equilibrium backend or nonideal activity convention.
local function model_rows(db,s)
 if s.profile.aqueous then
  local rows={};for _,kind in ipairs({'aqueous','solids'}) do
   for _,r in ipairs(s.profile[kind]) do rows[#rows+1]=util.copy(r) end
  end
  return rows,util.copy(s.profile.components)
 end
 local p=s.profile;local components={'charge'};local columns={}
 local function pool(id) if not columns[id] then components[#components+1]=id;columns[id]=#components end;return columns[id] end
 local specs={}
 if s.preparation.model=='acid-base' then
  for _,f in ipairs(p.families) do
   for j,state in ipairs(f.states) do
    local beta=0;for k=j,#f.pKas do beta=beta+f.pKas[k] end
    specs[state.id]={pool=f.name,beta=beta};pool(f.name)
   end
  end
 else
  for _,pair in ipairs(p.pairs) do
   for _,id in ipairs({pair.ox,pair.red}) do
    specs[id]={pool=p.redox=='on' and pair.name or id,beta=(pair.name=='cerium' and id==pair.ox) and -p.exchange_logK or 0,
     reduced=p.redox=='on' and id==pair.red}
    pool(specs[id].pool)
   end
  end
  if p.redox=='on' then pool('reduced') end
 end
 for _,id in ipairs(s.candidates) do if id~=p.proton and id~=p.hydroxide and not specs[id] then
  specs[id]={pool=id,beta=0};pool(id)
 end end
 local rows={}
 for _,id in ipairs(s.candidates) do
  local r=db.get(id);local a=zeros(#components);a[1]=r.charge
  if specs[id] then a[columns[specs[id].pool]]=1;if specs[id].reduced then a[columns.reduced]=1 end end
  rows[#rows+1]={id=id,a=a,log_beta=id==p.hydroxide and -p.pKw or specs[id] and specs[id].beta or 0,phase='aqueous',source_lines=r.source_lines}
 end
 return rows,components
end
local function amount_vector(rows,point)
 local out={}
 for i,r in ipairs(rows) do
  out[i]=r.phase=='solid' and ((point.solid_amounts_mol or {})[r.id] or 0)
   or (point.concentrations_mol_L[r.id] or 0)*point.volume_L
 end
 return out
end
local function water_balance(db,rows,v,supplied)
 local atoms,charge,scale={},0,0
 for i,r in ipairs(rows) do
  local source=db.get(r.id);util.add(atoms,source.atoms,v[i]);charge=charge+v[i]*source.charge
  scale=scale+math.abs(v[i])*(1+math.abs(source.charge))
 end
 local w=-(atoms.O or 0)
 assert(math.abs((atoms.H or 0)+2*w)<=1e-9*math.max(scale,1e-300),'Reaction does not balance H/O with solvent water')
 for atom,n in pairs(atoms) do if atom~='H' and atom~='O' then
  assert(math.abs(n)<=1e-9*math.max(scale,1e-300),'Reaction does not balance '..atom)
 end end
 assert(math.abs(charge)<=1e-9*math.max(scale,1e-300),'Reaction does not conserve charge')
 if supplied~=nil then assert(math.abs(supplied-w)<=1e-9*math.max(scale,1e-300),'Incorrect explicit water coefficient') end
 return math.abs(w)<1e-12*norm(v) and 0 or w
end
local function equation_text(db,rows,v,water)
 local left,right={},{}
 local threshold=1e-12*math.max(norm(v),math.abs(water))
 local function term(label,n)
  if math.abs(n)<threshold then return end
  local dest=n<0 and left or right;n=math.abs(n)
  dest[#dest+1]=(math.abs(n-1)<1e-12 and '' or string.format('%.10g ',n))..label
 end
 for i,r in ipairs(rows) do term(db.label(r.id),v[i]) end
 term('H2O',water)
 return table.concat(left,' + ')..' <=> '..table.concat(right,' + ')
end
local function reaction(db,rows,id,v,origin,water)
 local w=water_balance(db,rows,v,water);local beta,lines,phases=0,{},{}
 for i,r in ipairs(rows) do if v[i]~=0 then
  beta=beta+v[i]*r.log_beta
  lines[r.id]=util.copy(r.source_lines or db.get(r.id).source_lines)
  if r.phase=='solid' then phases[#phases+1]=r.id end
 end end
 return {id=id,coefficients=v,water=w,logK=beta,equation=equation_text(db,rows,v,w),origin=origin,
  source_lines=lines,solid_species=phases,
  condition=#phases>0 and 'phase complementarity; equality only for present participating solids' or 'aqueous mass action'}
end
local function preparation_reference(db,s,rows)
 assert(not s.preparation.beaker.transfer,'Formal preparation reference is unavailable for a pool-only protocol transfer; use separate equilibria')
 local ids={};for i,r in ipairs(rows) do ids[r.id]=i end
 local initial,feed=zeros(#rows),zeros(#rows)
 local function add(out,id,n)
  assert(ids[id] or n==0,'Formal reference species was excluded: '..db.label(id))
  if ids[id] then out[ids[id]]=out[ids[id]]+n end
 end
 local function liquid(out,solution,V)
  for _,part in ipairs(solution.recipes) do for id,n in pairs(part.recipe.composition) do
   add(out,id,n*part.concentration_mol_L*V)
  end end
 end
 for _,entry in ipairs(s.preparation.beaker.additions) do
  if entry.kind=='solution' then liquid(initial,entry.solution,entry.volume_L)
  elseif entry.kind=='solute' then add(initial,entry.species,entry.amount_mol) end
 end
 liquid(feed,s.preparation.burette,1)
 return initial,feed
end
local function analyze_point(a,f,point)
 local n=amount_vector(a.rows,point);local delta={};local scale=0
 for i,x in ipairs(n) do
  local ref=a.reference_initial[i]+point.delivered_volume_L*a.reference_feed[i]
  delta[i]=x-ref;scale=math.max(scale,math.abs(x),math.abs(ref))
 end
 local coefficients,residual=f.reduce(delta)
 local error=norm(residual)
 assert(error<=a.balance_tolerance*math.max(scale,1e-20)+1e-18,'Reaction extent reconstruction failed; incompatible reference or ill-conditioned basis')
 local extents={};for k,id in ipairs(a.basis) do extents[id]=coefficients[k] end
 -- Verify each species explicitly against the original, unnormalized columns.
 for i=1,#n do
  local sum=0;for k,id in ipairs(a.basis) do sum=sum+a.by_id[id].coefficients[i]*coefficients[k] end
  error=math.max(error,math.abs(sum-delta[i]))
 end
 assert(error<=a.balance_tolerance*math.max(scale,1e-20)+1e-18,'Original species reconstruction failed')
 local changes={};for i,r in ipairs(a.rows) do changes[r.id]=delta[i] end
 return {volume_L=point.delivered_volume_L,extents=extents,changes=changes,
  residual_mol=error,relative_residual=error/math.max(scale,1e-20)}
end
local function basis_factor(a)
 local f=factor(#a.rows)
 for _,id in ipairs(a.basis) do assert(f.add(a.by_id[id].coefficients),'Dependent stored reaction basis') end
 return f
end
-- Return a sealed analysis of a certified curve. Extra volumes are in litres;
-- extents and species changes are in moles in the stated reference and basis.
-- Options are copied. Preferred columns have ordered priority; independent
-- completion preserves all original species equations and source permissions.
function M.analyze(db,calculation,options)
 calc.verify_result(db,calculation)
 local o=util.copy(options or {})
 util.fields(o,{reference=true,equations=true,dependent=true,completion=true,normalization=true,volumes_L=true,
  refine=true,absolute_tolerance_mol=true,relative_tolerance=true,max_points=true},'reaction analysis')
 local s=calculation.inspection
 local rows,components=model_rows(db,s)
 table.sort(rows,function(a,b)
  local function priority(r) return (r.phase=='solid' and 4 or 0)+(math.abs(r.log_beta)>1e-14 and 2 or 0) end
  local x,y=priority(a),priority(b);return x<y or x==y and a.id<b.id
 end)
 local a={stage='reaction-analysis',parent_fingerprint=calculation.fingerprint,source=util.copy(s.database),
  reference=o.reference or 'separate equilibria',normalization=o.normalization or 'as written',
  rows=rows,components=components,equations={},basis={},by_id={},decisions={},definitions={},
  phase_events=util.copy(calculation.phase_events or {}),unresolved_intervals=util.copy(calculation.unresolved_intervals or {}),
  concentration_scale=s.profile.concentration_scale or 'mol/L',activity_model=s.profile.activity_model,
  balance_tolerance=2e-8,points={},volume_max_L=s.preparation.volume_max_L}
 assert(a.normalization=='as written' or a.normalization=='unit','Unknown reaction normalization')
 local dependent=o.dependent or 'error';assert(dependent=='error' or dependent=='report','Unknown dependent reaction policy')
 local completion=o.completion or 'automatic';assert(completion=='automatic' or completion=='error','Unknown reaction completion policy')
 local ids={};for i,r in ipairs(rows) do ids[r.id]=i end
 -- First construct the finite defining relations of the selected model. This
 -- uses all declared molecular/oxidation pools, never elemental balances alone.
 local coordinates=factor(#components);local masters,automatic={},{}
 for i,r in ipairs(rows) do
  local independent,weights=coordinates.add(r.a)
  if independent then masters[#masters+1]=i
  else
   local v=zeros(#rows);v[i]=1
   for k,index in ipairs(masters) do v[index]=v[index]-(weights[k] or 0) end
   automatic[#automatic+1]=reaction(db,rows,'R'..(#automatic+1),v,'automatic')
  end
  local source=db.get(r.id)
  a.definitions[#a.definitions+1]={species=r.id,source_basis=util.copy(source.basis),source_logK=source.log_beta,
   effective_coordinate_logK=r.log_beta,formation=util.copy(r.formation or r.source_formation),
   source_lines=util.copy(source.source_lines),source_reference=source.source_reference,
   correction=util.copy(source.reviewed_correction),conditions=source.source_conditions_raw,
   note='source thermodynamic definition; reference species need not be retained'}
 end
 a.dimension=#automatic;a.coordinate_references={}
 for _,i in ipairs(masters) do a.coordinate_references[#a.coordinate_references+1]=rows[i].id end
 local f=factor(#rows)
 local function register(r)
  assert(type(r.id)=='string' and r.id:match('^[%w][%w _%.%-]*$'),'Reaction IDs use letters, digits, spaces, _, . or -')
  assert(not a.by_id[r.id],'Duplicate reaction ID: '..r.id)
  if a.normalization=='unit' then
   local scale=math.max(norm(r.coefficients),math.abs(r.water))
   for i,x in ipairs(r.coefficients) do r.coefficients[i]=x/scale end
   r.water=r.water/scale;r.logK=r.logK/scale;r.equation=equation_text(db,rows,r.coefficients,r.water)
  end
  a.equations[#a.equations+1]=r;a.by_id[r.id]=r
  local independent,weights=f.add(r.coefficients)
  if independent then
   a.basis[#a.basis+1]=r.id;r.status='basis';r.basis_index=#a.basis
   a.decisions[#a.decisions+1]=(r.origin=='user' and 'Retained requested ' or 'Added automatic ')..r.id..': '..r.equation
  else
   assert(r.origin~='user' or dependent=='report','Dependent requested reaction '..r.id..'; use dependent=report to retain it as an equation without a unique extent')
   r.status='dependent';r.dependence={}
   for k,x in ipairs(weights) do if math.abs(x)>1e-10 then r.dependence[a.basis[k]]=x end end
   a.decisions[#a.decisions+1]='Dependent '..r.id..': equation retained, no separately identifiable extent'
  end
 end
 for _,entry in ipairs(o.equations or {}) do
  util.fields(entry,{id=true,stoichiometry=true},'requested reaction');assert(type(entry.stoichiometry)=='table','Missing reaction stoichiometry')
  local v=zeros(#rows);local water;local seen={}
  for name,n in pairs(entry.stoichiometry) do
   finite(n);local id=db.resolve(name);assert(not seen[id],'Repeated reaction species through aliases');seen[id]=true
   if db.get(id).phase=='solvent' then assert(db.label(id)=='H2O','Only water solvent is supported');water=n
   else assert(ids[id],'Reaction contains an unretained species: '..name);v[ids[id]]=n end
  end
  assert(norm(v)>0,'Empty reaction')
  for j=1,#components do
   local sum,scale=0,0;for i,r in ipairs(rows) do sum=sum+r.a[j]*v[i];scale=scale+math.abs(r.a[j]*v[i]) end
   assert(math.abs(sum)<=1e-10*math.max(scale,1e-300),'Reaction violates conserved pool '..components[j]..' (including redox restrictions)')
  end
  register(reaction(db,rows,entry.id,v,'user',water))
 end
 if completion=='error' then assert(#a.basis==#automatic,'Requested reactions do not span the network; allow automatic completion') end
 for _,r in ipairs(automatic) do
  -- Automatic IDs have a deterministic escape if the user used R1, etc.
  while a.by_id[r.id] do r.id='auto-'..r.id end
  register(r)
 end
 assert(#a.basis==#automatic,'Reaction basis dimension mismatch')
 a.amplification=f.amplification
 a.decisions[#a.decisions+1]=string.format('Complete basis: %d independent reactions; %d retained species; %s reference; %s normalization',#a.basis,#rows,a.reference,a.normalization)
 if a.reference=='separate equilibria' then
  a.reference_initial=amount_vector(rows,calculation.points[1])
  assert(calculation.points[1].delivered_volume_L==0,'Missing initial equilibrium point')
  a.reference_feed=amount_vector(rows,calc.burette_point(db,s))
 else
  assert(a.reference=='preparation','Unknown extent reference')
  a.reference_initial,a.reference_feed=preparation_reference(db,s,rows)
 end
 local cache={};local count=0;local max=o.max_points or 20001
 util.number(max,'Analysis max points',true);assert(max%1==0,'Analysis max points must be an integer')
 local function point(v,existing)
  util.number(v,'Analysis volume');assert(v<=a.volume_max_L,'Analysis volume outside titration')
  if not cache[v] then
   assert(count<max,'Reaction analysis point budget exhausted')
   cache[v]=analyze_point(a,f,existing or calc.point(db,s,v));count=count+1
  end
  return cache[v]
 end
 for _,pt in ipairs(calculation.points) do point(pt.delivered_volume_L,pt) end
 for _,v in ipairs(o.volumes_L or {}) do point(v) end
 assert(o.refine==nil or type(o.refine)=='boolean','refine must be boolean')
 a.mesh_check=o.refine and 'midpoint extent checks' or 'parent mesh; no additional extent interpolation guarantee'
 if o.refine then
  local absolute=o.absolute_tolerance_mol or 1e-9;local relative=o.relative_tolerance or .002
  util.number(absolute,'Extent absolute tolerance',true);util.number(relative,'Extent relative tolerance',true)
  a.absolute_tolerance_mol=absolute;a.relative_tolerance=relative
  local function refine(lo,hi,depth)
   local mid=point((lo.volume_L+hi.volume_L)/2);local bad=false
   for _,id in ipairs(a.basis) do
    local x,y,z=lo.extents[id],hi.extents[id],mid.extents[id]
    if math.abs(z-(x+y)/2)>absolute+relative*math.max(math.abs(x),math.abs(y),math.abs(z)) then bad=true end
   end
   if bad then assert(depth<24,'Extent interpolation refinement failed');refine(lo,mid,depth+1);refine(mid,hi,depth+1) end
  end
  local volumes=util.keys(cache)
  for i=2,#volumes do refine(cache[volumes[i-1]],cache[volumes[i]],0) end
 end
 for _,v in ipairs(util.keys(cache)) do a.points[#a.points+1]=cache[v] end
 a.fingerprint=signature(a);return a
end
-- Query delivered volume v (L) without changing either parent snapshot. Reuse
-- a copied stored point or solve/reconstruct a new one; never interpolate xi.
function M.point(db,calculation,a,v)
 M.verify(a);calc.verify_result(db,calculation)
 assert(a.parent_fingerprint==calculation.fingerprint,'Reaction analysis belongs to another calculation')
 for _,pt in ipairs(a.points) do if pt.volume_L==v then return util.copy(pt) end end
 return analyze_point(a,basis_factor(a),calc.point(db,calculation.inspection,v))
end
-- Plain-text basis/provenance report; no engine services or file writes.
function M.report(a)
 M.verify(a)
 local function describe(value)
  if type(value)~='table' then return tostring(value) end
  local out={};for key,item in pairs(value) do out[#out+1]=tostring(key)..'='..describe(item) end
  table.sort(out);return '{'..table.concat(out,'; ')..'}'
 end
 local lines={'luatitration reaction analysis '..a.fingerprint,'Parent '..a.parent_fingerprint,
  'Source '..a.source.id..'; activities '..a.activity_model..'; scale '..a.concentration_scale,
  'Net equilibrium coordinates, not kinetic pathways. '..a.mesh_check,
  string.format('Elimination amplification diagnostic: %.8g (not a condition-number bound)',a.amplification)}
 for _,text in ipairs(a.decisions) do lines[#lines+1]=text end
 for _,r in ipairs(a.equations) do
  lines[#lines+1]=string.format('%s [%s, %s] %s; log K=%.12g; %s',r.id,r.status,r.origin,r.equation,r.logK,r.condition)
  if r.dependence then
   local terms={};for _,id in ipairs(util.keys(r.dependence)) do terms[#terms+1]=string.format('%.10g*(%s)',r.dependence[id],id) end
   lines[#lines+1]='  Equation identity: '..r.id..' = '..table.concat(terms,' + ')..'; NOT an extent identity'
  end
  for _,id in ipairs(util.keys(r.source_lines)) do lines[#lines+1]='  '..id..' source lines '..table.concat(r.source_lines[id],',') end
 end
 for _,d in ipairs(a.definitions) do
  local parts={};for _,id in ipairs(util.keys(d.source_basis or {})) do parts[#parts+1]=string.format('%.12g*(%s)',d.source_basis[id],id) end
  lines[#lines+1]='Source definition '..d.species..' = '..table.concat(parts,' + ')..'; source log K='..tostring(d.source_logK)..'; '..d.note
  if d.conditions then lines[#lines+1]='  Source conditions: '..d.conditions end
  if d.source_reference then lines[#lines+1]='  Supplement: '..describe(d.source_reference) end
  if d.correction then lines[#lines+1]='  Reviewed correction: '..describe(d.correction) end
 end
 return table.concat(lines,'\n')
end

local function blocked(a,lo,hi)
 for _,list in ipairs({a.phase_events,a.unresolved_intervals}) do for _,r in ipairs(list) do
  if lo<=r.upper_volume_L and hi>=r.lower_volume_L then return true end
 end end
 return false
end
-- Build display data with explicit unit conversion and fixed row selection.
-- Filtering/ranking cannot alter chemistry or basis. First derivatives are
-- secants; phase-event and unresolved intervals remain visibly invalid.
function M.view(a,options)
 M.verify(a);local o=options or {}
 util.fields(o,{quantity=true,derivative=true,species=true,reactions=true,order=true,top=true,minimum=true,
  relative_minimum=true,score_floor=true,x_unit=true,y_unit=true,point=true},'reaction view')
 local q=o.quantity or 'reaction extent';local derivative=o.derivative or 0
 assert(derivative==0 or derivative==1,'Only derivative 0 or 1 is supported')
 assert(q=='reaction extent' or q=='reaction contribution' or q=='reaction score' or q=='species change','Unknown reaction quantity')
 local index
 if q=='reaction contribution' or q=='species change' then
  for i,r in ipairs(a.rows) do if r.id==o.species then index=i end end
  assert(index,'Reaction contribution/change needs a retained species')
 end
 local xscale=assert(({L=1,mL=1000,uL=1e6})[o.x_unit or 'mL'],'Unknown reaction x unit')
 local yunit=o.y_unit or (q=='reaction score' and '1' or 'mol')
 local yscale=q=='reaction score' and ({['1']=1,['percent']=100})[yunit] or ({mol=1,mmol=1000})[yunit]
 assert(yscale,'Unknown reaction y unit')
 local floor=o.score_floor or 1e-12;util.number(floor,'Score floor',true)
 local points=o.point and {o.point} or a.points
 assert(not o.point or derivative==0,'A single-volume bar view has no derivative; use a curve interval')
 if derivative==1 then
  local distinct={}
  for _,p in ipairs(points) do
   if #distinct==0 or p.volume_L-distinct[#distinct].volume_L>32*2^-52*a.volume_max_L then
    distinct[#distinct+1]=p
   else distinct[#distinct]=p end
  end
  points=distinct
 end
 local raw={}
 for k,pt in ipairs(points) do
  local entry={x=pt.volume_L*xscale,values={},volume_L=pt.volume_L}
  local previous=derivative==1 and points[k-1] or nil
  if derivative==0 or previous then
   local dx=previous and pt.volume_L-previous.volume_L
   local valid=not previous or dx>32*2^-52*a.volume_max_L and not blocked(a,previous.volume_L,pt.volume_L)
   if previous then entry.x=(pt.volume_L+previous.volume_L)/2*xscale end
   local denominator=0
   for _,id in ipairs(a.basis) do
    local value=pt.extents[id]
    if previous then value=(value-previous.extents[id])/dx end
    entry.values[id]=valid and value or false;denominator=denominator+math.abs(value)
   end
   if q=='species change' then
    local value=pt.changes[o.species]
    if previous then value=(value-previous.changes[o.species])/dx end
    entry.values={change=valid and value or false}
   else
    for _,id in ipairs(a.basis) do
     local v=entry.values[id]
     if v~=false then
      if q=='reaction score' then v=denominator>floor and math.abs(v)/denominator or false
      elseif q=='reaction contribution' then v=v*a.by_id[id].coefficients[index] end
     end
     entry.values[id]=v
    end
   end
   for id,v in pairs(entry.values) do if v~=false then
    entry.values[id]=v*yscale/(previous and q~='reaction score' and xscale or 1)
   end end
   raw[#raw+1]=entry
  end
 end
 local selected=util.copy(o.reactions or (q=='species change' and {'change'} or a.basis))
 local seen,scores={},{}
 for _,id in ipairs(selected) do
  assert(not seen[id],'Duplicate displayed reaction');seen[id]=true
  assert(q=='species change' and id=='change' or a.by_id[id] and a.by_id[id].status=='basis','Reaction has no unique extent in this basis: '..id)
  local score=0;for _,pt in ipairs(raw) do if pt.values[id]~=false then score=math.max(score,math.abs(pt.values[id])) end end;scores[id]=score
 end
 local order=o.order or 'basis';assert(order=='basis' or order=='magnitude','Unknown reaction order')
 if order=='magnitude' then table.sort(selected,function(x,y) return scores[x]>scores[y] or scores[x]==scores[y] and x<y end) end
 local minimum=o.minimum or 0;local relative=o.relative_minimum or 0;local top=o.top or #selected
 util.number(minimum,'Display minimum');util.number(relative,'Relative display minimum');assert(relative<=1,'Relative display minimum must be <= 1')
 util.number(top,'Top reactions');assert(top%1==0,'Top reactions must be an integer')
 local maximum=0;for _,x in pairs(scores) do maximum=math.max(maximum,x) end
 local kept={};for _,id in ipairs(selected) do if #kept<top and scores[id]>=minimum and scores[id]>=relative*maximum then kept[#kept+1]=id end end
 local visible={};for _,id in ipairs(kept) do visible[id]=true end
 local omitted=0
 for _,pt in ipairs(raw) do local sum=0;for id,v in pairs(pt.values) do if not visible[id] and v~=false then sum=sum+math.abs(v) end end;omitted=math.max(omitted,sum) end
 return {reactions=kept,points=raw,scores=scores,maximum_omitted_absolute_sum=omitted,quantity=q,
  derivative=derivative,x_unit=o.x_unit or 'mL',y_unit=yunit,analysis_fingerprint=a.fingerprint}
end
return M
