-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Reviewable inventories and measured selection changes. Pure Lua, no I/O.
local util=require('luatitration-util')
local M={}
local function calculation() return require('luatitration-calculation') end

function M.describe(db,s)
 calculation().verify(db,s)
 local meta=db.metadata()
 local rows=util.copy(s.inventory or {})
 if not s.inventory then
  for _,id in ipairs(s.candidates) do
   local pool=s.profile.assignment[id]
   local a,b
   if s.preparation.model=='redox-couples' then
    a=s.initial_mol[id] or 0;b=s.burette_mol_L[id] or 0
    if s.profile.redox=='on' then
     for _,pair in ipairs(s.profile.pairs) do if id==pair.ox or id==pair.red then
      a=(s.initial_mol[pair.ox] or 0)+(s.initial_mol[pair.red] or 0)
      b=(s.burette_mol_L[pair.ox] or 0)+(s.burette_mol_L[pair.red] or 0)
     end end
    end
   else a=s.initial_mol[pool] or 0;b=s.burette_mol_L[pool] or 0 end
   rows[#rows+1]={id=id,status='retained',required=true,reason='required by declared profile',
    support=(id==s.profile.proton or id==s.profile.hydroxide) and 'solvent' or
     a>0 and (b>0 and 'both vessels' or 'initial beaker') or 'burette'}
  end
 end
 table.sort(rows,function(a,b) return a.id<b.id end)
 local retained,excluded=0,0
 for _,r in ipairs(rows) do
  local source=db.get(r.id)
  r.species=db.label(r.id);r.phase=source.phase;r.source_lines=source.source_lines
  r.source_reference=source.source_reference
  if meta.discovery_contract then
   r.source_conditions=source.source_conditions_raw
   if source.phase=='aqueous' and not source.reference and source.source_conditions_raw~='0.00 25.0' then
    r.condition_warning=source.review_note
   end
  end
  if r.status=='retained' then retained=retained+1 else excluded=excluded+1 end
 end
 local selected={};for _,id in ipairs(s.candidates) do selected[id]=true end
 local definitions={}
 for _,id in ipairs(db.dependencies(s.candidates)) do if not selected[id] then
  local r=db.get(id)
  definitions[#definitions+1]={id=id,species=db.label(id),phase=r.phase,source_lines=r.source_lines}
 end end
 return {rows=rows,retained=retained,excluded=excluded,definitions=definitions,
  fingerprint='inventory-v1:'..util.sha256(s.fingerprint),
  scope=s.profile.network_compiler=='upstream-atomic-v1' and s.profile.discovery.scope or (s.profile.network_compiler=='fixed-pools-v1' and s.profile.redox=='off' and
   'source-declared fixed-pool network' or 'reviewed profile')..'; support indicates conserved-pool reachability, not equilibrium presence'}
end

-- Account for the complete loaded catalogue against a verified physical input.
-- Nonnegative conserved pools establish necessary support, never positive
-- equilibrium presence. Elemental support outside that contract is deliberately
-- weaker; transferred material has no reconstructed elemental tally.
function M.support(db,s)
 calculation().verify(db,s)
 local selected={};for _,r in ipairs(M.describe(db,s).rows) do selected[r.id]=r end
 local definitions={};for _,id in ipairs(db.dependencies(s.candidates)) do definitions[id]=true end
 for _,id in ipairs(db.metadata().reference_only_species or {}) do definitions[id]=true end
 local result={records={},counts={},domain=util.copy(s.profile.analytical_domain or {}),
  qualified_pH=util.copy(s.profile.qualified_pH),domain_is_complete=false,
  state_validation_required=true,source=s.database.id,content_sha256=s.database.content_sha256,
  redox=s.profile.redox,phases=s.profile.phases,parameters=util.copy(s.profile.source_parameters or {}),
  scope='Necessary input support in the loaded source; no unrestricted upstream discovery'}
 if s.profile.discovery then result.scope=s.profile.discovery.scope end
 local transfer=s.preparation.beaker.transfer
 if transfer then
  result.previous_stage={fingerprint=transfer.fingerprint,history=util.copy(transfer.history),
   source_contract_checked=true,state_validation_required=true}
 end
 for _,id in ipairs(db.ids()) do
  local row=db.get(id);local admitted=s.profile.assignment[id];local chosen=selected[id]
  local r={id=id,species=db.label(id),phase=row.phase,source_lines=row.source_lines}
  if chosen then
   r.status=chosen.status;r.reason=chosen.reason;r.support=chosen.support
  elseif row.status=='quarantined' then
   r.status='quarantined';r.reason='source record has unresolved defects'
  elseif definitions[id] then
   r.status='definition-only';r.reason='thermodynamic reference, not a retained reaction species'
  elseif type(admitted)=='table' and admitted.a then
   r.status='outside-input-support';r.missing_pools={}
   for i=2,#s.initial_mol do
    if admitted.a[i]>0 and s.initial_mol[i]==0 and s.burette_mol_L[i]==0 then
     r.missing_pools[#r.missing_pools+1]=s.profile.components[i]
    end
   end
   r.reason='absent conserved pools: '..table.concat(r.missing_pools,', ')
   -- Compatibility profiles may not expose matrix columns. Do not infer a
   -- reason from elemental matches or an unrelated pool representation.
   if #r.missing_pools==0 then r.status='not-selected';r.reason='not retained by this profile' end
  else
   r.status=s.profile.discovery and 'not-reached' or 'not-admitted'
   r.reason=s.profile.discovery and 'not reached by upstream reaction closure from these inputs' or 'outside the permitted source reaction contract'
   local atoms=s.preparation.beaker.solute_atoms_mol
   if row.atoms and atoms then
    local supported=true
    for element,n in pairs(row.atoms) do
     if n~=0 and element~='H' and element~='O' and (atoms[element] or 0)==0
      and ((s.preparation.burette.atoms_mol_L or {})[element] or 0)==0 then supported=false end
    end
    r.elemental_support=supported and 'possible; reaction reachability unestablished' or 'absent'
   else r.elemental_support='indeterminate; no complete elemental tally' end
  end
  result.records[#result.records+1]=r
  result.counts[r.status]=(result.counts[r.status] or 0)+1
 end
 return result
end

-- Complete preflight text, separate from TeX I/O and from publication of a
-- successful result. Definition-only species do not re-enter equilibrium.
function M.report(db,s,result)
 if result then
  calculation().verify_result(db,result)
  assert(result.inspection.fingerprint==s.fingerprint,'Report calculation and inspection differ')
 end
 local review=M.describe(db,s)
 local lines={result and 'luatitration inventory for verified calculated snapshot' or 'luatitration inventory before solve',
  'Database: '..s.database.id..'; content SHA256: '..s.database.content_sha256,
  'Inventory fingerprint: '..review.fingerprint,
  'Redox: '..s.profile.redox..'; phases: '..(s.profile.phases or 'aqueous'),
  'Activity model: '..s.profile.activity_model..'; scale: '..(s.profile.concentration_scale or 'mol/L'),
  'Temperature (K): '..s.preparation.temperature_K,
  'Inventory scope: '..review.scope}
 for _,event in ipairs((s.profile.discovery or {}).trace or {}) do
  local reason=event.reason
  lines[#lines+1]='Discovery: '..db.label(event.id)..'; '..(type(reason)=='string' and reason or
   (reason.direction..' of '..reason.record..'; prerequisites: '..table.concat(reason.prerequisites,', ')..
    '; source lines '..table.concat(reason.source_lines,',')))
 end
 for _,note in ipairs(s.limitations or {}) do lines[#lines+1]='Scope: '..note end
 for _,row in ipairs(review.rows) do
  lines[#lines+1]=row.species..' ['..row.phase..']: '..row.status..'; '..row.reason..'; '..row.support..
   '; source lines '..table.concat(row.source_lines,',')
  if row.condition_warning then lines[#lines+1]='Source condition warning for '..row.species..': '..row.condition_warning end
 end
 local definitions={}
 for _,r in ipairs(review.definitions) do definitions[#definitions+1]=r.species end
 lines[#lines+1]='Thermodynamic definitions only (not equilibrium species): '..table.concat(definitions,', ')
 local support=M.support(db,s)
 lines[#lines+1]='Loaded-source admission audit: '..support.scope
 for _,r in ipairs(support.records) do
  if r.status~='retained' and r.status~='excluded' and r.status~='definition-only' then
   lines[#lines+1]=r.species..': '..r.status..'; '..r.reason..
    (r.elemental_support and '; elemental support: '..r.elemental_support or '')
  end
 end
 if support.previous_stage then
  lines[#lines+1]='Previous preparation: '..support.previous_stage.fingerprint..
   '; source/redox/conservation contract checked; '..(result and 'stored equilibria verified' or 'numerical state validation pending')
  for _,event in ipairs(support.previous_stage.history or {}) do
   lines[#lines+1]='Preparation history: '..event.operation
  end
 end
 lines[#lines+1]='Source parameters: '..util.canonical(support.parameters)
 lines[#lines+1]='Available domain metadata (not exhaustive): '..util.canonical({domain=support.domain,qualified_pH=support.qualified_pH})
 lines[#lines+1]=result and 'Source validity: stored accepted points verified; finite sampled domain only.' or
  'Source validity: state-dependent bounds and stock homogeneity still require numerical validation.'
 lines[#lines+1]=result and 'luatitration inventory end; calculated snapshot verified' or
  'luatitration inventory end; numerical calculation has not yet succeeded'
 return table.concat(lines,'\n')
end

function M.compare(db,reference,alternative,options)
 local calc=calculation();calc.verify_result(db,reference);calc.verify_result(db,alternative)
 local a,b=reference.inspection,alternative.inspection
 assert(a.preparation.model=='equilibrium' or a.preparation.model=='complex-solid' or a.preparation.model=='molal-solid' or a.preparation.model=='dozzzaqueux',
  'Selection comparisons require an ideal matrix network')
 assert(util.canonical(a.preparation)==util.canonical(b.preparation),'Comparison requires the same physical preparation')
 local function chemistry(s)
  local p=util.copy(s.profile);p.aqueous=nil;p.solids=nil
  if p.network_compiler=='fixed-pools-v1' and p.redox=='off' then
   -- Numerical rebasing is derived from a selection, not new chemistry.
   p.redundant_balances=nil;p.seed_from_species=nil;p.charge_protons=nil
  end
  return util.canonical(p)
 end
 assert(chemistry(a)==chemistry(b),'Comparison requires identical thermodynamic profiles')
 options=util.copy(options or {});util.fields(options,{samples=true},'selection comparison')
 local n=options.samples or 41;util.number(n,'Comparison samples',true)
 assert(n%1==0 and n>=2 and n<=10001,'Comparison samples must be an integer from 2 to 10001')
 local volumes={};local vmax=a.preparation.volume_max_L
 for i=0,n-1 do volumes[vmax*i/(n-1)]=true end
 for _,c in ipairs({reference,alternative}) do
  for _,event in ipairs(c.phase_events or {}) do
   volumes[event.lower_volume_L]=true;volumes[event.upper_volume_L]=true
   volumes[(event.lower_volume_L+event.upper_volume_L)/2]=true
  end
 end
 local cache={{},{}}
 for k,c in ipairs({reference,alternative}) do for _,pt in ipairs(c.points) do cache[k][pt.delivered_volume_L]=pt end end
 local ids={};for _,s in ipairs({a,b}) do for _,id in ipairs(s.candidates) do ids[id]=true end end
 local result={samples=n,probe_count=0,max_pH_difference=0,max_concentration_difference_mol_L=0,
  max_solid_amount_difference_mol=0,max_aqueous_amount_difference_mol=0,
  reference_fingerprint=reference.fingerprint,alternative_fingerprint=alternative.fingerprint,
  species={},phase_events={},phase_presence_differences=0,
  scope='fresh equilibria on a finite common grid plus detected event brackets; no continuous bound or automatic approval'}
 for _,id in ipairs(util.keys(ids)) do result.species[#result.species+1]={id=id,phase=db.get(id).phase,max_difference=0,volume_L=0} end
 for _,v in ipairs(util.keys(volumes)) do
  local pts={}
  for k,s in ipairs({a,b}) do pts[k]=cache[k][v] or calc.point(db,s,v) end
  result.probe_count=result.probe_count+1
  local difference=math.abs(pts[1].pH-pts[2].pH)
  if difference>result.max_pH_difference then result.max_pH_difference=difference;result.pH_volume_L=v end
  for _,r in ipairs(result.species) do
   local field=r.phase=='solid' and 'solid_amounts_mol' or 'concentrations_mol_L'
   local d=math.abs((pts[1][field][r.id] or 0)-(pts[2][field][r.id] or 0))
   if d>r.max_difference then r.max_difference=d;r.volume_L=v end
   if r.phase=='solid' then
    result.max_solid_amount_difference_mol=math.max(result.max_solid_amount_difference_mol,d)
    if (not not pts[1].solid_present[r.id])~=(not not pts[2].solid_present[r.id]) then
     result.phase_presence_differences=result.phase_presence_differences+1
    end
   else
    result.max_concentration_difference_mol_L=math.max(result.max_concentration_difference_mol_L,d)
    result.max_aqueous_amount_difference_mol=math.max(result.max_aqueous_amount_difference_mol,d*pts[1].volume_L)
   end
  end
 end
 -- Match each phase/kind in volume order, retaining unmatched events explicitly.
 local groups={}
 for side,c in ipairs({reference,alternative}) do
  for _,event in ipairs(c.phase_events or {}) do
   local key=event.species..':'..event.kind;groups[key]=groups[key] or {{},{}}
   table.insert(groups[key][side],event)
  end
 end
 for _,key in ipairs(util.keys(groups)) do
  local g=groups[key]
  for _,list in ipairs(g) do table.sort(list,function(x,y) return x.lower_volume_L<y.lower_volume_L end) end
  for i=1,math.max(#g[1],#g[2]) do
   local x,y=g[1][i],g[2][i];local r={species=(x or y).species,kind=(x or y).kind,
    status=x and (y and 'matched' or 'removed') or 'added',reference=util.copy(x),alternative=util.copy(y)}
   if x and y then r.shift_lower_L=y.lower_volume_L-x.upper_volume_L;r.shift_upper_L=y.upper_volume_L-x.lower_volume_L end
   result.phase_events[#result.phase_events+1]=r
  end
 end
 result.fingerprint=util.sha256(util.canonical(result));return result
end

function M.simplify(db,reference,request,exclusions,options,before_solve)
 local calc=calculation();calc.verify_result(db,reference)
 assert(calc.inspect(db,request).fingerprint==reference.inspection.fingerprint,'Original request does not match the reference')
 local model=reference.inspection.preparation.model
 assert(model=='equilibrium' or model=='complex-solid' or model=='molal-solid' or model=='dozzzaqueux','Simplification requires a matrix equilibrium profile')
 util.list(exclusions,'Trial exclusions');assert(#exclusions>0,'Trial exclusions must not be empty')
 local raw=util.copy(request);raw.species_policy=nil;raw.inventory_fingerprint=nil;raw.only_species=nil
 raw.exclude_species=util.copy(reference.inspection.excluded_species or {})
 local seen={};for _,id in ipairs(raw.exclude_species) do seen[id]=true end
 for _,name in ipairs(exclusions) do
  local id=db.resolve(name);assert(not seen[id],'Duplicate or already excluded trial species: '..name)
  seen[id]=true;raw.exclude_species[#raw.exclude_species+1]=id
 end
 local inspected=calc.inspect(db,raw)
 if before_solve then before_solve(util.copy(inspected)) end
 local alternative=calc.calculate(db,inspected,reference.options)
 local comparison=M.compare(db,reference,alternative,options)
 return {request=raw,inspection=inspected,calculation=alternative,comparison=comparison}
end
return M
