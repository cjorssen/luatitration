-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Ideal aqueous/pure-solid equilibrium with finite inventories.
-- Coordinates: charge, then nonnegative conserved pools. No engine services.
local util=require('luatitration-util')
local M={}
local LN10=math.log(10)
local BALANCE=2e-10
-- Keep phase acceptance well below the cross-assemblage state comparison.
-- A looser SI window admitted both sides of a disappearance and could make
-- amplified trace-complex differences look like distinct equilibria.
local SATURATION=2e-10
local AMOUNT=2e-10 -- fraction of the limiting inventory, NOT an absolute mol cutoff
local function dot(a,b) local v=0;for i=1,#a do v=v+a[i]*b[i] end;return v end
local function zeros(n) local a={};for i=1,n do a[i]=0 end;return a end
local function finite(x) return type(x)=='number' and x==x and math.abs(x)<math.huge end
-- Row equilibration and pivoting. A singular system is a reported failure.
local function linear(a,b)
 local n=#b;a=util.copy(a);b=util.copy(b)
 for i=1,n do
  local scale=0;for j=1,n do scale=math.max(scale,math.abs(a[i][j])) end
  if scale==0 then return nil end
  for j=1,n do a[i][j]=a[i][j]/scale end;b[i]=b[i]/scale
 end
 for k=1,n do
  local p=k;for i=k+1,n do if math.abs(a[i][k])>math.abs(a[p][k]) then p=i end end
  if math.abs(a[p][k])<1e-14 then return nil end
  a[k],a[p]=a[p],a[k];b[k],b[p]=b[p],b[k]
  for i=k+1,n do
   local f=a[i][k]/a[k][k]
   for j=k+1,n do a[i][j]=a[i][j]-f*a[k][j] end
   b[i]=b[i]-f*b[k];a[i][k]=0
  end
 end
 local x={}
 for i=n,1,-1 do local v=b[i];for j=i+1,n do v=v-a[i][j]*x[j] end;x[i]=v/a[i][i];if not finite(x[i]) then return nil end end
 return x
end
-- Fit independent ionic reference rows to seed potentials or a charge basis.
local function species_seed(aqueous,totals,pH,charge_basis,protons)
 local basis={}
 for _,r in ipairs(aqueous) do
  local row={};local cap=math.huge
  for i=2,#totals do
   row[i-1]=r.a[i]
   if r.a[i]>0 then cap=math.min(cap,totals[i]/r.a[i]) end
  end
  if cap<math.huge then
   local value=charge_basis and (r.a[1]-((protons or {})[r.id] or 0)) or math.log(cap,10)-r.log_beta+r.a[1]*pH
   for _,b in ipairs(basis) do
    local f=row[b.pivot]
    for j=b.pivot,#row do row[j]=row[j]-f*b.row[j] end
    value=value-f*b.value
   end
   local pivot
   for j=1,#row do if math.abs(row[j])>1e-12 then pivot=j;break end end
   if pivot then
    local divisor=row[pivot];for j=pivot,#row do row[j]=row[j]/divisor end
    basis[#basis+1]={pivot=pivot,row=row,value=value/divisor}
    table.sort(basis,function(a,b) return a.pivot<b.pivot end)
   end
  end
 end
 assert(#basis==#totals-1,'Incomplete independent species seed')
 local a,b={},{};for i,r in ipairs(basis) do a[i]=r.row;b[i]=r.value end
 local values=assert(linear(a,b),'Singular species seed')
 local seed={-pH};for _,v in ipairs(values) do seed[#seed+1]=v end
 return seed
end

-- Reduce saturation equations; distinguish inconsistent from dependent rows.
local function phase_rank(phases,n)
 local rows={}
 for _,r in ipairs(phases) do
  local a=util.copy(r.a);a[n+1]=-r.log_beta
  for _,p in ipairs(rows) do
   local f=a[p.pivot];for j=p.pivot,n+1 do a[j]=a[j]-f*p[j] end
  end
  local k;for j=1,n do if math.abs(a[j])>1e-10 then k=j;break end end
  if not k then
   if math.abs(a[n+1])>SATURATION then return 'inconsistent' end
   return 'dependent'
  end
  local d=a[k];for j=k,n+1 do a[j]=a[j]/d end;a.pivot=k
  rows[#rows+1]=a;table.sort(rows,function(x,y) return x.pivot<y.pivot end)
 end
 return 'independent',rows
end
-- Project a trial seed onto its independent, linear saturation constraints.
-- Pure phases have zero charge, so this preserves the trial proton potential.
local function phase_seed(phases,seed)
 local status,rows=phase_rank(phases,#seed)
 if status~='independent' or #rows==0 then return nil end
 local x=util.copy(seed);local n=#seed
 for i=#rows,1,-1 do
  local row=rows[i];local value=row[n+1]
  for j=row.pivot+1,n do value=value-row[j]*x[j] end
  x[row.pivot]=value
 end
 return x
end
local function capacity(row,totals)
 local cap=math.huge
 for i=2,#totals do if row.a[i]>0 then cap=math.min(cap,totals[i]/row.a[i]) end end
 return cap
end
-- Proportional solid stoichiometries share one saturation direction. If q.a
-- is factor*r.a and q.log_beta > factor*r.log_beta, saturation of r would
-- supersaturate q. Thus r cannot be present at equilibrium. Keep every phase
-- in the final certificate; prune only its active-assemblage attempts.
local function competing_phases(solids)
 local kept,proofs={},{}
 for _,r in ipairs(solids) do
  local pivot;for i=2,#r.a do if r.a[i]>0 then pivot=i;break end end
  local witness
  for _,q in ipairs(solids) do
   if q~=r and q.a[pivot]>0 then
    local factor=q.a[pivot]/r.a[pivot];local same=true
    for i=1,#r.a do if q.a[i]~=factor*r.a[i] then same=false;break end end
    if same and q.log_beta-factor*r.log_beta>SATURATION*(1+factor) then witness=q.id;break end
   end
  end
  if witness then proofs[#proofs+1]={species=r.id,dominating_phase=witness,reason='strictly dominated proportional saturation equation'}
  else kept[#kept+1]=r end
 end
 return kept,proofs
end
local function fixed(aqueous,phases,totals,seed,charges,differences)
 local n,m=#totals,#phases
 local function subtract(values,i)
  local d=differences[i]
  if type(d)=='number' then return values[i]-values[d] end
  local value=values[i]
  for _,term in ipairs(d or {}) do value=value-term.weight*values[term.index] end
  return value
 end
 local function balance_coefficient(r,i)
  if i~=1 then return subtract(r.a,i) end
  local h=r.a[1];for j=2,n do h=h-charges[j]*r.a[j] end;return h
 end
 local proton_total=0;for j=2,n do proton_total=proton_total-charges[j]*totals[j] end
 local status=phase_rank(phases,n)
 if status~='independent' then return nil,status end
 local x=util.copy(seed);for k=1,m do x[n+k]=0 end
 local caps={};for k,r in ipairs(phases) do caps[k]=capacity(r,totals) end
 local function evaluate(y,jacobian)
  local f=zeros(n+m);local scales=zeros(n+m);local J={}
  if jacobian then for i=1,n+m do J[i]=zeros(n+m) end end
  for i=1,n do
   local target=subtract(totals,i)
   f[i]=-target;scales[i]=math.abs(target)
  end
  f[1]=-proton_total;scales[1]=math.abs(proton_total)
  for _,r in ipairs(aqueous) do
   local logc=r.log_beta;for i=1,n do logc=logc+r.a[i]*y[i] end
   if not finite(logc) or logc>280 or logc< -300 then return nil end
   local c=10^logc
   for i=1,n do
    local coefficient=balance_coefficient(r,i)
    f[i]=f[i]+coefficient*c
    if i==1 or differences[i] then scales[i]=scales[i]+math.abs(coefficient)*c end
    if J[i] then for j=1,n do J[i][j]=J[i][j]+LN10*coefficient*r.a[j]*c end end
   end
  end
  for k,r in ipairs(phases) do
   for i=1,n do
    local coefficient=balance_coefficient(r,i)
    f[i]=f[i]+coefficient*y[n+k]*caps[k]
    if i==1 or differences[i] then scales[i]=scales[i]+math.abs(coefficient*y[n+k]*caps[k]) end
    if J[i] then J[i][n+k]=coefficient*caps[k];J[n+k][i]=r.a[i] end
   end
   f[n+k]=r.log_beta;for i=1,n do f[n+k]=f[n+k]+r.a[i]*y[i] end
   scales[n+k]=1
  end
  local merit=0
  for i=1,n+m do
   if scales[i]==0 or not finite(f[i]) then return nil end
   f[i]=f[i]/scales[i];merit=math.max(merit,math.abs(f[i]))
   if J[i] then for j=1,n+m do J[i][j]=J[i][j]/scales[i] end end
  end
  return merit,f,J
 end
 for iteration=1,180 do
  local merit,f,J=evaluate(x,true)
  if not merit then return nil,'arithmetic range' end
  if merit<1e-12 then
   local amounts={};for k,r in ipairs(phases) do amounts[r.id]=x[n+k]*caps[k] end
   return {potentials=x,solid_concentrations=amounts,iterations=iteration},'converged'
  end
  for i=1,#f do f[i]=-f[i] end
  local step=linear(J,f);if not step then return nil,'singular Newton system' end
  local size=0;for i=1,n do size=math.max(size,math.abs(step[i])) end
  local alpha=math.min(1,4/math.max(size,1e-30));local accepted=false
  for _=1,45 do
   local nextx={};for i=1,n+m do nextx[i]=x[i]+alpha*step[i] end
   local nextmerit=evaluate(nextx,false)
   if nextmerit and (nextmerit<merit*(1-1e-4*alpha) or nextmerit<1e-12) then x=nextx;accepted=true;break end
   alpha=alpha/2
  end
  if not accepted then return nil,'line search stalled' end
 end
 return nil,'iteration limit'
end

-- Independent acceptance from returned concentrations, not Newton residuals.
local function certify(aqueous,solids,totals,c,s,x)
 local sums=zeros(#totals);local charge_scale=0;local action=0
 for _,r in ipairs(aqueous) do
  local v=c[r.id];if not finite(v) or v<=0 then return nil,'invalid aqueous concentration' end
  action=math.max(action,math.abs(math.log(v,10)-r.log_beta-dot(r.a,x)))
  for i=1,#totals do sums[i]=sums[i]+r.a[i]*v end
  charge_scale=charge_scale+math.abs(r.a[1])*v
 end
 local saturation={};local maxsi=-math.huge;local active={}
 for _,r in ipairs(solids) do
  local v=s[r.id] or 0;local cap=capacity(r,totals)
  if not finite(v) or v< -AMOUNT*cap then return nil,'negative solid amount' end
  -- Only round a negative Newton noise amount, then recompute balances.
  if v<0 then v=0;s[r.id]=0 end
  for i=1,#totals do sums[i]=sums[i]+r.a[i]*v end
  local si=r.log_beta+dot(r.a,x);saturation[r.id]=si;maxsi=math.max(maxsi,si)
  if si>SATURATION then return nil,'supersaturated absent or active phase' end
  if v>AMOUNT*cap and math.abs(si)>SATURATION then return nil,'unsaturated present phase' end
  if math.abs(si)<=SATURATION then active[#active+1]=r end
 end
 if phase_rank(active,#totals)=='dependent' then return nil,'degenerate saturated phases: amounts are not uniquely determined' end
 local balance=0
 for i=2,#totals do balance=math.max(balance,math.abs(sums[i]-totals[i])/totals[i]) end
 local charge=math.abs(sums[1])/charge_scale
 if not finite(charge) or balance>BALANCE or charge>BALANCE or action>1e-9 then return nil,'independent balance or mass-action check' end
 return {relative_component_balance=balance,relative_charge=charge,charge_mol_L=sums[1],
  log_mass_action=action,max_saturation_index=maxsi> -math.huge and maxsi or nil,saturation_indices=saturation,
  balance_tolerance=BALANCE,saturation_tolerance=SATURATION,relative_amount_tolerance=AMOUNT}
end

-- model: components={ids}, aqueous/solids={{id,a={charge,pools...},log_beta}}.
-- totals are concentrations of pools; charge total must be zero.
function M.solve(model,totals,progress)
 assert(type(model)=='table' and type(totals)=='table','Equilibrium model and totals are required')
 assert(#totals==#model.components and totals[1]==0,'Charge-zero component vector required')
 if model.redundant_balances then
  -- The Fe/Ce network retains both oxidized and reduced inventories to expose
  -- exact boundary zeros. Remove dependent equalities on that feasible face,
  -- then verify every original balance independently after the solve.
  local rows,ids={},{}
  for _,kind in ipairs({'aqueous','solids'}) do for _,r in ipairs(model[kind]) do
   assert(type(r.id)=='string' and not ids[r.id],'Duplicate or invalid equilibrium species');ids[r.id]=true
   assert(#r.a==#totals and finite(r.log_beta),'Invalid thermodynamic row')
   local reachable,positive=true,false
   for i=1,#totals do
    assert(finite(r.a[i]) and (i==1 or r.a[i]>=0),'Invalid conservation coefficient')
    if i>1 and r.a[i]>0 then positive=true end
    if i>1 and totals[i]==0 and r.a[i]>0 then reachable=false end
   end
   if kind=='solids' then assert(r.a[1]==0 and positive,'A pure solid must be neutral and consume a finite pool') end
   if reachable then rows[#rows+1]=r end
  end end
  local basis,indices={},{}
  local order,slots,ranked={},{},{}
  for i,name in ipairs(model.components) do
   order[i]=i
   if (model.rank_by_total or {})[name] then
    assert(i>1,'Charge must remain the first independent balance')
    slots[#slots+1]=i;ranked[#ranked+1]=i
   end
  end
  -- Retain a small electron inventory before its large redundant complement.
  -- Otherwise a relative residual on the latter can lose the trace former.
  table.sort(ranked,function(a,b) return totals[a]<totals[b] or (totals[a]==totals[b] and a<b) end)
  for k,i in ipairs(slots) do order[i]=ranked[k] end
  for _,i in ipairs(order) do
   util.number(totals[i],'Original component total')
   local row={};for j,r in ipairs(rows) do row[j]=r.a[i] end
   local value,scale=totals[i],math.abs(totals[i])
   for _,b in ipairs(basis) do
    local f=row[b.pivot]
    for j=b.pivot,#rows do row[j]=row[j]-f*b.row[j] end
    value=value-f*b.value;scale=scale+math.abs(f*b.value)
   end
   local pivot
   for j=1,#rows do if math.abs(row[j])>1e-12 then pivot=j;break end end
   if pivot then
    local divisor=row[pivot];for j=pivot,#rows do row[j]=row[j]/divisor end
    basis[#basis+1]={pivot=pivot,row=row,value=value/divisor}
    table.sort(basis,function(a,b) return a.pivot<b.pivot end)
    indices[#indices+1]=i
   else assert(math.abs(value)<=BALANCE*math.max(scale,1e-300),'Inconsistent dependent conservation balances') end
  end
  assert(indices[1]==1,'Charge balance must be independent')
  local reduced=util.copy(model);reduced.redundant_balances=nil
  reduced.zero_balance_components=util.copy(model.zero_balance_components or {})
  for i,name in ipairs(model.components) do
   if totals[i]==0 then reduced.zero_balance_components[name]=true end
  end
  reduced.components={};reduced.master_charges={};local target={}
  for k,i in ipairs(indices) do
   reduced.components[k]=model.components[i];target[k]=totals[i]
   reduced.master_charges[k]=(model.master_charges or {})[i] or 0
  end
  local active={};for _,r in ipairs(rows) do active[r.id]=true end
  for _,kind in ipairs({'aqueous','solids'}) do
   reduced[kind]={}
   for _,r in ipairs(model[kind]) do if active[r.id] then
    local copy=util.copy(r);copy.a={}
    for k,i in ipairs(indices) do copy.a[k]=r.a[i] end
    reduced[kind][#reduced[kind]+1]=copy
   end end
  end
  -- Subtract only a verified linear combination of retained pool balances.
  -- Proton-coupled profiles declare the residual proton coefficients; ionic
  -- profiles retain the stricter zero-residual identity. The certificate still
  -- checks original charge, all original pools and every allowed phase.
  if model.seed_from_species then
   reduced.master_charges=species_seed(reduced.aqueous,target,0,true,model.charge_protons)
   reduced.master_charges[1]=1
   for _,r in ipairs(reduced.aqueous) do
    local charge,has_pool=0,false
    for i=2,#r.a do charge=charge+r.a[i]*reduced.master_charges[i];has_pool=has_pool or r.a[i]>0 end
    local protons=(model.charge_protons or {})[r.id] or 0
    assert(finite(protons),'Invalid reviewed proton coefficient')
    assert(not has_pool or math.abs(charge+protons-r.a[1])<1e-12,'Unreviewed ionic charge basis')
   end
  end
  local result=M.solve(reduced,target,progress)
  for _,kind in ipairs({'aqueous','solids'}) do
   local values=kind=='aqueous' and result.concentrations or result.solid_concentrations
   for _,r in ipairs(model[kind]) do if not active[r.id] then
    values[r.id]=0
    -- Keep zero-inventory phases visible in the final certificate, just as
    -- in the nonredundant path. false denotes an unavailable finite SI.
    if kind=='solids' then result.diagnostics.saturation_indices[r.id]=false end
   end end
  end
  for i,total in ipairs(totals) do
   local sum,scale=0,math.abs(total)
   for _,kind in ipairs({'aqueous','solids'}) do
    local values=kind=='aqueous' and result.concentrations or result.solid_concentrations
    for _,r in ipairs(model[kind]) do local term=r.a[i]*values[r.id];sum=sum+term;scale=scale+math.abs(term) end
   end
   assert(math.abs(sum-total)<=BALANCE*math.max(scale,1e-300),'Original conservation balance failed after reduction')
  end
  result.diagnostics.independent_components=indices
  result.diagnostics.original_balances_checked=#totals
  return result
 end
 local keep={1};for i=2,#totals do util.number(totals[i],'Component total');if totals[i]>0 then keep[#keep+1]=i end end
 local t={};for _,i in ipairs(keep) do t[#t+1]=totals[i] end
 local aq,solids,zero={},{},{}
 local ids={}
 for _,kind in ipairs({'aqueous','solids'}) do
  for _,r in ipairs(model[kind]) do
   assert(type(r.id)=='string' and not ids[r.id],'Duplicate or invalid equilibrium species');ids[r.id]=true
   assert(#r.a==#totals and finite(r.log_beta),'Invalid thermodynamic row')
   local allowed=true;local positive=false
   for i=1,#totals do
    assert(finite(r.a[i]),'Invalid stoichiometric coefficient')
    if i>1 then assert(r.a[i]>=0,'Conserved pool coefficients must be nonnegative');if r.a[i]>0 then positive=true;if totals[i]==0 then allowed=false end end end
   end
   if kind=='solids' then assert(r.a[1]==0 and positive,'A pure solid must be neutral and consume a finite pool') end
   if allowed then
    local row={id=r.id,log_beta=r.log_beta,a={}}
    for _,i in ipairs(keep) do row.a[#row.a+1]=r.a[i] end
    local dest=kind=='solids' and solids or aq;dest[#dest+1]=row
   else zero[r.id]=kind end
  end
 end
 local competing,proofs=solids,{}
 if model.phase_pruning~=false then competing,proofs=competing_phases(solids) end
 local method=model.phase_search or 'auto'
 assert(method=='auto' or method=='enumerate' or method=='active-set','Unknown phase search method')
 local budget=model.phase_search_limit or 4096
 assert(finite(budget) and budget>=1 and budget%1==0,'Phase search limit must be a positive integer')
 local active_search=method=='active-set' or (method=='auto' and #competing>9)
 -- Explicit full enumeration is bounded by work, not by a phase-count gate.
 -- No floating-point bit mask is used for large inventories.
 local bounded=active_search or #competing>9 or 2^#competing>budget

 local charges={};for _,i in ipairs(keep) do charges[#charges+1]=(model.master_charges or {})[i] or 0 end
 -- A reviewed row difference avoids subtracting large redox concentrations
 -- at equivalence. Original nonnegative balances remain the acceptance test.
 local differences={};local coordinate={};local zero_coordinate=util.copy(model.zero_balance_components or {})
 for i,name in ipairs(model.components) do if totals[i]==0 then zero_coordinate[name]=true end end
 for k,i in ipairs(keep) do coordinate[model.components[i]]=k end
 for name,other in pairs(model.balance_differences or {}) do
  local i=coordinate[name]
  if type(other)=='table' and i then
   local terms,amount,available={},0,true
   for _,key in ipairs(util.keys(other)) do
    local weight=util.number(other[key],'Balance difference weight',true)
    local j=coordinate[key]
    if j then
     assert(i>1 and j>1 and i~=j,'Invalid balance difference')
     terms[#terms+1]={index=j,weight=weight};amount=amount+weight*t[j]
    elseif not zero_coordinate[key] then available=false end
   end
   if available and #terms>0 and (not model.balance_difference_window or
    math.abs(t[i]-amount)<=model.balance_difference_window*math.max(t[i],amount)) then differences[i]=terms end
  else
   local j=coordinate[other]
   if i and j then
   assert(i>1 and j>1 and i~=j,'Invalid balance difference')
   if not model.balance_difference_window or
    math.abs(t[i]-t[j])<=model.balance_difference_window*math.max(t[i],t[j]) then differences[i]=j end
   end
  end
 end
 for _,d in pairs(differences) do
  if type(d)=='number' then assert(not differences[d],'Dependent balance differences')
  else for _,term in ipairs(d) do assert(not differences[term.index],'Dependent balance differences') end end
 end
 local attempts,valid={},{};local strict_stop=false
 local function attempt(phases,mask,warm)
  util.progress(progress,{stage="assemblages",completed=#attempts,
   total=bounded and budget or 2^#competing,search=bounded and 'bounded' or 'enumeration'})
  local result,status
  if warm then
   local seed={};for i=1,#t do seed[i]=warm[i] end
   if #phases>0 then seed=phase_seed(phases,seed) end
   if seed then result,status=fixed(aq,phases,t,seed,charges,{}) end
   if result and next(differences) then result,status=fixed(aq,phases,t,result.potentials,charges,differences) end
  end
  for _,pH in ipairs({7,3,11}) do
   if result then break end
   local seed={-pH}
   -- Zero-charge virtual pools: caller supplies master-species charges.
   for k=2,#keep do seed[k]=math.log(t[k],10)+(model.master_charges and model.master_charges[keep[k]] or 0)*pH end
   if model.seed_from_species then seed=species_seed(aq,t,pH) end
   result,status=fixed(aq,phases,t,seed,charges,{})
   if result and next(differences) then
    -- Reach the equilibrium neighbourhood with ordinary scaled inventories,
    -- then resolve trace redox residuals without a flat initial merit function.
    result,status=fixed(aq,phases,t,result.potentials,charges,differences)
   end
   if result or status=='inconsistent' or status=='dependent' then break end
  end
  local original_status=status;local phase_seed_used=false
  if (model.phase_seed_recovery or (active_search and not result)) and #phases>0 and status~='inconsistent' and status~='dependent' then
   result=nil
   for _,pH in ipairs({7,3,11}) do
    local seed={-pH}
    for k=2,#keep do seed[k]=math.log(t[k],10)+(model.master_charges and model.master_charges[keep[k]] or 0)*pH end
    if model.seed_from_species then seed=species_seed(aq,t,pH) end
    seed=phase_seed(phases,seed)
    if seed then
     -- When most material is solid, rebased proton balances can subtract
     -- large solid inventories to resolve tiny aqueous charge. The original
     -- charge equation avoids that cancellation in this recovery attempt.
     local ionic_charges=zeros(#t)
     result,status=fixed(aq,phases,t,seed,ionic_charges,{})
     if result and next(differences) then result,status=fixed(aq,phases,t,result.potentials,ionic_charges,differences) end
     phase_seed_used=true
     if result then break end
    end
   end
  end
  local entry={mask=mask,status=status}
  if bounded then entry.phases={};for _,r in ipairs(phases) do entry.phases[#entry.phases+1]=r.id end end
  if phase_seed_used then entry.phase_seed_fallback=true;entry.original_status=original_status end
  attempts[#attempts+1]=entry
  if result then
   local c={};for _,r in ipairs(aq) do c[r.id]=10^(r.log_beta+dot(r.a,result.potentials)) end
   local s={};for _,r in ipairs(solids) do s[r.id]=result.solid_concentrations[r.id] or 0 end
   local x={};for i=1,#t do x[i]=result.potentials[i] end
   local diagnostic,reason=certify(aq,solids,t,c,s,x)
   entry.status=reason or 'certified'
   if diagnostic then
    valid[#valid+1]={concentrations=c,solid_concentrations=s,diagnostics=diagnostic,iterations=result.iterations}
    -- In the ideal convex problem, strictly positive aqueous concentrations
    -- are unique. Strictly undersaturated phases cannot occur in another
    -- minimizer, and certify() has checked independence of the saturated
    -- phase columns. Their amounts are therefore unique as well. This opt-in
    -- shortcut does not prune phases from acceptance; near complementarity
    -- boundaries it retains the full enumeration/cross-certificate path.
    if model.stop_on_strict_certificate and model.phase_pruning~=false and method~='enumerate' then
     strict_stop=true
     for _,r in ipairs(solids) do
      local amount=s[r.id];local cap=capacity(r,t)
      if not (amount>1e-8*cap or (amount==0 and diagnostic.saturation_indices[r.id]<-1e-6)) then strict_stop=false end
     end
     -- The caller decides whether this certificate ends the search.
    end
   end
   local saturation={};for _,r in ipairs(competing) do saturation[r.id]=r.log_beta+dot(r.a,x) end
   return {certified=diagnostic~=nil,potentials=x,amounts=s,saturation=saturation}
  end
  return {status=status}
 end
 local search_diagnostics
 if bounded then
  search_diagnostics=require('luatitration-phase-search').run(competing,budget,active_search,
   function(phases,warm) return attempt(phases,nil,warm) end,
   function(phases) return phase_rank(phases,#t)=='independent' end,
   function(r) return AMOUNT*capacity(r,t) end,SATURATION)
 else
  for mask=0,2^#competing-1 do
   local phases={};for k,r in ipairs(competing) do if math.floor(mask/2^(k-1))%2==1 then phases[#phases+1]=r end end
   attempt(phases,mask)
   if strict_stop then break end
  end
 end
 if #valid==0 and model.phase_seed_fallback and not bounded then
  -- Preserve the ordinary path (including its cost) whenever it certifies a
  -- state. Only a wholly unsuccessful search needs the recovery enumeration.
  local retry=util.copy(model);retry.phase_seed_fallback=false;retry.phase_seed_recovery=true
  local recovered=M.solve(retry,totals,progress)
  recovered.diagnostics.initial_assemblages=attempts
  return recovered
 end
 if #valid==0 then
  local message=search_diagnostics and search_diagnostics.budget_exhausted and
   'Phase search budget exhausted; no certified equilibrium' or 'No certified equilibrium'
  if bounded then
   local counts={};for _,entry in ipairs(attempts) do counts[entry.status]=(counts[entry.status] or 0)+1 end
   local summary={};for _,status in ipairs(util.keys(counts)) do summary[#summary+1]=status..'='..counts[status] end
   error(message..'; '..#attempts..' assemblages; '..table.concat(summary,'; ')..
    '; last phases: '..table.concat((attempts[#attempts] or {}).phases or {},', '),0)
  end
  error(message..'; assemblage diagnostics: '..util.canonical(attempts),0)
 end
 local best=valid[1]
 -- Multiple certificates must describe the same state, including phase amounts.
 for k=2,#valid do
  for _,field in ipairs({'concentrations','solid_concentrations'}) do
   for id,v in pairs(best[field]) do
    local w=valid[k][field][id]
    local slack=0
    if field=='solid_concentrations' then for _,r in ipairs(solids) do if r.id==id then slack=2*SATURATION*LN10*capacity(r,t) end end end
    assert(math.abs(v-w)<=slack+1e-7*math.max(math.abs(v),math.abs(w),1e-20),'Ambiguous equilibrium certificates: '..id..' / '..v..' / '..w)
   end
  end
 end
 for id,kind in pairs(zero) do
  if kind=='aqueous' then best.concentrations[id]=0
  else best.solid_concentrations[id]=0;best.diagnostics.saturation_indices[id]=false end
 end
 best.diagnostics.phase_search=search_diagnostics or {method='enumerate',attempts=#attempts}
 best.diagnostics.assemblages=attempts
 best.diagnostics.enumerated_phases={};for _,r in ipairs(competing) do best.diagnostics.enumerated_phases[#best.diagnostics.enumerated_phases+1]=r.id end
 best.diagnostics.phase_pruning=proofs
 best.diagnostics.strict_certificate_stop=strict_stop
 best.diagnostics.certificate='ideal convex KKT; all allowed phases checked'
 return best
end
return M
