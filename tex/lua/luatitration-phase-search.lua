-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Bounded phase-assemblage search. An ordering heuristic is never a certificate.
-- The caller solves equalities and checks ALL phases, balances and mass action.
local M={}
function M.run(solids,limit,active,evaluate,independent,amount_tolerance,si_tolerance,proposal)
 local rows={};for i,r in ipairs(solids) do rows[i]=r end
 table.sort(rows,function(a,b) return a.id<b.id end)
 local visited,attempts={},0
 local certified=false
 local report={method=active and 'active-set' or 'enumerate',fallback=false,rank_skips=0}
 local function key(phases)
  local ids={};for i,r in ipairs(phases) do ids[i]=r.id end
  -- Length prefixes avoid delimiter collisions in scientific identifiers.
  local s='';for _,id in ipairs(ids) do s=s..#id..':'..id end;return s
 end
 local function ordered(phases)
  table.sort(phases,function(a,b) return a.id<b.id end);return phases
 end
 local function visit(phases,warm)
  local id=key(phases)
  if visited[id] then return nil end
  if attempts>=limit then return nil end
  visited[id]=true;attempts=attempts+1
  local result=evaluate(phases,warm)
  if result.certified then certified=true end
  return result
 end
 if active then
  local stack={{phases={}}}
  if proposal then
   -- One certified previous assemblage is a useful first proposal. Its failed
   -- descendants must not consume the heuristic budget before the ordinary
   -- cold root is visited (notably for broad mixed-phase inventories).
   if #proposal.phases>0 then visit(ordered(proposal.phases),proposal.warm)
   else stack[1].warm=proposal.warm end
  end
  -- Reserve half the budget for systematic recovery. No candidate rejected by
  -- Newton is considered chemically impossible, and no inventory row is lost.
  local heuristic_limit=math.max(1,math.floor(limit/2))
  while #stack>0 and attempts<heuristic_limit and not certified do
   local node=table.remove(stack);local phases=node.phases
   local result=visit(phases,node.warm)
   if result and not certified then
    local current={};for _,r in ipairs(phases) do current[r.id]=true end
    local neighbors={}
    local function push(remove,add)
     local nextset={}
     for _,r in ipairs(phases) do if not remove[r.id] then nextset[#nextset+1]=r end end
     if add then nextset[#nextset+1]=add end
     ordered(nextset)
     if not visited[key(nextset)] then neighbors[#neighbors+1]={phases=nextset,warm=result.potentials or node.warm} end
    end
    if result.amounts then
     local negative={}
     for _,r in ipairs(phases) do if result.amounts[r.id]<-amount_tolerance(r) then negative[#negative+1]=r end end
     table.sort(negative,function(a,b)
      local x=result.amounts[a.id]/amount_tolerance(a);local y=result.amounts[b.id]/amount_tolerance(b)
      return x<y or (x==y and a.id<b.id)
     end)
     -- Remove negative amounts first, then consider supersaturated additions.
     for _,r in ipairs(negative) do push({[r.id]=true}) end
    end
    local additions={}
    for _,r in ipairs(rows) do
     if not current[r.id] and (not result.saturation or result.saturation[r.id]>si_tolerance) then additions[#additions+1]=r end
    end
    if result.saturation then
     local function score(r)
      local scale=0;for i=2,#r.a do scale=math.max(scale,r.a[i]) end
      return result.saturation[r.id]/scale
     end
     table.sort(additions,function(a,b) local x,y=score(a),score(b);return x>y or (x==y and a.id<b.id) end)
    end
    for _,r in ipairs(additions) do
     local candidate={r};for _,q in ipairs(phases) do candidate[#candidate+1]=q end
     if independent(candidate) then push({},r)
     else
      -- An incompatible saturation row may replace a current phase. Keep all
      -- one-phase replacements available rather than declaring infeasibility.
      for _,q in ipairs(phases) do push({[q.id]=true},r) end
     end
    end
    if not result.amounts then for _,r in ipairs(phases) do push({[r.id]=true}) end end
    for i=#neighbors,1,-1 do stack[#stack+1]=neighbors[i] end
   end
  end
 end
 if not certified or not active then
  report.fallback=active
  -- Lexicographic subsets by cardinality. The reference path visits every
  -- subset; recovery skips supersets of proven rank-dependent saturation rows.
  local function enumerate(start,left,phases)
   if attempts>=limit or (active and certified) then return end
   if left==0 then visit(phases);return end
   for i=start,#rows-left+1 do
    local subset={};for k,r in ipairs(phases) do subset[k]=r end;subset[#subset+1]=rows[i]
    if not active or independent(subset) then enumerate(i+1,left-1,subset)
    else report.rank_skips=report.rank_skips+1 end
    if attempts>=limit or (active and certified) then return end
   end
  end
  for size=0,#rows do
   enumerate(1,size,{})
   if attempts>=limit or (active and certified) then break end
  end
 end
 report.attempts=attempts;report.limit=limit
 report.budget_exhausted=attempts>=limit and not certified
 -- An explicit enumeration must finish, even if a certificate was found early.
 if not active then
  assert(#rows<53 and attempts==2^#rows,'Phase enumeration budget exhausted; reference comparison incomplete')
 end
 return report
end
return M
