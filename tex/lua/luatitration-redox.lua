-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Restricted Fe(III)/Fe(II), Ce(IV)/Ce(III) ionic redox model.
-- Hydrolysis, complexes, solids, gas exchange and water redox are excluded.
local util=require('luatitration-util')
local prep=require('luatitration-preparation')
local M={}
local function seal(s) local c=util.copy(s);c.fingerprint=nil;return 'redox-v1:'..util.sha256(util.canonical(c)) end
local function verify(db,s)
 assert(s.stage=='inspected' and s.fingerprint==seal(s),'Redox snapshot was modified or is not inspected')
 assert(s.database.content_sha256==db.metadata().content_sha256,'Snapshot/catalogue mismatch')
end
function M.profile(db,request)
 db.require_calculation()
 util.fields(request,{model=true,redox=true,activity_model=true,temperature_K=true,beaker=true,burette=true,stocks=true,
  volume_max_L=true,constants=true,reference_potential_V=true},'redox request')
 assert(request.model=='redox-couples','Use model=redox-couples')
 local mode=request.redox or 'off';assert(mode=='off' or mode=='on','Redox must be off or on')
 assert(request.activity_model==nil or request.activity_model=='ideal','Redox currently requires ideal activities')
 if request.constants then util.fields(request.constants,{pKa=true},'redox constant overrides');assert(not request.constants.pKa or next(request.constants.pKa)==nil,'Acid constant overrides are not supported by redox-couples') end
 local reference=request.reference_potential_V or 0
 assert(type(reference)=='number' and reference==reference and math.abs(reference)<=5,'Reference potential must be between -5 and 5 V')
 local p={id='iron-cerium-ionic-v1',redox=mode,activity_model='ideal',temperature_K=298.15,
  reference_potential_V=reference,potential_reference='relative to Fe(III)/Fe(II) standard potential, plus explicit reference offset',
  slope_V=8.31446261815324*298.15*math.log(10)/96485.33212,assignment={},spectators={},pairs={}}
 local function row(name) local r=db.get(name);assert(r.status=='structurally-valid' and r.phase=='aqueous','Invalid redox data');return r end
 local feox,fered,ceox,cered=row('Fe^3+'),row('Fe^2+'),row('Ce^4+'),row('Ce^3+')
 local net={}
 for _,entry in ipairs({{feox,1},{cered,1},{fered,-1},{ceox,-1}}) do util.add(net,entry[1].basis,entry[2]) end
 for _,n in pairs(net) do assert(math.abs(n)<1e-9,'Unreviewed redox exchange reaction') end
 local logK=feox.log_beta+cered.log_beta-fered.log_beta-ceox.log_beta
 p.exchange_logK=logK
 p.pairs={{name='iron',ox=feox.id,red=fered.id,E0=reference,oxcharge=3,redcharge=2},
  {name='cerium',ox=ceox.id,red=cered.id,E0=reference+p.slope_V*logK,oxcharge=4,redcharge=3}}
 p.source_lines={feox.source_lines,fered.source_lines,ceox.source_lines,cered.source_lines}
 for _,pair in ipairs(p.pairs) do p.assignment[pair.ox]=true;p.assignment[pair.red]=true end
 for _,name in ipairs({'Na+','K+','NO3-'}) do local r=row(name);p.assignment[r.id]=true;p.spectators[r.id]=r.charge end
 p.proton=db.resolve('H+');p.hydroxide=db.resolve('OH-');p.pKw=-db.get(p.hydroxide).log_beta
 p.assignment[p.proton]=true;p.assignment[p.hydroxide]=true
 return p
end
function M.inspect(db,request)
 local p=M.profile(db,request)
 local mode=p.redox
 local raw=util.copy(request)
 for _,k in ipairs({'redox','activity_model','constants','reference_potential_V'}) do raw[k]=nil end
 raw.model='element-equilibrium';local prepared=prep.normalize(db,raw);prepared.model='redox-couples'
 local initial,rate={},{}
 local function add(target,liquid,V)
  for _,part in ipairs(liquid.recipes) do for id,n in pairs(part.recipe.composition) do
   assert(p.assignment[id],'Unsupported ionic redox preparation: '..db.label(id))
   if id~=p.proton and id~=p.hydroxide then util.add(target,{[id]=n},part.concentration_mol_L*V) end
  end end
 end
 for _,entry in ipairs(prepared.beaker.additions) do
  assert(entry.kind~='solute','Redox-couples requires prepared aqueous solutions')
  if entry.kind=='solution' then add(initial,entry.solution,entry.volume_L) end
 end
 add(rate,prepared.burette,1)
 local candidates={p.proton,p.hydroxide};local present={}
 for id in pairs(initial) do present[id]=true end;for id in pairs(rate) do present[id]=true end
 local active={}
 for _,pair in ipairs(p.pairs) do
  if present[pair.ox] or present[pair.red] then
   active[#active+1]=pair
   if mode=='on' then present[pair.ox]=true;present[pair.red]=true end
  end
 end
 assert(#active>0,'No reviewed redox couple was introduced');p.pairs=active
 for id in pairs(present) do candidates[#candidates+1]=id end;table.sort(candidates)
 local meta=db.metadata()
 local s={stage='inspected',preparation=prepared,profile=p,initial_mol=initial,burette_mol_L=rate,candidates=candidates,
  database={id=meta.id,content_sha256=meta.content_sha256},limitations={
   'Ionic Fe/Ce teaching model: hydrolysis, complexes, solids and water redox are explicitly outside this profile.',
   'Not a complete equilibrium model for an iron/cerium nitrate experiment.',
   'Potential is relative to Fe(III)/Fe(II); no absolute SHE datum is inferred.',
   'A pure oxidation or reduction endpoint has no finite potential; potential plots mark a gap.'}}
 s.fingerprint=seal(s);return s
end
function M.check(db,s) verify(db,s);return {ok=true,scope=s.profile.id,redox=s.profile.redox,fingerprint=s.fingerprint} end
local function solve(s,v)
 local at=prep.at(s.preparation,v);local p=s.profile
 local amounts=util.copy(s.initial_mol);util.add(amounts,s.burette_mol_L,v)
 local c={};for _,id in ipairs(s.candidates) do c[id]=(amounts[id] or 0)/at.volume_L end
 local E,reason;local iterations=0;local maxnernst=0;local balance=0
 if p.redox=='on' then
  local totals={};local reduced,oxidized,target=0,0,0
  for k,pair in ipairs(p.pairs) do
   local red,ox=c[pair.red],c[pair.ox];totals[k]=red+ox;reduced=reduced+red;oxidized=oxidized+ox
   target=target+(pair.name=='iron' and red or -ox)
  end
  if reduced==0 or oxidized==0 then reason='pure redox endpoint: no finite common potential'
  else
   -- Solve Fe(II)-Ce(IV)=constant, avoiding cancellation of nearly equal
   -- total reduced inventories near the Fe(II)/Ce(IV) equivalence.
   local function states(potential,collect)
    local residual=-target;local out={}
    for k,pair in ipairs(p.pairs) do
     local x=(potential-pair.E0)/p.slope_V;local red,ox
     if x>=0 then local r=10^-x;red=totals[k]*r/(1+r);ox=totals[k]/(1+r)
     else local r=10^x;red=totals[k]/(1+r);ox=totals[k]*r/(1+r) end
     residual=residual+(pair.name=='iron' and red or -ox)
     if collect then out[pair.red]=red;out[pair.ox]=ox end
    end
    return residual,out
   end
   local lo,hi=p.reference_potential_V-10,p.reference_potential_V+10
   assert(states(lo)>0 and states(hi)<0,'Redox potential is outside the numerical bracket')
   for _=1,48 do local mid=(lo+hi)/2;if states(mid)>0 then lo=mid else hi=mid end;iterations=iterations+1 end
   E=(lo+hi)/2;local residual,solved=states(E,true)
   balance=math.abs(residual)/math.max(reduced+oxidized,1e-300)
   assert(balance<=1e-10,'Redox electron balance failed')
   for id,value in pairs(solved) do c[id]=value end
   for k,pair in ipairs(p.pairs) do if totals[k]>0 then
    assert(c[pair.red]>0 and c[pair.ox]>0,'Redox species underflow')
    maxnernst=math.max(maxnernst,math.abs(E-pair.E0-p.slope_V*math.log(c[pair.ox]/c[pair.red],10)))
    assert(math.abs(c[pair.ox]+c[pair.red]-totals[k])<=1e-12*totals[k],'Redox component balance failed')
   end end
   assert(maxnernst<=1e-10,'Nernst residual failed')
  end
 else reason='redox disabled: no common equilibrium potential' end
 local charge=0
 for id,z in pairs(p.spectators) do charge=charge+z*(c[id] or 0) end
 for _,pair in ipairs(p.pairs) do charge=charge+pair.oxcharge*(c[pair.ox] or 0)+pair.redcharge*(c[pair.red] or 0) end
 local Kw=10^-p.pKw;local h,oh
 if charge>=0 then h=2*Kw/(math.sqrt(charge*charge+4*Kw)+charge);oh=Kw/h
 else h=(math.sqrt(charge*charge+4*Kw)-charge)/2;oh=Kw/h end
 c[p.proton]=h;c[p.hydroxide]=oh
 local conserved={}
 for id in pairs(p.spectators) do conserved[id]=amounts[id] or 0 end
 conserved.reducing_equivalents=0
 for _,pair in ipairs(p.pairs) do
  conserved[pair.name]=(amounts[pair.ox] or 0)+(amounts[pair.red] or 0)
  conserved.reducing_equivalents=conserved.reducing_equivalents+(amounts[pair.red] or 0)
 end
 local residual=h-oh+charge;local scale=h+oh+math.abs(charge)
 assert(math.abs(residual)<=1e-9*scale,'Redox charge balance failed')
 return {delivered_volume_L=v,volume_L=at.volume_L,pH=-math.log(h,10),potential_V=E,potential_undefined=reason,
  concentrations_mol_L=c,component_amounts_mol=conserved,iterations=iterations,
  diagnostics={relative_charge=math.abs(residual)/scale,relative_electron_balance=balance,nernst_V=maxnernst}}
end
function M.point(db,s,v) verify(db,s);return solve(s,v) end
function M.burette_point(db,s)
 verify(db,s)
 local copy=util.copy(s);copy.initial_mol=util.copy(s.burette_mol_L)
 copy.preparation.beaker.volume_L=1
 return solve(copy,0)
end
function M.calculate(db,s,options,progress)
 verify(db,s);options=util.copy(options or {})
 util.fields(options,{samples=true,pH_tolerance=true,max_points=true,potential_tolerance_V=true},'redox sampling')
 options.samples=options.samples or 101;options.max_points=options.max_points or 10001
 options.pH_tolerance=options.pH_tolerance or .002;options.potential_tolerance_V=options.potential_tolerance_V or .0002
 for _,k in ipairs({'samples','max_points'}) do util.number(options[k],k,true);assert(options[k]>=2 and options[k]%1==0,'Sampling count must be an integer >= 2') end
 assert(options.samples<=options.max_points,'samples exceeds max points')
 util.number(options.pH_tolerance,'pH tolerance',true);util.number(options.potential_tolerance_V,'Potential tolerance',true)
 local cache,n={},0
 local function point(v)
  if not cache[v] then assert(n<options.max_points,'Adaptive sampling exceeded max points');util.progress(progress,{stage="point",volume_L=v,points=n});cache[v]=solve(s,v);n=n+1 end
  return cache[v]
 end
 local function refine(a,b,depth)
  local bad=false
  for _,t in ipairs({.25,.5,.75}) do
   local c=point(a.delivered_volume_L+(b.delivered_volume_L-a.delivered_volume_L)*t)
   if math.abs(c.pH-a.pH*(1-t)-b.pH*t)>options.pH_tolerance then bad=true end
   if a.potential_V and b.potential_V and c.potential_V and math.abs(c.potential_V-a.potential_V*(1-t)-b.potential_V*t)>options.potential_tolerance_V then bad=true end
  end
  if bad then assert(depth<40,'Redox refinement limit reached');local m=point((a.delivered_volume_L+b.delivered_volume_L)/2);refine(a,m,depth+1);refine(m,b,depth+1) end
 end
 local vmax=s.preparation.volume_max_L
 util.progress(progress,{stage='curve',completed=0,total=options.samples-1,points=n})
 for i=1,options.samples-1 do
  refine(point(vmax*(i-1)/(options.samples-1)),point(vmax*i/(options.samples-1)),0)
  util.progress(progress,{stage='curve',completed=i,total=options.samples-1,points=n})
 end
 local points={};for _,v in ipairs(util.keys(cache)) do points[#points+1]=cache[v] end
 local result={stage='calculated',inspection=util.copy(s),options=options,points=points,
  sampling_guarantee='quarter/midpoint checks; undefined potential endpoints are gaps, without a finite interpolation bound'}
 result.fingerprint=seal(result);return result
end
function M.verify(db,s) verify(db,s);return true end
function M.verify_result(db,c)
 assert(c.stage=='calculated' and c.fingerprint==seal(c),'Calculation snapshot was modified')
 verify(db,c.inspection);return true
end
return M
