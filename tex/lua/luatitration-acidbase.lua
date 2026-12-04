-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Ideal aqueous proton-transfer profile. No engine services or I/O.
local util = require('luatitration-util')
local preparation = require('luatitration-preparation')
local definitions = require('luatitration-acidbase-families')
local M = {}
local function seal(value)
  local signature=util.copy(value); signature.fingerprint=nil
  return 'acidbase-v1:' .. util.sha256(util.canonical(signature))
end
local function verify(db,s)
  assert(s.stage=='inspected','An inspected acid/base snapshot is required')
  assert(s.fingerprint==seal(s),'Acid/base snapshot was modified')
  assert(s.database.content_sha256==db.metadata().content_sha256,'Snapshot/catalogue mismatch')
end
local function profile(db,overrides)
  util.fields(overrides,{pKw=true,pKa=true},'constant overrides')
  local p={id='aqueous-proton-transfer-v3',redox='off',temperature_K=298.15,
    activity_model='ideal',standard_concentration_mol_L=1,water_activity=1,
    solvent_balance='water reservoir; solute H/O totals are not closed solvent balances',
    spectators={},families={},assignment={},constants={}}
  for _,name in ipairs({'Na+','K+','Cl-','NO3-'}) do
    local r=db.get(name)
    assert(r.status=='structurally-valid','Invalid spectator data: '..name)
    p.spectators[r.id]={charge=r.charge,atoms=r.atoms}
    p.assignment[r.id]=r.id
  end
  local allowed_families={}
  for _,entry in ipairs(definitions) do
    assert(not allowed_families[entry.name],'Duplicate proton-transfer family')
    allowed_families[entry.name]=true
    local f={name=entry.name,states={},pKas={},maximum_total_mol_L=entry.maximum_total_mol_L}
    local source_ids,source_lines,water,reviews={},{},{},{}
    local previous
    for i,name in ipairs(entry.species) do
      local row=db.get(name)
      assert(row.status=='structurally-valid' and row.phase=='aqueous','Invalid proton-transfer data: '..name)
      f.states[i]={id=row.id,charge=row.charge}
      source_ids[i]=row.id;source_lines[i]=row.source_lines
      if row.reviewed_correction then reviews[#reviews+1]=row.reviewed_correction end
      assert(not p.assignment[row.id],'Overlapping proton-transfer families')
      p.assignment[row.id]=f.name
      if previous then
        -- Verify the complete net reaction. CO2(aq)+H2O <=> H+ + HCO3-
        -- includes solvent water; it does not introduce a gas or a redox path.
        local diff=util.copy(previous.basis);util.add(diff,row.basis,-1)
        local proton,solvent=db.resolve('H+'),db.resolve('H2O')
        local w=(entry.water or {})[i-1] or 0;water[i-1]=w
        local expected={[proton]=1,[solvent]=w}
        for id,n in pairs(diff) do assert(math.abs(n-(expected[id] or 0))<1e-9,'Unreviewed proton-transfer reaction') end
        for id,n in pairs(expected) do assert(math.abs((diff[id] or 0)-n)<1e-9,'Missing proton/water stoichiometry') end
        assert(previous.charge==row.charge+1,'Invalid proton/charge stoichiometry')
        f.pKas[i-1]=previous.log_beta-row.log_beta
      end
      previous=row
    end
    p.constants[f.name]={pKas=util.copy(f.pKas),origin='catalogue reaction difference',
      source_ids=source_ids,source_lines=source_lines,water_coefficients=water,source_corrections=reviews}
    -- Preserve the original monoprotic fields for existing Lua consumers.
    if #f.states==2 then
      f.acid=f.states[1].id;f.base=f.states[2].id
      f.acid_charge=f.states[1].charge;f.base_charge=f.states[2].charge;f.pKa=f.pKas[1]
      p.constants[f.name].pKa=f.pKa
    end
    p.families[#p.families+1]=f
  end
  p.proton=db.resolve('H+');p.hydroxide=db.resolve('OH-')
  p.assignment[p.proton]='water';p.assignment[p.hydroxide]='water'
  local oh=db.get(p.hydroxide)
  assert(oh.status=='structurally-valid','Invalid water data')
  p.pKw=-oh.log_beta
  p.constants.water={pKw=p.pKw,origin='catalogue',source_ids={oh.id},source_lines={oh.source_lines}}
  local function constant(value,label)
    assert(type(value)=='number' and value==value and math.abs(value)<=30,label..' must be finite and between -30 and 30')
    return value
  end
  if overrides.pKw~=nil then
    p.pKw=constant(overrides.pKw,'pKw');p.constants.water.effective=p.pKw;p.constants.water.override=true
  end
  if overrides.pKa then
    util.fields(overrides.pKa,allowed_families,'pKa overrides')
    for _,f in ipairs(p.families) do
      if overrides.pKa[f.name]~=nil then
        local values=overrides.pKa[f.name]
        if #f.pKas==1 then
          f.pKa=constant(values,'pKa');f.pKas[1]=f.pKa;p.constants[f.name].effective=f.pKa
        else
          local steps={};for i in ipairs(f.pKas) do steps[i]=true end
          util.fields(values,steps,'stepwise pKa overrides')
          for i,value in pairs(values) do f.pKas[i]=constant(value,'pKa') end
          p.constants[f.name].effective=util.copy(f.pKas)
        end
        p.constants[f.name].override=true
      end
    end
  end
  return p
end

local function check_domain(p,totals,volume,label)
  for _,family in ipairs(p.families) do
    if family.maximum_total_mol_L then
      assert((totals[family.name] or 0)/volume<=family.maximum_total_mol_L*(1+1e-12),
        label..': '..family.name..' analytical concentration exceeds the reviewed aqueous domain ('..
        family.maximum_total_mol_L..' mol/L); solids/solubility are not modeled')
    end
  end
end

function M.inspect(db,request)
  db.require_calculation()
  util.fields(request,{model=true,redox=true,temperature_K=true,beaker=true,burette=true,stocks=true,
    volume_max_L=true,constants=true,activity_model=true},'acid/base request')
  assert(request.model==nil or request.model=='acid-base','Unsupported calculation model')
  assert(request.redox==nil or request.redox=='off','Redox on is not implemented')
  local activity=request.activity_model or 'ideal'
  assert(activity=='ideal' or activity=='debye-huckel','Unknown acid/base activity model')
  local raw=util.copy(request);raw.activity_model=nil;raw.redox=nil;raw.constants=nil;raw.model='element-equilibrium'
  local prepared=preparation.normalize(db,raw)
  prepared.model='acid-base'
  for _,entry in ipairs(prepared.beaker.additions) do
    assert(entry.kind~='solute','Solid equilibrium is not implemented in the acid/base profile')
  end
  local p=profile(db,request.constants==nil and {} or request.constants)
  p.activity_model=activity
  p.activity_convention='concentration scale, 1 mol/L standard; water activity 1'
  if activity~='ideal' then p.debye_huckel={A=0.5091,maximum_ionic_strength_mol_L=0.001} end
  local initial,rate={},{}
  local function contribute(target,solution,volume)
    for _,part in ipairs(solution.recipes) do
      for id,coefficient in pairs(part.recipe.composition) do
        local pool=p.assignment[id]
        assert(pool,'Unsupported proton-transfer preparation species: '..db.label(id))
        if pool~='water' then util.add(target,{[pool]=coefficient},part.concentration_mol_L*volume) end
      end
    end
  end
  for _,entry in ipairs(prepared.beaker.additions) do
    if entry.kind=='solution' then
      local stock={};contribute(stock,entry.solution,1)
      check_domain(p,stock,1,'Prepared aliquot')
      contribute(initial,entry.solution,entry.volume_L)
    end
  end
  contribute(rate,prepared.burette,1)
  check_domain(p,rate,1,'Burette')
  check_domain(p,initial,prepared.beaker.volume_L,'Initial beaker')
  local candidates={p.proton,p.hydroxide}
  local function present(pool) return (initial[pool] or 0)>0 or (rate[pool] or 0)>0 end
  for id in pairs(p.spectators) do if present(id) then candidates[#candidates+1]=id end end
  local active={}
  for _,f in ipairs(p.families) do
    if present(f.name) then
      active[#active+1]=f;for _,state in ipairs(f.states) do candidates[#candidates+1]=state.id end
    end
  end
  p.families=active;table.sort(candidates)
  local meta=db.metadata()
  local s={stage='inspected',profile=p,preparation=prepared,initial_mol=initial,burette_mol_L=rate,
    candidates=candidates,database={id=meta.id,content_sha256=meta.content_sha256},
    limitations={'No complexes, solids, gas exchange or redox reactions.',
      'Strong acid/base recipes fully dissociate in this declared profile.',
      'Concentration-scale activities; no general stock solubility validation.',
      'Benzoate family limited to 0.001 mol/L analytical total in each stock and liquid mixture.',
      'Molecular families remain intact; counterion pairing and metal binding are excluded.'}}
  s.fingerprint=seal(s)
  return s
end
function M.check(db,s)
  verify(db,s)
  return {ok=true,scope='reviewed aqueous proton-transfer profile',redox='off',fingerprint=s.fingerprint}
end
-- Relative log weights avoid overflowing polyprotic denominators.
local function fractions(pH,family,loggamma)
  local weights={0};local maximum=0
  for i,pKa in ipairs(family.pKas) do weights[i+1]=weights[i]+pH-pKa+loggamma(family.states[i].charge)-loggamma(family.states[i+1].charge);maximum=math.max(maximum,weights[i+1]) end
  local sum=0
  for i,w in ipairs(weights) do weights[i]=10^(w-maximum);sum=sum+weights[i] end
  for i,w in ipairs(weights) do weights[i]=w/sum end
  return weights
end
local function solve(s,v)
  local at=preparation.at(s.preparation,v)
  local totals=util.copy(s.initial_mol);util.add(totals,s.burette_mol_L,v)
  local p=s.profile
  check_domain(p,totals,at.volume_L,'Equilibrium liquid')
  local fixed=0
  for _,id in ipairs(util.keys(p.spectators)) do fixed=fixed+p.spectators[id].charge*(totals[id] or 0)/at.volume_L end
  local ionic_strength=0
  local function loggamma(z) return p.activity_model=='ideal' and 0 or -p.debye_huckel.A*z*z*math.sqrt(ionic_strength) end
  local function charge(pH,collect)
    local h,oh=10^(-pH-loggamma(1)),10^(pH-p.pKw-loggamma(-1))
    local balance=h-oh+fixed
    local c=collect and {[p.proton]=h,[p.hydroxide]=oh} or nil
    for _,f in ipairs(p.families) do
      local weights=fractions(pH,f,loggamma)
      local total=(totals[f.name] or 0)/at.volume_L
      for i,state in ipairs(f.states) do
        local amount=total*weights[i];balance=balance+state.charge*amount
        if c then c[state.id]=amount end
      end
    end
    return balance,c
  end
  local iterations=0
  local function at_strength(I)
    ionic_strength=I
    local lo,hi=-40,60
    assert(charge(lo)>0 and charge(hi)<0,'pH root is outside the numerical bracket')
    for _=1,48 do
      local mid=(lo+hi)/2
      if charge(mid)>0 then lo=mid else hi=mid end
      iterations=iterations+1
    end
    local pH=(lo+hi)/2;local _,c=charge(pH,true)
    for id in pairs(p.spectators) do if (totals[id] or 0)>0 then c[id]=totals[id]/at.volume_L end end
    local actual=(c[p.proton]+c[p.hydroxide])/2
    for id,r in pairs(p.spectators) do actual=actual+(c[id] or 0)*r.charge^2/2 end
    for _,f in ipairs(p.families) do for _,r in ipairs(f.states) do actual=actual+c[r.id]*r.charge^2/2 end end
    return actual,pH,c
  end
  local actual,pH,concentrations=at_strength(0)
  if p.activity_model~='ideal' then
    local lo,hi=0,p.debye_huckel.maximum_ionic_strength_mol_L
    local upper=at_strength(hi)
    assert(upper<=hi*(1+1e-10),'Debye-Huckel limiting-law ionic strength exceeds 0.001 mol/L')
    for _=1,64 do
      local mid=(lo+hi)/2;local observed=at_strength(mid)
      if observed>mid then lo=mid else hi=mid end
      if hi-lo<1e-12*math.max(mid,1e-20) then break end
    end
    actual,pH,concentrations=at_strength((lo+hi)/2)
    assert(math.abs(actual-ionic_strength)<=1e-9*math.max(actual,1e-20),'Ionic-strength consistency check failed')
  end
  local activity_coefficients={}
  activity_coefficients[p.proton]=10^loggamma(1);activity_coefficients[p.hydroxide]=10^loggamma(-1)
  for id,r in pairs(p.spectators) do if concentrations[id] then activity_coefficients[id]=10^loggamma(r.charge) end end
  for _,f in ipairs(p.families) do for _,r in ipairs(f.states) do activity_coefficients[r.id]=10^loggamma(r.charge) end end
  -- Independently recompute charge, family balance and mass action from the
  -- returned concentrations. Zero-inventory species stay exactly zero.
  local residual=concentrations[p.proton]-concentrations[p.hydroxide]
  local scale=concentrations[p.proton]+concentrations[p.hydroxide]
  for _,id in ipairs(util.keys(p.spectators)) do
    local row=p.spectators[id]
    local term=(concentrations[id] or 0)*row.charge;residual=residual+term;scale=scale+math.abs(term)
  end
  local mass_residual,action_residual=0,math.abs(math.log(concentrations[p.proton]*concentrations[p.hydroxide],10)+loggamma(1)+loggamma(-1)+p.pKw)
  for _,f in ipairs(p.families) do
    local sum=0
    local total=(totals[f.name] or 0)/at.volume_L
    for i,state in ipairs(f.states) do
      local amount=concentrations[state.id]
      util.number(amount,'Equilibrium concentration')
      sum=sum+amount;residual=residual+state.charge*amount;scale=scale+math.abs(state.charge*amount)
      if i>1 and total>0 then
        local acid=concentrations[f.states[i-1].id]
        assert(amount>0 and acid>0,'Equilibrium species underflow')
        action_residual=math.max(action_residual,math.abs(math.log(concentrations[p.proton],10)+math.log(amount,10)-math.log(acid,10)+loggamma(1)+loggamma(state.charge)-loggamma(f.states[i-1].charge)+f.pKas[i-1]))
      end
    end
    if total>0 then mass_residual=math.max(mass_residual,math.abs(sum-total)/total) end
  end
  assert(scale<math.huge and residual==residual and math.abs(residual)<math.huge,
    'Equilibrium diagnostic arithmetic overflow')
  assert(math.abs(residual)<=1e-9*scale and mass_residual<=1e-12 and action_residual<=1e-9,
    'Equilibrium residual check failed')
  return {delivered_volume_L=v,volume_L=at.volume_L,pH=pH,concentrations_mol_L=concentrations,
    activity_coefficients=activity_coefficients,ionic_strength_mol_L=actual,
    component_amounts_mol=totals,iterations=iterations,diagnostics={charge_mol_L=residual,
      relative_charge=math.abs(residual)/scale,relative_component_balance=mass_residual,log_mass_action=action_residual}}
end
function M.point(db,s,v)
  verify(db,s);return solve(s,v)
end
function M.burette_point(db,s)
  verify(db,s)
  local copy=util.copy(s);copy.initial_mol=util.copy(s.burette_mol_L)
  copy.preparation.beaker.volume_L=1
  return solve(copy,0)
end
function M.calculate(db,s,options,progress)
  verify(db,s)
  options=util.copy(options or {})
  util.fields(options,{samples=true,pH_tolerance=true,max_points=true},'sampling options')
  if options.samples==nil then options.samples=101 end
  if options.pH_tolerance==nil then options.pH_tolerance=0.002 end
  if options.max_points==nil then options.max_points=10001 end
  util.number(options.pH_tolerance,'pH interpolation tolerance',true)
  for _,key in ipairs({'samples','max_points'}) do
    util.number(options[key],key,true);assert(options[key]%1==0 and options[key]>=2,key..' must be an integer >= 2')
  end
  assert(options.samples<=options.max_points,'samples exceeds max points')
  local cache,n={},0
  local function point(v)
    if not cache[v] then
      assert(n<options.max_points,'Adaptive sampling exceeded max points')
      util.progress(progress,{stage="point",volume_L=v,points=n});cache[v]=solve(s,v);n=n+1
    end
    return cache[v]
  end
  local function refine(a,b,depth)
    local bad=false
    for _,t in ipairs({0.25,0.5,0.75}) do
      local v=a.delivered_volume_L+(b.delivered_volume_L-a.delivered_volume_L)*t
      local c=point(v)
      if math.abs(c.pH-(a.pH*(1-t)+b.pH*t))>options.pH_tolerance then bad=true end
    end
    if bad then
      assert(depth<40,'Adaptive sampling reached refinement limit')
      local mid=point((a.delivered_volume_L+b.delivered_volume_L)/2)
      refine(a,mid,depth+1);refine(mid,b,depth+1)
    end
  end
  local vmax=s.preparation.volume_max_L
  util.progress(progress,{stage='curve',completed=0,total=options.samples-1,points=n})
  for i=1,options.samples-1 do
    refine(point(vmax*(i-1)/(options.samples-1)),point(vmax*i/(options.samples-1)),0)
    util.progress(progress,{stage="curve",completed=i,total=options.samples-1,points=n})
  end
  local points={};for _,v in ipairs(util.keys(cache)) do points[#points+1]=cache[v] end
  local result={stage='calculated',inspection=util.copy(s),options=options,points=points,
    sampling_guarantee='quarter/midpoint interpolation checks; not a continuum error bound'}
  result.fingerprint=seal(result)
  return result
end
function M.verify(db,s) verify(db,s);return true end
function M.verify_result(db,c)
 assert(c.stage=='calculated' and c.fingerprint==seal(c),'Calculation snapshot was modified')
 verify(db,c.inspection);return true
end
-- Source compiler shared with the general engine; the scalar solver stays independent.
function M.profile(db,overrides) return profile(db,overrides or {}) end
return M
