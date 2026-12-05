-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- Dozzzaqueux reaction-closure discovery and explicit atomic equilibrium model.
-- Pure data operations: no filesystem, engine globals, or upstream executable.
local util=require('luatitration-util')
local M={}

-- Match the upstream category/source order, including restart after each
-- successful reaction. Exclusions here are discovery barriers, not the user's
-- later equilibrium selection. In particular upstream does not test the record
-- identity itself when producing it in the reverse direction.
function M.discover(db,inputs,redox)
 assert(db.metadata().id=='dozzzaqueux-159','Upstream discovery requires database 159')
 assert(redox==nil or redox=='off' or redox=='on','Unknown upstream redox choice')
 util.list(inputs,'Discovery inputs')
 local present,trace={},{}
 local function mark(id,reason)
  if not present[id] then present[id]=true;trace[#trace+1]={id=id,reason=reason} end
 end
 mark(db.resolve('H2O'),'implicit solvent');mark(db.resolve('H+'),'implicit proton')
 for _,name in ipairs(inputs) do mark(db.resolve(name),'introduced species') end
 local blocked={}
 if redox~='on' then blocked[db.resolve('H2(aq)')]=true;blocked[db.resolve('O2(aq)')]=true end
 local rank={aqueux=1,mineral=2,organique=3};local rows={}
 for _,id in ipairs(db.ids()) do
  local r=db.get(id)
  if rank[r.source_category] then rows[#rows+1]=r end
 end
 table.sort(rows,function(a,b)
  local x,y=rank[a.source_category],rank[b.source_category]
  return x<y or x==y and a.source_lines[1]<b.source_lines[1]
 end)
 local changed=true
 while changed do
  changed=false
  for _,r in ipairs(rows) do
   local left,right=not not present[r.id],true
   for id,n in pairs(r.dependencies) do
    if n<0 then left=left and not not present[id] elseif n>0 then right=right and not not present[id] end
   end
   if left~=right then
    local forbidden=false;local from,to={},{}
    if left then from[#from+1]=r.id else to[#to+1]=r.id end
    for _,id in ipairs(util.keys(r.dependencies)) do
     local n=r.dependencies[id]
     if (left and n>0) or (not left and n<0) then
      forbidden=forbidden or blocked[id];to[#to+1]=id
     else from[#from+1]=id end
    end
    if not forbidden then
     for _,id in ipairs(to) do
      mark(id,{record=r.id,direction=left and 'decomposition' or 'formation',
       prerequisites=util.copy(from),source_lines=r.source_lines})
     end
     changed=true;break
    end
   end
  end
 end
 return {species=util.keys(present),trace=trace,redox=redox or 'off',
  blocked=util.keys(blocked),source=db.metadata().content_sha256,
  scope='Upstream qualitative reaction closure; water-redox discovery switch, not oxidation-state conservation'}
end

function M.inputs(prepared)
 local beaker,burette={},{}
 if prepared.beaker.transfer then
  for _,id in ipairs(prepared.beaker.transfer.material_species or {}) do beaker[id]=true end
 end
 local function liquid(target,s)
  for _,part in ipairs(s.recipes) do if part.concentration_mol_L>0 then
   for id,n in pairs(part.recipe.composition) do if n>0 then target[id]=true end end
  end end
 end
 for _,entry in ipairs(prepared.beaker.additions) do
  if entry.kind=='solute' and entry.amount_mol>0 then beaker[entry.species]=true
  elseif entry.kind=='solution' and entry.volume_L>0 then liquid(beaker,entry.solution) end
 end
 liquid(burette,prepared.burette)
 local all=util.copy(beaker);for id in pairs(burette) do all[id]=true end
 return util.keys(all),util.keys(beaker),util.keys(burette)
end

-- Eliminate unit-activity water from the atomic balances. Keep charge and
-- H-2O-charge (a SIGNED balance), plus all other elements. This is equivalent
-- to atomic conservation with variable water amount, not intact ligand pools.
function M.profile(db,request,prepared)
 assert(request.reference_potential_V==nil,'Upstream potential is source-calibrated; use the plot reference electrode potential')
 if request.constants then
  util.fields(request.constants,{pKa=true},'upstream constant overrides')
  assert(not next(request.constants.pKa or {}),'Upstream atomic model uses raw source constants')
 end
 local all,beaker,burette=M.inputs(prepared)
 local d=M.discover(db,all,request.redox)
 local p={id='dozzzaqueux-159-atomic-v1',network_compiler='upstream-atomic-v1',
  redox=request.redox or 'off',activity_model='ideal',temperature_K=298.15,
  concentration_scale='mol/L',water_activity=1,components={'charge','hydrogen-excess'},
  signed_components={['hydrogen-excess']=true},master_charges={1,0},
  aqueous={},solids={},assignment={},masters={},redundant_balances=true,
  general_species_seed=true,phase_seed_fallback=true,stop_on_strict_certificate=true,discovery=d,
  proton=db.resolve('H+'),hydroxide=db.resolve('OH-'),
  atomic_potential=true,slope_V=0.05915,
  potential_reference='Dozzzaqueux O2(aq)/H2O convention: E0=1.2715 V, slope=0.05915 V at 298.15 K',
  limitations={
   'Explicit upstream atomic equilibrium: molecular identities and oxidation states are not independently conserved.',
   'Redox off blocks upstream discovery through H2(aq)/O2(aq); it is not a blanket prohibition of electron transfer.',
   'Raw database-159 constants, including known anomalies; no implicit corrections or supplements.',
   'Closed aqueous/ideal-solid model at 298.15 K; no kinetics or gas phase.',
   'Potential uses upstream O2(aq)/H2O E0=1.2715 V and slope=0.05915 V; missing electron directions remain undefined.'}}
 -- Upstream unit1.pas:8722 calibrates every couple to dissolved O2/H2O;
 -- gibbs.pas:13 supplies its historical decimal Nernst slope. Neither is
 -- replaced by a gas-phase standard potential or a newly rounded RT/F.
 assert(db.get(p.proton).log_beta==0 and db.get('H2O').log_beta==0,
  'Unexpected upstream proton/water reference')
 p.potential_anchor_V=1.2715+p.slope_V*db.get('O2(aq)').log_beta/4
 local atoms={}
 for _,id in ipairs(d.species) do
  for a in pairs(db.get(id).atoms) do if a~='H' and a~='O' then atoms[a]=true end end
 end
 for _,a in ipairs(util.keys(atoms)) do p.components[#p.components+1]=a;p.master_charges[#p.master_charges+1]=0 end
 -- Remove spectator contributions from the signed balance before summing
 -- analytical amounts. This invertible atomic-coordinate change preserves
 -- trace electron excess instead of subtracting large nitrate/halide totals.
 p.atomic_shift={};p.atomic_oxygen={};p.atomic_atoms={};local scores={}
 for _,id in ipairs(d.species) do
  local r=db.get(id);p.atomic_atoms[id]=r.atoms;p.atomic_oxygen[id]=r.atoms.O or 0
  local atom,count,distinct=nil,0,0
  for a,n in pairs(r.atoms) do if a~='H' and a~='O' and n~=0 then atom=a;count=n;distinct=distinct+1 end end
  if r.phase=='aqueous' and distinct==1 then
   local score=(r.atoms.H or 0)+(r.atoms.O or 0)
   if scores[atom]==nil or score<scores[atom] then
    scores[atom]=score
    p.atomic_shift[atom]=((r.atoms.H or 0)-2*(r.atoms.O or 0)-r.charge)/count
   end
  end
 end
 for _,id in ipairs(d.species) do if id~='H2O' then
  local r=db.get(id)
  assert(r.status=='structurally-valid','Invalid discovered source record: '..id)
  assert(r.phase=='aqueous' or r.phase=='solid','Unsupported discovered phase: '..id)
  local a={r.charge,(r.atoms.H or 0)-2*(r.atoms.O or 0)-r.charge}
  for i=3,#p.components do
   a[i]=r.atoms[p.components[i]] or 0
   a[2]=a[2]-(p.atomic_shift[p.components[i]] or 0)*a[i]
  end
  local row={id=id,a=a,log_beta=r.log_beta,source_log_beta=r.log_beta,
   phase=r.phase,source_lines=r.source_lines}
  p.assignment[id]=row
  local dest=r.phase=='solid' and p.solids or p.aqueous;dest[#dest+1]=row
 end end
 local function set(names) local out={};for _,id in ipairs(names) do out[id]=true end;return out end
 p.discovery_beaker=set(M.discover(db,beaker,request.redox).species)
 p.discovery_burette=set(M.discover(db,burette,request.redox).species)
 return p
end
-- A protocol transports physical atom inventories and a stable signed balance,
-- not indices in a previous input-dependent coordinate system. Rebase that
-- balance by an exact linear identity; no species amount is inferred from it.
function M.transfer_amounts(p,transfer)
 local material=assert(transfer.atomic_material,'Atomic transfer inventory is missing')
 local old={};for i,name in ipairs(transfer.components) do old[name]=transfer.amounts_mol[i] end
 -- Parentheses suppress assert's additional return value in a final table
 -- position; H/O-only transfers have no later element slot to overwrite it.
 local amounts={0,(assert(old['hydrogen-excess'],'Atomic signed inventory is missing'))}
 local found={}
 for i=3,#p.components do
  local name=p.components[i];found[name]=true
  amounts[i]=material.solute_atoms_mol[name] or 0
  amounts[2]=amounts[2]+((material.shift[name] or 0)-(p.atomic_shift[name] or 0))*amounts[i]
 end
 for name,n in pairs(material.solute_atoms_mol) do
  assert(name=='H' or name=='O' or n==0 or found[name],'Transferred atom is absent from discovery: '..name)
 end
 return amounts
end

-- Recover the electron-potential functional from the certified positive face,
-- without assuming that a reduced solver coordinate is unique. For
-- q=H-2O-z-sum(alpha_A A), the required direction is x_charge-x_q; spectator
-- shifts cancel. Aqueous log(a)-log(beta) and present-phase saturation rows
-- determine it precisely when this functional belongs to their row space.
-- Missing directions are genuine gaps, never zero volts or artificial traces.
function M.potential(p,state)
 local basis={};local count=#p.components;local residual=0
 local function insert(row,value)
  local a=util.copy(row.a)
  for _,b in ipairs(basis) do
   local f=a[b.pivot]
   for j=b.pivot,count do a[j]=a[j]-f*b.a[j] end
   value=value-f*b.value
  end
  local pivot;for j=1,count do if math.abs(a[j])>1e-12 then pivot=j;break end end
  if pivot then
   local d=a[pivot];for j=pivot,count do a[j]=a[j]/d end
   basis[#basis+1]={a=a,pivot=pivot,value=value/d}
   table.sort(basis,function(a,b) return a.pivot<b.pivot end)
  else residual=math.max(residual,math.abs(value)) end
 end
 for _,row in ipairs(p.aqueous) do
  local c=state.concentrations[row.id] or 0
  if c>0 then insert(row,math.log(c,10)-row.log_beta) end
 end
 for _,row in ipairs(p.solids) do
  local si=state.diagnostics.saturation_indices[row.id]
  if (state.solid_concentrations[row.id] or 0)>0 and type(si)=='number' and math.abs(si)<=2e-10 then
   insert(row,-row.log_beta)
  end
 end
 if residual>=1e-8 then
  return nil,'Electron potential reconstruction is ill-conditioned on the certified chemical state'
 end
 local target={};for i,name in ipairs(p.components) do
  target[i]=name=='charge' and 1 or name=='hydrogen-excess' and -1 or 0
 end
 local value=0
 for _,b in ipairs(basis) do
  local f=target[b.pivot];value=value+f*b.value
  for j=b.pivot,count do target[j]=target[j]-f*b.a[j] end
 end
 for _,v in ipairs(target) do if math.abs(v)>1e-10 then
  return nil,'Electron potential is not determined by the positive aqueous/present-solid face'
 end end
 return p.potential_anchor_V+p.slope_V*value
end
-- Recover the variable amount of unit-activity water and recheck all original
-- atomic balances. The upstream volume convention is 1000/18 mol water per L;
-- reaction water changes this amount, never the prescribed liquid volume.
function M.certify_water(p,state,atoms,reference_water)
 reference_water=reference_water or 1000/18
 local sums={}
 for _,field in ipairs({'concentrations','solid_concentrations'}) do
  for id,n in pairs(state[field]) do util.add(sums,p.atomic_atoms[id],n) end
 end
 local water=reference_water+(atoms.O or 0)-(sums.O or 0)
 assert(water==water and water>=0,'Atomic equilibrium consumed more water than introduced')
 local error=0
 local names=util.copy(atoms);for name in pairs(sums) do names[name]=names[name] or 0 end
 names.H=names.H or 0;names.O=names.O or 0
 for name in pairs(names) do
  local multiplier=name=='H' and 2 or name=='O' and 1 or 0
  local target=(atoms[name] or 0)+multiplier*reference_water
  local actual=(sums[name] or 0)+multiplier*water
  local residual=math.abs(actual-target)/math.max(math.abs(actual)+math.abs(target),1e-300)
  assert(residual<=2e-10,'Original atomic balance failed: '..name)
  error=math.max(error,residual)
 end
 state.diagnostics.original_atomic_balance=error
 state.diagnostics.water_mol_L=water
end
return M
