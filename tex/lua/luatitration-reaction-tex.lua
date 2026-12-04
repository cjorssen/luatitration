-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Optional reaction-analysis transport. All text is read as macro data.
return function(M,api)
 local util=require('luatitration-util')
 local reactions=require('luatitration-reactions')
 local units=require('luatitration-units')
 local read,set,guarded=api.read,api.set,api.guarded
 local function list(text,convert)
  local out={};if text=='' then return out end
  for item in (text..','):gmatch('(.-),') do
   item=item:match('^%s*(.-)%s*$');assert(item~='','Empty reaction list entry')
   out[#out+1]=convert and convert(item) or item
  end
  return out
 end
 local function number(name,dimension)
  local s=read(name);if s~='' then return units.parse(s,dimension or 'number') end
 end
 function M.reaction_begin()
  guarded(function()
   local d=assert(api.drafts[#api.drafts]);d.equations=d.equations or {}
   d.current_reaction={id=read('reactionid'),stoichiometry={}}
  end)
 end
 function M.reaction_component()
  guarded(function()
   local r=assert(api.drafts[#api.drafts].current_reaction,'Reaction coefficient outside an equation')
   local name=read('component');assert(r.stoichiometry[name]==nil,'Repeated reaction coefficient')
   r.stoichiometry[name]=units.parse(read('coefficient'),'number')
  end)
 end
 function M.reaction_end()
  guarded(function() local d=api.drafts[#api.drafts];d.equations[#d.equations+1]=d.current_reaction;d.current_reaction=nil end)
 end
 function M.analyze_reactions()
  local d=table.remove(api.drafts);if d.invalid then return end
  guarded(function()
   local h,old=api.resolve();assert(old.calculation,'Reaction analysis requires a calculated titration')
   assert(read('name'):match('^%s*(.-)%s*$')~=read('lookupname'):match('^%s*(.-)%s*$'),'Use a distinct reaction analysis name')
   local refine=read('reactionrefine');assert(refine=='true' or refine=='false','refine must be true or false')
   local a=reactions.analyze(api.catalogue(old.data_source),old.calculation,{
    reference=read('reactionreference'),normalization=read('reactionnormalization'),dependent=read('reactiondependent'),
    completion=read('reactioncompletion'),equations=d.equations,
    volumes_L=list(read('reactionvolumes'),function(v) return units.parse(v,'volume') end),refine=refine=='true',
    absolute_tolerance_mol=number('reactionabstolerance','amount'),relative_tolerance=number('reactionreltolerance'),max_points=number('reactionmaxpoints')})
   texio.write_nl('log',reactions.report(a))
   api.publish({stage='reaction-analysis',analysis=a,parent_handle=h,data_source=old.data_source},read('name'))
  end)
 end
 function M.reaction_point()
  local d=table.remove(api.drafts);if d.invalid then return end
  guarded(function()
   local _,old=api.resolve();assert(old.analysis,'An analysis is required')
   assert(read('name'):match('^%s*(.-)%s*$')~=read('lookupname'):match('^%s*(.-)%s*$'),'Use a distinct reaction point name')
   local parent=api.registry[old.parent_handle]
   local p=reactions.point(api.catalogue(old.data_source),parent.calculation,old.analysis,number('reactionvolume','volume'))
   api.publish({stage='reaction-point',reaction_point=p,analysis_fingerprint=old.analysis.fingerprint,
    data_source=old.data_source},read('name'))
  end)
 end
 function M.reaction_log()
  guarded(function() local _,e=api.resolve();assert(e.analysis,'A reaction analysis is required');texio.write_nl('log',reactions.report(e.analysis)) end)
 end
 function M.export_reactions(e,data)
  local a=e.analysis
  local function point(prefix,p)
   data[prefix..'volume']=p.volume_L;data[prefix..'residual']=p.residual_mol
   for id,x in pairs(p.extents) do data[prefix..'extent/'..id]=x end
   if a then for i,r in ipairs(a.rows) do data[prefix..'change/'..i]=p.changes[r.id] end
   else for i,id in ipairs(util.keys(p.changes)) do
    data['species/'..i]=id;data[prefix..'change/'..i]=p.changes[id]
   end end
  end
  if a then
   data.fingerprint=a.fingerprint;data['parent fingerprint']=a.parent_fingerprint
   data['reaction count']=#a.equations;data['basis count']=#a.basis;data['point count']=#a.points
   data.reference=a.reference;data.normalization=a.normalization;data['basis labels']=table.concat(a.basis,',')
   data['mesh check']=a.mesh_check;data.amplification=a.amplification
   for i,id in ipairs(a.basis) do data['basis/'..i]=id end
   for i,r in ipairs(a.rows) do data['species/'..i]=r.id end
   for i,r in ipairs(a.equations) do
    local prefix='reaction/'..i..'/'
    for _,field in ipairs({'id','equation','status','origin','logK','condition','water'}) do data[prefix..field]=r[field] end
    data[prefix..'dependence']=r.dependence and util.canonical(r.dependence) or ''
    data['reaction id/'..r.id]=i
   end
   for i,p in ipairs(a.points) do point('point/'..i..'/',p) end
  elseif e.reaction_point then
   data['analysis fingerprint']=e.analysis_fingerprint;point('',e.reaction_point)
  end
 end
 function M.reaction_coordinates(h,e)
  local kind=read('plotkind');local analysis_entry=e
  assert(read('reactionautolabels')=='auto' or read('reactionautolabels')=='off','reaction labels must be auto or off')
  if kind=='curve' then
   local _,entry=api.resolve(read('reactionanalysisname'));analysis_entry=entry
   assert(e.calculation and entry.analysis and entry.analysis.parent_fingerprint==e.calculation.fingerprint,'Reaction analysis does not match the plotted calculation')
  end
  local a=assert(analysis_entry.analysis,'A reaction analysis is required')
  local db=api.catalogue(analysis_entry.data_source)
  local q=read('quantity');if q=='pH' then q='reaction extent' end
  local options={quantity=q,derivative=number('derivative'),x_unit=read('xunit'),
   y_unit=read('yunit')~='' and read('yunit') or nil,order=read('reactionorder'),top=number('reactiontop'),
   minimum=number('reactionminimum'),relative_minimum=number('reactionrelative'),score_floor=number('reactionfloor')}
  if read('species')~='' then options.species=db.resolve(read('species')) end
  if read('reactionselection')~='' then options.reactions=list(read('reactionselection')) end
  if kind=='curve' and q~='species change' then options.reactions={read('reactionid')} end
  if kind=='bars' then
   local parent=api.registry[analysis_entry.parent_handle]
   options.point=reactions.point(db,parent.calculation,a,number('reactionvolume','volume'))
  end
  local view=reactions.view(a,options);assert(#view.reactions>0,'No reactions pass the display filter')
  local out,ticks,labels={},{},{}
  for i,id in ipairs(view.reactions) do ticks[i]=tostring(i);labels[i]='\\detokenize{'..id..'}' end
  if kind=='curve' then
   local id=view.reactions[1]
   for _,p in ipairs(view.points) do out[#out+1]=string.format('(%.17g,%s)',p.x,p.values[id]~=false and string.format('%.17g',p.values[id]) or 'nan') end
  elseif kind=='map' then
   assert(#view.points>=2,'Reaction map needs at least two columns')
   -- PGFPlots image matrices require two rows. A single selected reaction
   -- is rendered as two identical half-height strips of its one display band;
   -- this is geometric duplication, never a second reaction or data value.
   for i,id in ipairs(view.reactions) do
    local positions=#view.reactions==1 and {.75,1.25} or {i}
    for _,y in ipairs(positions) do for _,p in ipairs(view.points) do
     out[#out+1]=string.format('(%.17g,%.17g) [%s]',p.x,y,p.values[id]~=false and string.format('%.17g',p.values[id]) or 'nan')
    end end
   end
  else
   assert(kind=='bars','Unknown reaction plot type')
   for i,id in ipairs(view.reactions) do
    local value=view.points[1].values[id]
    out[#out+1]=string.format('(%d,%s)',i,value~=false and string.format('%.17g',value) or 'nan')
   end
  end
  texio.write_nl('log',string.format('luatitration reaction view: %s, %s; fixed rows %s; maximum omitted absolute sum %.12g; analysis %s',kind,q,table.concat(view.reactions,', '),view.maximum_omitted_absolute_sum,a.fingerprint))
  set('reactionticks',table.concat(ticks,','));set('reactionlabels',table.concat(labels,','));set('reactioncolumns',#view.points)
  set('coordinates',table.concat(out,' '));set('plothandle',h);set('plotvalid','1')
 end
end
