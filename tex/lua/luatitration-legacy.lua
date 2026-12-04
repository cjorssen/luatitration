-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Reviewed legacy metal reactions; pure source-to-matrix compilation.
local network=require('luatitration-network')
local M={}
function M.profile(db)
 local p={id='silver-copper-ammonia-v3',redox='off',activity_model='ideal',temperature_K=298.15,
  components={'charge'},master_charges={1},aqueous={},solids={},assignment={},masters={}}
 for _,name in ipairs({'Na+','K+','Cl-','NO3-','CH3COO-','NH3(aq)','Ag+','Br-','I-','Cu^2+'}) do
  local r=db.get(name);p.components[#p.components+1]=r.id;p.master_charges[#p.master_charges+1]=r.charge;p.masters[r.id]=r
 end
 local function add(name,pools)
  local resolved={};for id,n in pairs(pools or {}) do resolved[db.resolve(id)]=n end
  network.source_equation(db,p,name,resolved)
 end
 add('H+',{});add('OH-',{})
 for i=2,#p.components do add(p.components[i],{[p.components[i]]=1}) end
 add('CH3COOH',{['CH3COO-']=1});add('NH4+',{['NH3(aq)']=1})
 for _,halide in ipairs({'Cl','Br','I'}) do
  for n=1,4 do
   local name='Ag'..halide..(n==1 and '(aq)' or n==2 and '2-' or tostring(n)..'^'..(n-1)..'-')
   add(name,{['Ag+']=1,[halide..'-']=n})
  end
  add('Ag'..halide..'(s)',{['Ag+']=1,[halide..'-']=1})
 end
 add('AgNH3+',{['Ag+']=1,['NH3(aq)']=1});add('Ag(NH3)2+',{['Ag+']=1,['NH3(aq)']=2})
 add('AgNO3(aq)',{['Ag+']=1,['NO3-']=1})
 add('AgOH(aq)',{['Ag+']=1});add('Ag(OH)2-',{['Ag+']=1});add('Ag(OH)3^2-',{['Ag+']=1})
 add('AgOH(s)',{['Ag+']=1});add('AgCH3COO(s)',{['Ag+']=1,['CH3COO-']=1})
 -- Cu(II) hydrolysis and ammines from this same source. No Cu(I) conversion.
 add('CuOH+',{['Cu^2+']=1});add('Cu(OH)2(aq)',{['Cu^2+']=1})
 add('Cu(OH)2(s)',{['Cu^2+']=1})
 for n=1,4 do
  add(n==1 and 'CuNH3^2+' or 'Cu(NH3)'..n..'^2+',{['Cu^2+']=1,['NH3(aq)']=n})
 end
 p.proton=db.resolve('H+');p.hydroxide=db.resolve('OH-')
 return p
end
return M
