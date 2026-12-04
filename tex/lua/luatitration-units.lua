-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Strict decimal/unit input, independent of TeX. Never evaluate expressions.
local M={}
local scales={solvent_loading={['kg/L']=1,['g/mL']=1},volume={L=1,mL=1e-3,uL=1e-6},concentration={['mol/L']=1,['mmol/L']=1e-3},
 amount={mol=1,mmol=1e-3},mass={g=1,mg=1e-3},temperature={K=1},potential={V=1,mV=1e-3},conductivity_molar={['S m^2/mol']=1,['mS m^2/mol']=1e-3},number={['']=1}}
local defaults={solvent_loading='kg/L',volume='mL',concentration='mol/L',amount='mol',mass='g',temperature='K',potential='V',conductivity_molar='S m^2/mol',number=''}
function M.parse(text,dimension)
 assert(type(text)=='string','Numeric input must be text')
 text=text:match('^%s*(.-)%s*$')
 local value,unit=text:match('^([+-]?[%d%.]+[eE][+-]?%d+)%s*(.-)$')
 if not value then value,unit=text:match('^([+-]?[%d%.]+)%s*(.-)$') end
 local n=tonumber(value)
 assert(n and n==n and math.abs(n)<math.huge,'Invalid finite decimal: '..text)
 local units=assert(scales[dimension],'Unknown dimension')
 if unit=='' then unit=defaults[dimension] end
 local scale=units[unit]
 assert(scale,'Unsupported '..dimension..' unit: '..tostring(unit))
 n=n*scale;assert(math.abs(n)<math.huge,'Converted numeric overflow')
 return n
end
return M
