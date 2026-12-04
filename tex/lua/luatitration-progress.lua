-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Terminal presentation with injected output and clock; no engine globals.
local M={}
function M.run(calculate,mode,write,clock)
 assert(mode=='bar' or mode=='off','Progress must be bar or off')
 if mode=='off' then return calculate(nil) end
 local completed,total,points,volume=0,1,0,nil
 local phase_done,phase_total,phase_search=nil,nil,nil
 local stock,stocks,checking=1,1,true
 local last_time,last_bucket=-math.huge,-1
 local function emit(text) write('luatitration '..text);last_time=clock() end
 local function observer(event)
  if event.stage=='start' then emit('solving; checking supplied solutions');return end
  if event.stage=='done' then points=event.points;return end
  if event.stage=='curve' then checking=false;completed=event.completed;total=event.total;points=event.points
  elseif event.stage=='point' then points=event.points;volume=event.volume_L;phase_done=nil;phase_total=nil
  elseif event.stage=='assemblages' then phase_done=event.completed;phase_total=event.total;phase_search=event.search
  elseif event.stage=='stocks' then
   stock=event.completed+1;stocks=event.total
   if clock()-last_time>=1 then emit('checking solution '..(event.completed+1)..'/'..event.total) end
   return
  end
  local bucket=math.floor(20*completed/total)
  -- Initial intervals include all their adaptive descendants. This is a
  -- work-completion indicator, never an estimate of remaining wall time.
  if (event.stage=='curve' and bucket~=last_bucket) or clock()-last_time>=1 then
   local filled=math.floor(12*completed/total)
   local line='['..string.rep('=',filled)..string.rep(' ',12-filled)..'] intervals '..completed..'/'..total..
    '; points '..points
   if checking then line='checking solution '..stock..'/'..stocks end
   if event.stage~='curve' and not checking and volume then
    line=string.format('solving V=%.6g mL',1000*volume)
   end
   if event.stage~='curve' and phase_total then
    if phase_search=='bounded' then line=line..'; phase attempts '..phase_done..' (limit '..phase_total..')'
    else line=line..'; phase candidates '..phase_done..'/'..phase_total end
   end
   emit(line);last_bucket=bucket
  end
 end
 local ok,result=pcall(calculate,observer)
 if not ok then emit('calculation failed; no result published');error(result,0) end
 emit('[====================] done; '..points..' curve points')
 return result
end
return M
