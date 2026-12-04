-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Pure Lua helpers. Lua 5.3+; no engine or filesystem services.
local M = {}

function M.copy(value)
  if type(value) ~= "table" then return value end
  local result = {}
  for key, item in pairs(value) do result[key] = M.copy(item) end
  return result
end

-- Observation is outside scientific snapshots; give observers disposable data.
function M.progress(observer,event)
  if observer then
    assert(type(observer)=='function','Progress observer must be a function')
    observer(M.copy(event))
  end
end

function M.keys(value)
  local result = {}
  for key in pairs(value) do result[#result + 1] = key end
  table.sort(result)
  return result
end

function M.number(value, label, positive)
  assert(type(value) == "number" and value == value and math.abs(value) < math.huge,
    label .. " must be a finite number")
  assert(positive and value > 0 or not positive and value >= 0,
    label .. (positive and " must be positive" or " must be nonnegative"))
  return value
end

function M.fields(value, allowed, label)
  assert(type(value) == "table", label .. " must be a table")
  for key in pairs(value) do
    assert(allowed[key], "Unknown " .. label .. " field: " .. tostring(key))
  end
end

function M.list(value, label)
  assert(type(value) == "table", label .. " must be a list")
  local count = 0
  for key in pairs(value) do
    assert(type(key) == "number" and key >= 1 and key % 1 == 0, label .. " must be a dense list")
    count = count + 1
  end
  assert(count == #value, label .. " must be a dense list")
  for i = 1, count do assert(value[i] ~= nil, label .. " must be a dense list") end
  return value
end

function M.add(target, source, factor)
  for key, value in pairs(source) do
    local sum = (target[key] or 0) + value * factor
    assert(sum == sum and math.abs(sum) < math.huge, "Inventory arithmetic overflow")
    target[key] = sum
  end
end

-- Canonical encoding is unambiguous, independent of table traversal and locale.
-- Only data values are accepted; it is never evaluated as code.
function M.canonical(value)
  local kind = type(value)
  if kind == "nil" then return "n" end
  if kind == "boolean" then return value and "t" or "f" end
  if kind == "string" then return "s" .. #value .. ":" .. value end
  if kind == "number" then
    assert(value == value and math.abs(value) < math.huge, "Nonfinite fingerprint value")
    return "d" .. (string.pack(">d", value):gsub(".", function(c) return string.format("%02x", c:byte()) end))
  end
  assert(kind == "table", "Fingerprint input must contain only data")
  local parts = {}
  for key, item in pairs(value) do parts[#parts + 1] = M.canonical(key) .. M.canonical(item) end
  table.sort(parts)
  return "{" .. table.concat(parts) .. "}"
end

-- SHA-256 of normalized scientific inputs; independent of LuaTeX's optional
-- hashing modules. Verified against published and Python hashlib test vectors.
local K = {
  0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
  0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
  0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
  0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
  0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
  0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
  0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
  0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2,
}
local mask = 0xffffffff
local function ror(x, n) return ((x >> n) | (x << (32-n))) & mask end
function M.sha256(input)
  local length = #input
  local data = input .. "\128" .. string.rep("\0", (55-length) % 64) .. string.pack(">I8", length*8)
  local h = {0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19}
  for offset = 1, #data, 64 do
    local w = {}
    for i=0,15 do w[i] = string.unpack(">I4", data, offset+4*i) end
    for i=16,63 do
      local x,y = w[i-15],w[i-2]
      local s0 = ror(x,7) ~ ror(x,18) ~ (x >> 3)
      local s1 = ror(y,17) ~ ror(y,19) ~ (y >> 10)
      w[i] = (w[i-16]+s0+w[i-7]+s1) & mask
    end
    local a,b,c,d,e,f,g,hh = table.unpack(h)
    for i=0,63 do
      local s1 = ror(e,6) ~ ror(e,11) ~ ror(e,25)
      local ch = (e & f) ~ ((~e) & g)
      local t1 = (hh+s1+ch+K[i+1]+w[i]) & mask
      local s0 = ror(a,2) ~ ror(a,13) ~ ror(a,22)
      local maj = (a & b) ~ (a & c) ~ (b & c)
      local t2 = (s0+maj) & mask
      hh,g,f,e,d,c,b,a = g,f,e,(d+t1)&mask,c,b,a,(t1+t2)&mask
    end
    for i,v in ipairs({a,b,c,d,e,f,g,hh}) do h[i] = (h[i]+v)&mask end
  end
  local result = {}
  for i,v in ipairs(h) do result[i] = string.format("%08x",v) end
  return table.concat(result)
end

return M
