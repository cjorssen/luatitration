-- Copyright 2026 Christophe Jorssen <christophe.jorssen@gmail.com>.
-- Original code/documentation: LPPL 1.3c or later; maintained.
-- See LICENSE for the work definition; chemical data retain separate terms.
-- Public pure Lua entry point. Loading a source catalogue is the caller's job.
-- Engine services remain isolated in luatitration-tex.lua.
return {
  version="0.5.0",
  reactions=require("luatitration-reactions"),
  upstream=require("luatitration-upstream"),
  network=require("luatitration-network"),
  protocol=require("luatitration-protocol"),
  selection=require("luatitration-selection"),
  observables=require("luatitration-observables"),
  redox=require("luatitration-redox"),
  calculation=require("luatitration-calculation"),
  solids=require("luatitration-solids"),
  equilibrium=require("luatitration-equilibrium"),
  acidbase=require("luatitration-acidbase"),
  database=require("luatitration-database"),
  preparation=require("luatitration-preparation"),
  inventory=require("luatitration-inventory"),
}
