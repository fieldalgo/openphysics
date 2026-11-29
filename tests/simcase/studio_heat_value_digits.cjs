// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The heat plate's words rounded each value to 1e-6, so a flux of 1e-7 W/m² read "0" and
// k = 1e-7 W/(m·K) read "k 0". They now keep six significant digits, as the Joule view does.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';

test('small and large heat values keep their significant digits',async()=>{
 const H=await import(STATIC+'workspace-heat.mjs');
 assert.equal(H.sideText({type:'flux',inward_heat_flux:1e-7}),'inward q = 1e-7 W/m²');
 assert.equal(H.sideText({type:'flux',inward_heat_flux:-2.5e-9}),'inward q = -2.5e-9 W/m²');
 assert.equal(H.sideText({type:'temperature',temperature:293.15}),'T = 293.15 K');
 assert.equal(H.sideText({type:'convection',h:1.23456789e-4,ambient:300}),'h = 0.000123457 W/(m²·K), T∞ = 300 K');
 assert.equal(H.thermalSummary({...H.DEFAULT_THERMAL,conductivity:1e-7}),'30 × 20 mm · k 1e-7 W/(m·K)');
 assert.equal(H.thermalSummary({...H.DEFAULT_THERMAL,source:5e9}),'30 × 20 mm · k 12.5 W/(m·K) · Q 5000000000 W/m³');
});
