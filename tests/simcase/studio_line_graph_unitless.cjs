// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A line graph of a quantity without a unit (a buckling load factor, an element order in a parameter sweep) writes no
// empty "()" after its title, and its words no doubled space; a quantity with a unit keeps it.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

test('a line graph without a unit says none',async()=>{
 const {lineGraph}=await import(root+'workspace-model3d-time.mjs');
 const points={'Buckling load factor 1':[[60,183.541],[80,103.392]]};
 const bare=lineGraph(points,{title:'Buckling load factor 1',yUnit:'',x:{name:'cw',unit:'mm'},dots:true});
 assert.match(bare,/>Buckling load factor 1<\/text>/);
 assert.doesNotMatch(bare,/\(\)/);
 assert.doesNotMatch(bare,/ {2}/);
 const hz=lineGraph({'Mode 1':[[30,3624],[40,2039]]},{title:'Mode 1',yUnit:'Hz',x:{name:'cw',unit:'mm'},dots:true});
 assert.match(hz,/>Mode 1 \(Hz\)<\/text>/);
 assert.match(hz,/2,039 Hz at 40 mm|2039 Hz at 40 mm/);
});
