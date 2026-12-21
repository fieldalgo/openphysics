// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The conditions list of the face panel (workspace-cad-boundaries.mjs) names every kind of condition and its
// value: the thermal kinds of version 6, the electric kind of version 10 and the structural kinds of version
// 11, in English and Korean. An electric or structural condition used to read as its id with no value
// ("bc42 · potential ·").
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const en=(e,k)=>e,ko=(e,k)=>k;

test('every condition kind has words in both languages',async()=>{
 const B=await import(base+'workspace-cad-boundaries.mjs'),S=await import(base+'workspace-cad-schema.mjs');
 const kinds=['fixed_temperature','convection','heat_flux','mesh_size',...S.CAD_ELECTRIC_KINDS,...S.CAD_STRUCTURAL_KINDS];
 for(const k of kinds){
  const o=B.kindWords(k,ko);
  assert.match(o,/[가-힣]/,`${k} has no Korean, so it reads as its id`);
 }
 assert.equal(B.kindWords('potential',en),'potential');assert.equal(B.kindWords('potential',ko),'전위');
 assert.equal(B.kindWords('fixed',en),'fixed support');assert.equal(B.kindWords('fixed',ko),'고정 지지');
 assert.equal(B.kindWords('force',ko),'힘');assert.equal(B.kindWords('displacement',en),'prescribed displacement');
 assert.equal(B.kindWords('fixed_temperature',ko),'고정 온도');
});

test('the value of every kind that carries one, signed with the minus sign',async()=>{
 const B=await import(base+'workspace-cad-boundaries.mjs');
 const v=c=>B.conditionValue(c,en,'mm');
 assert.equal(v({kind:'potential',volts:0.1}),'0.1 V');
 assert.equal(v({kind:'potential',volts:-0.1}),'−0.1 V');
 assert.equal(v({kind:'force',fx:1000,fy:0,fz:-5}),'(1000, 0, −5) N');
 assert.equal(v({kind:'displacement',dx:0.25,dz:-1}),'x 0.25 mm, z −1 mm');
 assert.equal(v({kind:'pressure',pa:2000}),'2000 Pa');
 assert.equal(v({kind:'fixed'}),'');assert.equal(v({kind:'symmetry'}),'');
 assert.equal(v({kind:'fixed_temperature',kelvin:300}),'300 K');
 assert.equal(B.conditionValue({kind:'mesh_size',size:0.5},ko,'mm'),'크기 0.5 mm');
});

test('the legend leaves out an empty value',()=>{
 const src=require('node:fs').readFileSync(require('node:path').join(__dirname,base,'workspace-cad-boundaries.mjs'),'utf8');
 assert.match(src,/kindWords\(c\.kind,word\)\+\(value\?' · '\+value:''\)/);
});
