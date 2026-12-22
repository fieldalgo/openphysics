// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A first-order structural or thermo-structural study says, beside its Element order, that first-order elements can
// give much too small a bending deflection (track H's public parts: 21-73 % below second order); other studies and
// second order do not get the line, and the default order is unchanged.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let O;
test.before(async()=>{O=await import(root+'workspace-cad-element-order.mjs');});

test('the bending line at first order, in both languages, and only there',()=>{
 const doc={conditions:[]};
 for(const kind of ['structural','thermo_structural']){
  const notes=O.orderNotes(doc,{kind},null,null);
  assert.deepEqual(notes,[{key:'bending',en:'First-order elements can give much too small a bending deflection: on public parts it came out 21–73 % below second order. Second order is recommended where the part bends.',
   ko:'1차 요소는 굽힘 처짐을 너무 작게 낼 수 있습니다. 공개 부품에서 2차보다 21–73 % 작게 나왔습니다. 부품이 굽는 경우 2차를 권합니다.'}],kind);
  assert.equal(O.orderNotes(doc,{kind,element_order:1},null,null)[0].key,'bending','a written 1 is first order');
  assert.ok(O.orderNotes(doc,{kind,element_order:2},null,null).every(n=>n.key!=='bending'),'second order has its cost notes, not this');
 }
 for(const kind of ['steady_heat','transient_heat','electric','joule','sweep'])assert.deepEqual(O.orderNotes(doc,{kind},null,null),[],kind);
 assert.deepEqual(O.orderNotes(doc,null,null,null),[]);
});
