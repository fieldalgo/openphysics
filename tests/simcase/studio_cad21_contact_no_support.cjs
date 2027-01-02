// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD_STRUCTURE_ANCHOR reason none among bodies in contact (cad_document_v17.md section 11.6): one support can hold
// the others through the contact, where separated bodies each need their own.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

// CT17's wall and block in contact, the floor (the only body with a support) left out of the study's bodies: the
// params the server gave at this tree
const doc=interfaces=>({format:'openphysics-cad',version:17,name:'Walls',unit:'mm',next_id:30,files:[],workplanes:[],commands:[],
 materials:[],bodies:[],interfaces,conditions:[],studies:[]});

test('no support among bodies in contact: add one to at least one of them; separated bodies as before',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=(params,d)=>W.cadRefusal({code:'CAD_STRUCTURE_ANCHOR',params,path:''},d);
 let r=R({reason:'none',bodies:['body8','body12']},doc([{bodies:['body8','body12'],state:'contact'}]));
 assert.equal(r.en,'body8, body12 have no support (a fixed support, a prescribed displacement or a symmetry face) on an exposed face, so they are free to move. Add one to at least one of them: bodies in contact can hold each other through the contact once one of them is supported, but separated bodies each need their own.');
 assert.equal(r.ko,'body8, body12의 드러난 면에 지지 조건(고정 지지, 변위 지정, 대칭)이 없어 자유롭게 움직입니다. 그 가운데 적어도 하나에 지지 조건을 더하세요. 접촉한 바디는 하나가 지지되면 접촉으로 서로를 받칠 수 있지만, 분리된 바디는 각자 지지 조건이 필요합니다.');
 for(const d of [doc([{bodies:['body8','body12'],state:'separated'}]),doc([{bodies:['body8','body3'],state:'contact'}]),null]){
  r=R({reason:'none',bodies:['body8','body12']},d);
  assert.match(r.en,/ Add one; bodies that touch without being bonded each need their own\.$/,'no pair in contact among them');
  assert.match(r.ko,/하나를 더하세요\. 붙지 않고 맞닿은 바디는 각자 지지 조건이 필요합니다\.$/);
 }
});
