// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v16.md section 16 (track H): a run's `amounts` worded beside its results only where the meshed amount
// differs from the asked one by more than 1 % (`differs`); a heat flux, a convection's area, a pressure's force and a
// body's heat source each have their sentence; partly covered faces (asked null) and amounts within 1 % say nothing.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let A;
test.before(async()=>{A=await import(root+'workspace-cad-amounts.mjs');});
const doc={conditions:[{id:'bc5',kind:'heat_flux'},{id:'bc6',kind:'convection'},{id:'bc7',kind:'pressure'},{id:'bc8',kind:'heat_flux'},{id:'bc9',kind:'heat_flux'}]};
const amounts={conditions:{
 bc5:{quantity:'heat_w',asked:10,applied:9.749,differs:true},
 bc6:{quantity:'area_mm2',asked:314.159,applied:306.15,differs:true},
 bc7:{quantity:'force_n',asked:100,applied:97.4,differs:true,faces:['body3/extrude2/sketch1/end']},
 bc8:{quantity:'heat_w',asked:5,applied:4.99,differs:false},
 bc9:{quantity:'heat_w',asked:null,applied:2.1,differs:null,reason:'partly_covered'}},
 bodies:{body3:{quantity:'heat_w',asked:1.5708,applied:1.53,differs:true},body4:{quantity:'heat_w',asked:2,applied:2,differs:false}}};

test('a line per amount that differs, in both languages; the others are left out',()=>{
 const lines=A.amountLines(amounts,doc);
 assert.deepEqual(lines.map(l=>[l.kind,l.id]),[['condition','bc5'],['condition','bc6'],['condition','bc7'],['body','body3']]);
 assert.equal(lines[0].en,'bc5 (heat flux): 9.749 W of the 10.0 W asked went in: round faces are meshed as polygons.');
 assert.equal(lines[0].ko,'bc5(열유속): 10.0 W 중 9.749 W가 들어감: 둥근 면이 다각형으로 메시됨.');
 assert.equal(lines[1].en,'bc6 (convection): its faces are meshed with 306.2 mm² of the 314.2 mm² they have: round faces are meshed as polygons, so it moves that much less heat.');
 assert.equal(lines[2].en,'bc7 (pressure): 97.4 N of the 100 N asked pushes on the mesh: round faces are meshed as polygons.');
 assert.deepEqual(lines[2].faces,['body3/extrude2/sketch1/end']);
 assert.equal(lines[3].en,'body3 (heat source): 1.53 W of the 1.571 W asked is generated: round faces are meshed as polygons, so the meshed volume is smaller.');
 assert.match(lines[3].ko,/^body3\(열원\): 1\.571 W 중 1\.53 W가 발생함/);
});

test('nothing to say: no amounts, none differing, or a run that answered none',()=>{
 assert.deepEqual(A.amountLines(null,doc),[]);
 assert.deepEqual(A.amountLines({conditions:{bc8:amounts.conditions.bc8}},doc),[]);
 const r={};assert.equal(A.amountsOf(r),undefined);A.keepAmounts(r,null);assert.equal(A.amountsOf(r),null);
 A.keepAmounts(r,amounts);assert.equal(A.amountsOf(r),amounts);
});
