// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A closed solid the listing hands over to a repair (cad_document_v16.md section 4.4: "hand_over": "tolerance", checks,
// hand_over_gap_mm): the import dialog offers a repair at that gap rounded up, names the failing tests, and does not let
// the solid be imported alone, which the import refuses `invalid`.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const CHECKS=['SmBrep::Test #82 Tolerance: Vertex tolerance is too wide to excuse by clearance'];

test('the offer: the hand-over gap rounded up at three significant digits, never below it, within the repair\'s 1 mm',async()=>{
 const I=await import(base+'workspace-cad-import.mjs');
 const row=g=>({hand_over:'tolerance',hand_over_gap_mm:g,hand_over_checks:CHECKS});
 // NIST FTC-11's figure (section 4.4): a repair below 0.001876 mm leaves the import's own refusal
 assert.deepEqual(I.repairOffer(row(0.001876)),{gap_mm:0.00188,patch_holes:false,hand_over:true,checks:CHECKS});
 assert.equal(I.repairOffer(row(0.0018741)).gap_mm,0.00188);
 assert.equal(I.repairOffer(row(0.002)).gap_mm,0.002);
 assert.equal(I.repairOffer(row(1)).gap_mm,1);
 assert.equal(I.repairOffer(row(1.5)),null);
 assert.equal(I.repairOffer(row(0)),null);
 assert.equal(I.repairOffer({hand_over:'tolerance'}),null);
 // the open-solid offers are as before
 assert.deepEqual(I.repairOffer({open_kind:'open_solid',repairable_at_mm:0.04999999999999982}),{gap_mm:0.05,patch_holes:false});
});

test('the diagnostic row keeps the three keys of a handed-over solid, and none of another',async()=>{
 const D=await import(base+'workspace-cad-import-diagnostics.mjs');
 const solid={item:164,occurrence:[0],name:'box',names:['box'],closed:true,faces:6,file_faces:6,measure_reliable:false,
  measure:{volume:1000,area:700,bbox:{min:[0,0,0],max:[20,10,5]}}};
 const handed={...solid,hand_over:'tolerance',checks:CHECKS,hand_over_gap_mm:0.000501};
 const [row]=D.diagnoseReply({ok:true,solids:[handed]}).rows;
 assert.deepEqual([row.hand_over,row.hand_over_gap_mm,row.hand_over_checks],['tolerance',0.000501,CHECKS]);
 const [plain]=D.diagnoseReply({ok:true,solids:[solid]}).rows;
 assert.deepEqual([plain.hand_over,plain.hand_over_gap_mm,plain.hand_over_checks],[null,null,null]);
});

test('a solid picked through an offer is imported: accepted as read, or with its repair, though not pickable alone',async()=>{
 const I=await import(base+'workspace-cad-import.mjs');
 // the dialog leaves an acceptable or handed-over solid unpickable and picks it through its offer
 const row={key:'1299@0',item:1299,occurrence:[0],name:'FTC-11',pickable:false};
 assert.deepEqual(I.pickedSelections([row],new Set([row.key])),[],'not picked without an offer');
 assert.deepEqual(I.pickedSelections([{...row,acceptWith:true}],new Set([row.key])),[{item:1299,occurrence:[0],name:'FTC-11',accept:'kernel_check'}]);
 assert.deepEqual(I.pickedSelections([{...row,repairWith:{gap_mm:0.00188}}],new Set([row.key])),[{item:1299,occurrence:[0],name:'FTC-11',repair:{gap_mm:0.00188}}]);
});
