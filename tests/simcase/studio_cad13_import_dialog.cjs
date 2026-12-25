// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The import dialog in plain words (batch 13, topic E): the schema without its numbers; solids that a repair or an
// acceptance offered in their rows makes importable are counted as importable after that choice; the kernel's test
// names sit under the reader's text, the sentences say what the tests find.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let D,I,A;
test.before(async()=>{D=await import(root+'workspace-cad-import-diagnostics.mjs');I=await import(root+'workspace-cad-import.mjs');A=await import(root+'workspace-cad-accept.mjs');});

test('the schema line has no numbers',()=>{
 assert.equal(I.schemaName('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }'),'AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF');
 assert.equal(I.schemaName('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {1 0 10303 442 4 1 4}'),'AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF');
 assert.equal(I.schemaName('CONFIG_CONTROL_DESIGN'),'CONFIG_CONTROL_DESIGN');
 assert.equal(I.schemaName(null),null);
});

test('solids made importable by a choice in their row are counted, and the choice named',()=>{
 const base={solids:3,importable:0,open:2,repair:0,uncertain:0,acceptable:1,sheets:0,surface_models:2,open_solids:0,mergeable:35};
 assert.equal(D.summaryWords({...base,offered:{count:1,repair:true,accept:true}}).en,
  '3 solids · 1 can be imported (1 after a repair or by accepting it as read) · 1 fails only the kernel\'s strict check (can be accepted) · 2 open (2 surface models) · 35 faces split a surface with a neighbour');
 assert.equal(D.summaryWords({...base,offered:{count:1,repair:true,accept:true}}).ko.split(' · ')[1],'가져올 수 있음 1개(1개는 수리하거나 읽은 그대로 받아들인 뒤)');
 assert.equal(D.summaryWords({...base,acceptable:0,open_solids:1,surface_models:0,open:1,mergeable:0,solids:1,offered:{count:1,repair:true,accept:false}}).en,
  '1 solid · 1 can be imported (1 after a repair) · 1 open (1 open solid)');
 assert.match(D.summaryWords({...base,offered:{count:1,repair:false,accept:true}}).en,/1 can be imported \(1 if accepted as read\)/);
 // nothing offered: as before
 assert.equal(D.summaryWords({...base,offered:{count:0,repair:false,accept:false}}).en.split(' · ')[1],'0 can be imported');
 assert.equal(D.summaryWords(base).en.split(' · ')[1],'0 can be imported');
});

test('an acceptable solid\'s note says what its tests find; the kernel\'s text is the reader\'s',()=>{
 const gap={class:'SmBrep',number:0,label:'Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol',count:3};
 const other={class:'SmBSplineCurve',number:14,label:'Other: x',count:1};
 const w=A.acceptableWords({tests:[gap,other],volume_mm3:1000.02,mesh_volume_mm3:999.7,bound_mm3:0.6});
 assert.match(w.en,/as it is: an edge does not quite reach its first corner \(3 places\); SmBSplineCurve::Test #14 Other: x\. It is closed/);
 assert.ok(!w.en.includes('SmBrep')&&!w.ko.includes('SmBrep'));
 // a test Studio has no words for stays in the sentence as printed, and is not repeated below
 assert.equal(w.printed,'SmBrep::Test #0 Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol');
});
