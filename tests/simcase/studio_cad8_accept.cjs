// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 section 4.9 (draft): a solid that fails only the kernel's strict check. The listing's
// `acceptable` in words before import, the record's `accepted_bodies` read and worded beside the run.
const test=require('node:test'),assert=require('node:assert/strict');
const R=require('./cad8_step_issues_replies.json').replies;
const base='../../packages/simcase/src/simcase/studio/static/';
let A,D,I,H,V;
test.before(async()=>{
 A=await import(base+'workspace-cad-accept.mjs');D=await import(base+'workspace-cad-import-diagnostics.mjs');
 I=await import(base+'workspace-cad-import.mjs');H=await import(base+'workspace-cad-heat-record.mjs');V=await import(base+'workspace-cad-result-view.mjs');
});
const gap={class:'SmBrep',number:0,label:'Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol',count:3};
const cusp={class:'SmBSplineCurve',number:14,label:'Bad CurveCusp: 3D BSplineCurve Warning: Extremely small radius of curvature (often an almost kink point - sometimes what\'s desired)',count:1};
const acceptable={tests:[gap,cusp],volume_mm3:1000.02,mesh_volume_mm3:999.7,bound_mm3:0.6};

test('every test of the table has words, matched by class, number and name (the label before its colon)',()=>{
 assert.equal(A.ACCEPT_TESTS.length,11);
 assert.deepEqual(A.acceptTestWords(gap),{en:'an edge does not quite reach its first corner (3 places)',ko:'모서리가 첫 꼭짓점에 조금 못 미칩니다(3곳)'});
 assert.equal(A.acceptTestWords(cusp).en,'an edge\'s curve bends almost to a point');
 // the message after the colon can carry values: not compared
 assert.equal(A.acceptTestWords({...gap,label:'Bad Gap: gap 0.0021 at edge 7',count:1}).en,'an edge does not quite reach its first corner');
 // the same number in the same class with another name is another test: shown as the kernel prints it
 assert.equal(A.acceptTestWords({...cusp,label:'Other: x'}).en,'SmBSplineCurve::Test #14 Other: x');
 assert.equal(A.acceptTestWords({...gap,number:1}).en,'a corner lies slightly off a face, at an edge\'s start (3 places)');
 for(const t of A.ACCEPT_TESTS)assert.ok(t.en&&t.ko&&A.acceptTestWords({...t,count:1}).en===t.en);
});

test('the listing: an acceptable solid is its own status, worded before import, and is not picked by default',()=>{
 const plain=D.diagnoseReply(R.box_vertex_off).rows[0];
 assert.equal(plain.status,'uncertain');
 const reply={...R.box_vertex_off,solids:[{...R.box_vertex_off.solids[0],acceptable}]};
 const [row]=D.diagnoseReply(reply).rows;
 assert.equal(row.status,'acceptable');
 assert.deepEqual(row.acceptable,acceptable);
 const note=row.notes.find(n=>n.kind==='acceptable');
 assert.match(note.en,/only on tests that leave its shape for analysis as it is: an edge does not quite reach its first corner \(3 places\); an edge's curve bends almost to a point\. /);
 // the tests as the kernel printed them are the note's reader text (batch 13, topic E)
 assert.equal(note.text.split('\n')[0],'SmBrep::Test #0 Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol');
 assert.match(note.text.split('\n')[1],/^SmBSplineCurve::Test #14 Bad CurveCusp: /);
 assert.match(note.en,/1000\.02 mm³, its mesh 999\.7 mm³, within 0\.6 mm³/);
 assert.match(note.ko,/모서리가 첫 꼭짓점에 조금 못 미칩니다\(3곳\); 모서리의 곡선이 거의 한 점으로 꺾입니다/);
 assert.ok(!row.notes.some(n=>n.kind==='measure_unreliable'));
 assert.deepEqual(D.summaryWords(D.diagnosisSummary(D.diagnoseReply(reply))).en,'1 solid · 1 can be imported · 1 fails only the kernel\'s strict check (can be accepted)');
 // malformed or absent: not acceptable (the row is as before)
 for(const bad of [null,{...acceptable,tests:[]},{...acceptable,tests:[{...gap,count:0}]},{...acceptable,bound_mm3:-1},{...acceptable,extra:1},{...acceptable,tests:[gap,gap]}])
  assert.equal(D.diagnoseReply({...reply,solids:[{...reply.solids[0],acceptable:bad}]}).rows[0].status,'uncertain');
 // the selection carries the key only when the user accepted the solid
 const rows=D.diagnoseReply(reply).rows;
 assert.deepEqual(I.pickedSelections(rows,new Set([rows[0].key])).map(s=>s.accept),[undefined]);
 rows[0].acceptWith=true;
 assert.deepEqual(I.pickedSelections(rows,new Set([rows[0].key])).map(s=>s.accept),['kernel_check']);
});

test('accepted_bodies: read only for bodies the document imports with the key, and worded beside the run',()=>{
 const doc={commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[],surfaces:'analytic',accept:'kernel_check'},
  {op:'import',id:'import4',file:'file1',body:'body5',item:2,occurrence:[]}]};
 const list=[{body:'body3',tests:[gap]}];
 assert.equal(A.isAcceptedBodies(list,doc),true);
 assert.equal(A.isAcceptedBodies([{body:'body5',tests:[gap]}],doc),false);
 assert.equal(A.isAcceptedBodies([...list,...list],doc),false);
 assert.equal(A.isAcceptedBodies([],doc),false);
 assert.equal(A.isAcceptedBodies([{body:'body3',tests:[gap],extra:1}],doc),false);
 const r={result:'x',document:doc,versions:{},accepted_bodies:list};
 assert.deepEqual(H.withoutAccepted(r),{result:'x',document:doc,versions:{}});
 // the record's last key (section 4.9), nowhere else
 assert.equal(H.withoutAccepted({result:'x',document:doc,accepted_bodies:list,versions:{}}),null);
 // an assembly names an accepted part body once per instance, qualified
 const asm={kind:'assembly',parts:[{id:'partdef1',commands:doc.commands}],instances:[{id:'inst4',part:'partdef1'},{id:'inst5',part:'partdef1'}]};
 assert.deepEqual([...A.acceptedImports(asm)],['inst4:body3','inst5:body3']);
 assert.equal(A.isAcceptedBodies([{body:'inst5:body3',tests:[gap]}],asm),true);
 assert.equal(A.isAcceptedBodies([{body:'body3',tests:[gap]}],asm),false);
 assert.equal(H.withoutAccepted({...r,accepted_bodies:[{body:'body5',tests:[gap]}]}),null);
 assert.equal(H.withoutUnconfirmed({...r,accepted_bodies:'yes'}),null);
 const w=A.acceptedWarning(r);
 assert.equal(w.en,'Imported despite the kernel\'s strict check: this body was used as read. body3: an edge does not quite reach its first corner (3 places). These tests leave the shape for analysis as it is; check the results near those edges and faces.');
 assert.match(w.ko,/^커널의 엄격한 검사를 통과하지 못했지만 가져왔습니다: 이 바디는 읽은 그대로 쓰였습니다\. body3: /);
 assert.equal(A.acceptedWarning({}),null);
 // the result header's slot: once per body over the records drawn (a comparison draws two)
 assert.deepEqual(V.resultWarnings([r,r]).map(x=>[x.kind,x.en]),[['accepted',w.en]]);
 assert.deepEqual(V.resultWarnings([{}]),[]);
});
