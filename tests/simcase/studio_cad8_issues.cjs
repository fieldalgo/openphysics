// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 sections 4.4 and 4.5: the solid list reads the listing's structured `issues`, words an
// open entry from its open_kind with the worker's estimate of the sewing gap, and shows a solid's instance,
// colour, layer and visibility. Replies recorded in cad8_step_issues_replies.json.
const test=require('node:test'),assert=require('node:assert/strict');
const R=require('./cad8_step_issues_replies.json').replies;
const base='../../packages/simcase/src/simcase/studio/static/';
let D,K;
test.before(async()=>{D=await import(base+'workspace-cad-import-diagnostics.mjs');K=await import(base+'workspace-cad-ko.mjs');});
const notes=row=>row.notes.map(n=>`${n.kind}:${n.severity}${n.code?':'+n.code:''}`);
const summary=reply=>D.summaryWords(D.diagnosisSummary(D.diagnoseReply(reply)));

test('needs_repair: uncertain measure, worded, with the kernel message kept beside it',()=>{
 for(const reply of [R.box_vertex_off,R.iges_shift]){
  const [row]=D.diagnoseReply(reply).rows;
  assert.deepEqual([row.status,row.reliable,row.volume_mm3,row.area_mm2],['uncertain',false,null,null]);
  assert.deepEqual(notes(row),['needs_repair:repair:needs_repair','measure_unreliable:check']);
  assert.match(row.notes[0].text,/needs repair before it can be modelled/);
 }
 assert.deepEqual(summary(R.box_vertex_off),{en:'1 solid · 0 can be imported · 1 may not import (it needs a repair not yet tried)',ko:'솔리드 1개 · 가져올 수 있음 0개 · 가져오지 못할 수 있음 1개(아직 해 보지 않은 수리가 필요함)'});
});

test('repaired: seams added and bands split keep their words, and the solid is repaired on import',()=>{
 const [row]=D.diagnoseReply(R.grooved_two_bands).rows;
 assert.equal(row.status,'repair');
 assert.deepEqual(notes(row),['bands_split:info:repaired','seams_added:info:repaired']);
 assert.deepEqual(summary(R.nist_ctc_01_asme1_rd),{en:'1 solid · 1 can be imported · 1 repaired on import',ko:'솔리드 1개 · 가져올 수 있음 1개 · 가져올 때 복구 1개'});
 // a repaired issue whose message has no finer words
 const d=D.diagnoseReply({...R.assembly_pair,issues:[{code:'repaired',item:168,part:'box',paths:[['left']],values:{times:2},message:'face 12 turned'}]});
 assert.deepEqual(d.rows.map(r=>[r.status,notes(r)]),[['repair',['repaired:info:repaired']],['repair',['repaired:info:repaired']]]);
 assert.equal(d.rows[0].notes[0].times,2);
 assert.match(d.rows[0].notes[0].ko,/읽는 도중 무언가를 고쳤습니다/);
});

test('the file code keeps the stated-area explanation by an open sheet, and the summary names a surface model',()=>{
 const d=D.diagnoseReply(R.nist_ctc_05_asme1_rd);
 assert.deepEqual(d.parts.NIST_CTC_05_ASME1_RD.map(n=>[n.kind,n.severity,n.code,!!n.explained]),[['stated_area','info','file',true]]);
 assert.deepEqual(d.rows.map(r=>[r.status,r.open_kind]),[['open','surface_model'],['ok',null]]);
 assert.deepEqual(summary(R.nist_ctc_05_asme1_rd),{en:'2 solids · 1 can be imported · 1 open (1 surface model) · 47 faces split a surface with a neighbour',
  ko:'솔리드 2개 · 가져올 수 있음 1개 · 열림 1개(곡면 모델 1개) · 이웃과 한 곡면을 나눈 면 47개'});
});

test('the other codes are worded; an unknown one keeps its message',()=>{
 const issue=(code,values={})=>({code,item:168,part:'box',paths:[],values:{times:1,...values},message:`kernel says ${code}`});
 const d=D.diagnoseReply({...R.assembly_pair,issues:[issue('not_imported'),issue('refused'),issue('face_left_out',{faces:1}),issue('faces_not_shown',{faces:3}),issue('later_kernel_code')]});
 assert.deepEqual(notes(d.rows[0]),['not_imported:blocks:not_imported','refused:blocks:refused','face_left_out:check:face_left_out','faces_not_shown:info:faces_not_shown','reader:info:later_kernel_code']);
 const n=d.rows[0].notes;
 assert.equal(n[3].en,'3 faces could not be divided into triangles for display and are not shown; they are still part of the solid.');
 assert.equal(n[3].ko,'면 3개를 화면용 삼각형으로 나누지 못해 보이지 않습니다. 솔리드에는 그대로 있습니다.');
 assert.deepEqual([n[4].en,n[4].verbatim],['kernel says later_kernel_code',true]);
 // a file issue with no finer words, and an issue about a part with no listed solid
 const f=D.diagnoseReply({...R.assembly_pair,issues:[{code:'file',item:null,part:null,paths:[],values:{times:1},message:'the file has 3 roots'},
  {code:'not_imported',item:999,part:'bracket',paths:[['bracket']],values:{times:2},message:'part bracket not read'}]});
 assert.deepEqual(f.file.map(x=>[x.kind,x.severity]),[['file','check']]);
 assert.deepEqual(f.parts.bracket.map(x=>[x.kind,x.times]),[['not_imported',2]]);
});

test('an open solid: free edges, loops, largest gap, and the estimated sewing gap',()=>{
 const [lifted]=D.diagnoseReply(R.lifted_top).rows,[missing]=D.diagnoseReply(R.box_missing_face).rows;
 assert.deepEqual([lifted.open_kind,lifted.free_edges,lifted.loops.length],['open_solid',8,2]);
 const [le,lk]=K.openShellWords(lifted);
 assert.equal(le,'Open solid: the file gives a solid whose shell does not close: 8 free edges in 2 loops (60 mm, 60 mm), the largest gap 0.05 mm. Sewing at a gap of about 0.05 mm looks likely to close it (an estimate). If it does not close, the import is refused.');
 assert.equal(lk,'열린 솔리드: 파일이 준 솔리드의 셸이 닫히지 않습니다(자유 모서리 8개, 고리 2개 60 mm·60 mm, 가장 큰 틈 0.05 mm). 꿰매기 틈 약 0.05 mm로 닫힐 것으로 보입니다(추정). 닫히지 않으면 가져오기가 거부됩니다.');
 assert.match(K.openShellWords(missing)[0],/4 free edges in 1 loop \(60 mm\), the largest gap 10 mm\. Sewing cannot close it: its free edges do not pair up, as where a face is missing\./);
 // an estimate above the repair's 1 mm is not offered
 assert.match(K.openShellWords({...lifted,repairable_at_mm:2.5})[0],/about 2\.5 mm \(an estimate\), more than the 1 mm a repair sews/);
 assert.deepEqual(summary(R.lifted_top).en,'1 solid · 0 can be imported · 1 open (1 open solid)');
 // the refusal of an open import words its params the same way
 const t=K.cadRefusal({code:'CAD_IMPORT',params:{reason:'open',...R.lifted_top.solids[0]}},{version:16});
 assert.match(t.en,/^The import cannot be made: the solid is not closed\. Open solid: .* Sewing at a gap of about 0\.05 mm looks likely to close it \(an estimate\)\./);
 assert.match(t.ko,/꿰매기 틈 약 0\.05 mm로 닫힐 것으로 보입니다\(추정\)/);
 assert.match(K.openShellWords(D.diagnoseReply(R.nist_ctc_05_asme1_rd).rows[0])[0],/^Surface model: /);
});

test('instance names, colour, layer and visibility come through as display facts',()=>{
 const pair=D.diagnoseReply(R.assembly_pair).rows;
 assert.deepEqual(pair.map(r=>[r.instance,r.color,r.layer,r.hidden]),[['left',null,null,false],['right',null,null,false]]);
 const nist=D.diagnoseReply(R.nist_ctc_01_asme1_rd).rows[0];
 assert.deepEqual([nist.layer,nist.color.length],['1',3]);
 const asm=D.diagnoseReply(R.iges_assembly).rows;
 assert.deepEqual(asm.map(r=>r.instance),[null,'213','215','217']);
 // bad values are dropped
 const odd=D.diagnoseReply({...R.assembly_pair,solids:R.assembly_pair.solids.map(s=>({...s,color:[2,0,0],layer:'',hidden:'yes',instance:''}))}).rows[0];
 assert.deepEqual([odd.color,odd.layer,odd.hidden,odd.instance],[null,null,false,null]);
});

test('the presentation line under a solid name',async()=>{
 const I=await import(base+'workspace-cad-import.mjs');
 const nist=D.diagnoseReply(R.nist_ctc_01_asme1_rd).rows[0];
 assert.deepEqual(I.presentationWords(nist),{en:'Colour #98aaaf · layer 1',ko:'색 #98aaaf · 레이어 1'});
 assert.deepEqual(I.presentationWords({instance:'left',color:null,layer:null,hidden:true}),{en:'Instance left · hidden in the file',ko:'인스턴스 left · 파일에서 숨김'});
 assert.equal(I.presentationWords({instance:null,color:null,layer:null,hidden:false}),null);
});
