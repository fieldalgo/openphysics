// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Stage 8 prototype: import diagnostics from the worker's --step-list replies (protocol 8) of the files
// in data/cad_step, recorded in cad8_step_list_replies.json.
const test=require('node:test'),assert=require('node:assert/strict');
const R=require('./cad8_step_list_replies.json').replies;
const base='../../packages/simcase/src/simcase/studio/static/';
let D;
test.before(async()=>{D=await import(base+'workspace-cad-import-diagnostics.mjs');});
const kinds=row=>row.notes.map(n=>`${n.kind}:${n.severity}`);

test('a clean box and an assembly placed twice have no notes',()=>{
 const box=D.diagnoseReply(R.box_mm);
 assert.equal(box.rows.length,1);
 assert.deepEqual({status:box.rows[0].status,shells:box.rows[0].shells,edges:box.rows[0].edges,vertices:box.rows[0].vertices,surfaces:box.rows[0].surfaces,notes:box.rows[0].notes},
  {status:'ok',shells:1,edges:12,vertices:8,surfaces:{plane:6},notes:[]});
 const pair=D.diagnoseReply(R.assembly_pair);
 assert.deepEqual(pair.rows.map(r=>[r.key,r.status]),[['168@0.0','ok'],['168@0.1','ok']]);
 assert.deepEqual(D.summaryWords(D.diagnosisSummary(pair)),{en:'2 solids · 2 can be imported',ko:'솔리드 2개 · 가져올 수 있음 2개'});
});

test('a vertex off its curves needs repair, and its measure is uncertain',()=>{
 const d=D.diagnoseReply(R.box_vertex_off);
 assert.equal(d.rows[0].status,'uncertain');
 assert.deepEqual(kinds(d.rows[0]),['needs_repair:repair','measure_unreliable:check','not_judged:check']);
 assert.deepEqual([d.rows[0].volume_mm3,d.rows[0].area_mm2],[null,null]);
 assert.equal(d.rows[0].notes[0].values.failed,3);
 assert.match(d.rows[0].notes[0].ko,/0\.001 mm/);
});

test('an open shell blocks the import and has no volume',()=>{
 const d=D.diagnoseReply(R.box_missing_face);
 const row=d.rows[0];
 assert.deepEqual({status:row.status,severity:row.severity,volume:row.volume_mm3,pickable:row.pickable,faces:row.faces,sheet:row.sheet},
  {status:'open',severity:'blocks',volume:null,pickable:false,faces:5,sheet:false});
 assert.deepEqual(kinds(row),['open_shell:blocks']);
 assert.deepEqual(D.summaryWords(D.diagnosisSummary(d)).en,'1 solid · 0 can be imported · 1 open (0 single faces)');
});

test('seams and bands are information on the solid they name',()=>{
 const d=D.diagnoseReply(R.grooved_two_bands);
 assert.deepEqual(kinds(d.rows[0]),['bands_split:info','seams_added:info']);
 assert.deepEqual(d.rows[0].notes.map(n=>n.values),[{faces:1},{edges:3}]);
 assert.deepEqual(d.file,[]);
});

test('a stated area that an open sheet accounts for is explained, and faces on one surface with a neighbour are counted',()=>{
 const d=D.diagnoseReply(R.nist_ctc_05_asme1_rd);
 const [sheet,solid]=d.rows;
 assert.deepEqual([sheet.item,sheet.sheet,sheet.status,solid.item,solid.status],[6535,true,'open',6534,'ok']);
 const stated=d.parts.NIST_CTC_05_ASME1_RD[0];
 assert.equal(stated.kind,'stated_area');
 assert.equal(stated.severity,'info','explained by the sheet');
 assert.deepEqual(stated.explained,{sheets:['6535@0'],area_mm2:1612.9});
 assert.match(stated.en,/open sheet #6535 \(1612\.9 mm²\)/);
 assert.equal(solid.mergeable,47);
 assert.deepEqual(D.diagnosisSummary(d),{solids:2,importable:1,open:1,repair:0,uncertain:0,acceptable:0,sheets:1,surface_models:0,open_solids:0,mergeable:47});
 assert.equal(D.summaryWords(D.diagnosisSummary(d)).ko,'솔리드 2개 · 가져올 수 있음 1개 · 열림 1개(면 하나짜리 1개) · 이웃과 같은 곡면 위의 면 47개');
});

test('an unknown warning keeps the reader text, marked verbatim',()=>{
 const w=D.warningNote('solid #9: something new');
 assert.deepEqual(w,{solid:null,part:null,note:{kind:'reader',severity:'info',text:'solid #9: something new',en:'solid #9: something new',ko:'solid #9: something new',verbatim:true}});
 const d=D.diagnoseReply({...R.box_mm,warnings:['the file is odd']});
 assert.deepEqual(d.file.map(n=>n.kind),['reader']);
});

test('surface kinds and status words for the solid list',()=>{
 assert.deepEqual(D.surfacesText({surfaces:{plane:4,cylinder:3}}),{en:'4 planes, 3 cylinders',ko:'평면 4, 원기둥 3'});
 assert.deepEqual(D.surfacesText({surfaces:{plane:1}}),{en:'1 plane',ko:'평면 1'});
 assert.equal(D.surfacesText({surfaces:{}}),null);
 const rows=D.diagnoseReply(R.nist_ctc_05_asme1_rd).rows;
 assert.deepEqual(rows.map(r=>D.STATUS_WORDS[r.status]),[['✕','Open shell','열린 셸'],['✓','Ready','가져올 수 있음']]);
 assert.deepEqual(Object.keys(D.SEVERITY_WORDS),[...D.SEVERITIES]);
});

test('a coded warning (the stage 8 contract) is attached to its solid and shown as the reader wrote it',()=>{
 const d=D.diagnoseReply({...R.box_mm,warnings:[{code:'future_code',solid:168,message:'something the reader found'}]});
 assert.deepEqual(d.rows[0].notes.map(n=>[n.kind,n.code,n.en,n.verbatim]),[['reader','future_code','something the reader found',true]]);
 assert.deepEqual(d.file,[]);
});

test('coded warnings in the worker\'s planned shape: worded kinds, the rest as the reader wrote them',()=>{
 const d=D.diagnoseReply({...R.nist_ctc_05_asme1_rd,warnings:[
  {code:'open_body',item:6535,part:'NIST_CTC_05_ASME1_RD',paths:[[0]],values:{},message:'imported as an open body (the shell is not closed)'},
  {code:'face_left_out',item:6534,part:'NIST_CTC_05_ASME1_RD',paths:[[0]],values:{faces:2},message:'2 faces left out'},
  {code:'needs_repair',item:6534,values:{},message:'SMLib check: 3 failed tests'},
  {code:'faces_not_shown',item:6534,values:{faces:4},message:'4 faces not shown'},
  {code:'file',part:'NIST_CTC_05_ASME1_RD',values:{},message:'the file states its surface area as 862855.816539 mm²; it imported as 861242.913902 mm² (0.187% off)'}]});
 const [sheet,solid]=d.rows;
 assert.deepEqual(sheet.notes.map(n=>[n.kind,n.severity,n.code??null]),[['open_shell','blocks','open_body'],['sheet','info',null]]);
 assert.deepEqual(solid.notes.map(n=>[n.kind,n.severity,n.code??null]),
  [['needs_repair','repair','needs_repair'],['face_left_out','check','face_left_out'],['measure_unreliable','check',null],['not_judged','check',null],['faces_not_shown','info','faces_not_shown'],['mergeable','info',null]]);
 assert.equal(solid.notes.find(n=>n.kind==='face_left_out').ko,'파일의 면 2개를 읽지 못해 뺐습니다.');
 assert.equal(solid.status,'uncertain');
 // a part's file warning is worded by its code and keeps the kernel's detail beside it: its figures are only in the text
 assert.deepEqual(d.parts.NIST_CTC_05_ASME1_RD.map(n=>[n.kind,n.severity,n.verbatim]),[['file','check',undefined]]);
 assert.match(d.parts.NIST_CTC_05_ASME1_RD[0].text,/862855\.816539 mm²/);
});
