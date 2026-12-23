// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The feature tree's lines on the Korean page: each feature's summary in Korean, with ids, references, file names and
// numbers kept as featureText writes them. Walking the customer's path, the Korean page showed "from", "repair …
// gaps up to" and "defeature … fillets r ≤ … chamfers ≤" in English.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let T;
test.before(async()=>{T=await import(base+'workspace-cad-tree.mjs');});
const doc={unit:'mm',files:[{id:'file1',name:'nist_ftc_11_asme1_ap242-e2.stp'}]};

test('the version 16 features read in Korean, as the walk saw them in English',()=>{
 const ko=c=>T.featureTextKo(doc,c);
 assert.equal(ko({op:'import',id:'import2',file:'file1',body:'body3',item:1299,occurrence:[0],name:'Revolve (2)'}),'import2 · body3 “Revolve (2)” · nist_ftc_11_asme1_ap242-e2.stp에서 · #1299 [0]');
 assert.equal(ko({op:'repair',id:'repair4',body:'body3',gap_mm:0.00188}),'repair4 · 수리 body3 · 틈 0.00188 mm까지');
 assert.equal(ko({op:'defeature',id:'defeature4',body:'body3',fillets_mm:1,chamfers_mm:1}),'defeature4 · 작은 형상 지우기 body3 · 필렛 r ≤ 1 mm · 모따기 ≤ 1 mm');
 assert.equal(ko({op:'enclosure',id:'enclosure5',body:'body6',shape:'box',around:'all',margin:5}),'enclosure5 · 새 body6 · 상자, 모든 바디 둘레');
 assert.equal(ko({op:'cavity',id:'cavity7',body:'body8',from:'body3',void:0}),'cavity7 · 새 body8 · body3의 빈 공간 1');
});

test('every feature kind has a Korean line with no English word of the summary left, and English is unchanged',()=>{
 const cmds=[{op:'extrude',id:'extrude2',body:'body3',operation:'new',depth:6,flip:true},{op:'revolve',id:'revolve2',body:'body3',operation:'join',angle:90,axis:'line1'},
  {op:'hole',id:'hole5',body:'body3',diameter:4,depth:'through'},{op:'boolean',id:'boolean6',body:'body3',operation:'cut',tools:['body5']},
  {op:'fillet',id:'fillet7',body:'body3',radius:1,edges:['e1','e2']},{op:'chamfer',id:'chamfer8',body:'body3',distance:0.5,edges:['e1']},
  {op:'offset_faces',id:'offset9',body:'body3',faces:['f1'],distance:2},{op:'delete_faces',id:'delete10',body:'body3',faces:['f1','f2']},
  {op:'shell',id:'shell11',body:'body3',thickness:1,open:['f1']},{op:'pattern',id:'pattern12',kind:'linear',features:['hole5'],count:3,direction:{plane:'XY',axis:'x'},spacing:10},
  {op:'pattern',id:'pattern13',kind:'circular',features:['hole5'],count:6,axis:{plane:'XY',axis:'normal'},angle:360},{op:'pattern',id:'pattern14',kind:'mirror',features:['hole5'],plane:'YZ'},
  {op:'sweep',id:'sweep15',body:'body16',operation:'new',sketch:'sketch14',path:{hand:'right',pitch:2,turns:5}},{op:'loft',id:'loft17',body:'body18',operation:'new',sections:[{sketch:'s1'},{sketch:'s2'},{sketch:'s3'}]},
  {op:'draft',id:'draft19',body:'body3',faces:['f1'],angle:3,neutral:'XY',flip:true}];
 const english=/\b(new|join|cut|depth|flipped|about|through|with|round|bevel|edges?|faces?|by|delete|shell|wall|open|mirror|along|turns?|pitch|ruled|smooth|draft|from|pull|reversed|helix)\b/;
 for(const c of cmds){
  const en=T.featureText(doc,c),ko=T.featureTextKo(doc,c);
  assert.ok(ko.startsWith(c.id),ko);
  assert.doesNotMatch(ko,english,`${c.op}: ${ko}`);
  assert.notEqual(ko,en);
 }
 assert.equal(T.featureText(doc,{op:'repair',id:'repair4',body:'body3',gap_mm:0.00188}),'repair4 · repair body3 · gaps up to 0.00188 mm','English as before');
});
