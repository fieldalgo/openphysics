// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The third customer walk's import words: a solid the kernel's check fails may not import (it is not counted as one that
// can), its refused import names the file and, for IGES, the way to STEP; a reader note with the same words is told once.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K,D,I;
test.before(async()=>{
 globalThis.document??={createElement:()=>({append(){},setAttribute(){},dataset:{}})};
 K=await import(root+'workspace-cad-ko.mjs');D=await import(root+'workspace-cad-import-diagnostics.mjs');I=await import(root+'workspace-cad-import.mjs');
});
const refused={code:'CAD_IMPORT',path:'/commands/0',params:{reason:'invalid',checks:['smlib'],message:'SMLib check: 1 failed tests'}};
const docOf=name=>({version:16,files:[{id:'file1',name}],commands:[{op:'import',id:'import2',file:'file1',body:'body3'}]});

test('a refused import of an IGES file names the file and sends the part to STEP, without the feature or the checker',()=>{
 const t=K.cadRefusal(refused,docOf('nist_ctc_05_asme1_rd.cadmpeg-writer.igs'));
 assert.equal(t.en,'The solid in nist_ctc_05_asme1_rd.cadmpeg-writer.igs cannot be imported: it fails the CAD kernel\'s check, and the import\'s own repair (closing gaps up to 0.001 mm) does not fix it. Save the part as STEP from its CAD program and import that: a STEP file usually says more about how the faces join. The last valid model is kept.');
 assert.match(t.ko,/^nist_ctc_05_asme1_rd\.cadmpeg-writer\.igs의 솔리드를 가져올 수 없습니다\. .*STEP으로 저장해 그 파일을 가져오세요/);
 assert.ok(!/import2|smlib|SMLib/.test(t.en+t.ko));
});

test('a STEP file is sent back to its CAD program; with no file known, the words name none',()=>{
 assert.match(K.cadRefusal(refused,docOf('part.step')).en,/^The solid in part\.step cannot be imported: .*Export it again from its CAD program, for example as a single solid\. The last valid model is kept\.$/);
 assert.match(K.cadRefusal(refused,null).en,/^The solid cannot be imported: /);
});

test('a solid the kernel\'s check fails may not import, and is not counted as one that can',()=>{
 const s={solids:2,importable:1,open:0,repair:0,uncertain:1,acceptable:0,sheets:0,surface_models:0,open_solids:0,mergeable:0};
 assert.deepEqual(D.summaryWords(s),{en:'2 solids · 1 can be imported · 1 may not import (it needs a repair not yet tried)',ko:'솔리드 2개 · 가져올 수 있음 1개 · 가져오지 못할 수 있음 1개(아직 해 보지 않은 수리가 필요함)'});
 assert.deepEqual(D.STATUS_WORDS.uncertain,['⚠','May not import: it needs a repair that has not been tried','가져오지 못할 수 있음: 아직 해 보지 않은 수리가 필요함']);
 const rows=[{pickable:true,status:'uncertain'},{pickable:true,status:'ok'}];
 assert.equal(D.diagnosisSummary({rows}).importable,1);
});

test('notes with the same words are told once, their counts added and their reader texts kept',()=>{
 const n=t=>({severity:'info',kind:'repaired',en:'E',ko:'K',text:t});
 assert.deepEqual(I.mergedNotes([n('a'),n('b'),{severity:'info',kind:'x',en:'F',ko:'G'},{...n('c'),times:2}]),
  [{severity:'info',kind:'repaired',en:'E',ko:'K',text:'a\nb\nc',times:4},{severity:'info',kind:'x',en:'F',ko:'G'}]);
 // a verbatim note is never merged
 const v={severity:'info',kind:'v',en:'reader',verbatim:true};
 assert.equal(I.mergedNotes([v,v]).length,2);
});
