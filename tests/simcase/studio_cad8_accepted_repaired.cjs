// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A body accepted at its import and then repaired (cad_document_v16.md section 4.9, "Accepted, then repaired"): it keeps
// `accepted`, so its records list it, but it was not used as read. The warning says the repair worked on the body as read;
// a body no repair follows is worded as before, and a run of both names the repaired one.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const GAP={class:'SmBrep',number:0,label:'Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol',count:2};
const imp=(id,body)=>({op:'import',id,file:'file1',body,item:1,occurrence:[0],accept:'kernel_check'});

test('the bodies a repair follows after their accepted import, in a part and in an assembly',async()=>{
 const A=await import(base+'workspace-cad-accept.mjs');
 const part={commands:[imp('import2','body3'),imp('import4','body5'),{op:'repair',id:'repair6',body:'body3',gap_mm:0.002}]};
 assert.deepEqual([...A.repairedAccepted(part)],['body3']);
 // a repair before the import, or of another body, does not count
 assert.deepEqual([...A.repairedAccepted({commands:[{op:'repair',id:'repair1',body:'body3',gap_mm:0.002},imp('import2','body3')]})],[]);
 const assembly={kind:'assembly',parts:[{id:'partdef1',commands:part.commands}],instances:[{id:'inst1',part:'partdef1'},{id:'inst2',part:'partdef1'}]};
 assert.deepEqual([...A.repairedAccepted(assembly)],['inst1:body3','inst2:body3']);
 assert.deepEqual([...A.repairedAccepted(null)],[]);
});

test('the warning: repaired after the import, used as read as before, or both named apart',async()=>{
 const A=await import(base+'workspace-cad-accept.mjs');
 const doc={commands:[imp('import2','body3'),imp('import4','body5'),{op:'repair',id:'repair6',body:'body3',gap_mm:0.002}]};
 const repaired=A.acceptedWarning({document:doc,accepted_bodies:[{body:'body3',tests:[GAP]}]});
 assert.match(repaired.en,/^Imported despite the kernel's strict check, then repaired: the repair worked on this body as read\. body3: /);
 assert.doesNotMatch(repaired.en,/used as read/);
 assert.match(repaired.ko,/^커널의 엄격한 검사를 통과하지 못했지만 가져온 뒤 수리했습니다: 수리는 이 바디를 읽은 그대로에서 시작했습니다\./);
 const asRead=A.acceptedWarning({document:doc,accepted_bodies:[{body:'body5',tests:[GAP]}]});
 assert.match(asRead.en,/^Imported despite the kernel's strict check: this body was used as read\. body5: /);
 const both=A.acceptedWarning({document:doc,accepted_bodies:[{body:'body3',tests:[GAP]},{body:'body5',tests:[GAP]}]});
 assert.match(both.en,/^Imported despite the kernel's strict check: these bodies were used as read, or repaired after the import where said\. body3 \(then repaired\): .*\. body5: /);
 // a record without its document is worded as before
 assert.match(A.acceptedWarning({accepted_bodies:[{body:'body3',tests:[GAP]}]}).en,/this body was used as read/);
});

test('the result view takes the repaired bodies from the records it draws',async()=>{
 const V=await import(base+'workspace-cad-result-view.mjs');
 const doc={commands:[imp('import2','body3'),{op:'repair',id:'repair6',body:'body3',gap_mm:0.002}]};
 const [w]=V.resultWarnings([{document:doc,accepted_bodies:[{body:'body3',tests:[GAP]}]}]);
 assert.equal(w.kind,'accepted');
 assert.match(w.en,/, then repaired: the repair worked on this body as read\./);
});
