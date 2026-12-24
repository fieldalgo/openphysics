// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The clean-up's survey and preview agree (the walk of batch 13): on NIST STC-07 the survey said two fillets would be
// removed, and the preview 39 s later found that the CAD kernel cannot remove them, so nothing was applied. Once a
// preview has found that, the survey marks those groups and does not count them; a preview with nothing to apply offers
// Close instead of a disabled Apply and Cancel.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-cad-prep.mjs');});
const row=(group,faces,removed)=>({group,kind:'fillet',faces,removed,kept:false,keepable:true,words:{en:`fillet ${group+1}`,ko:`필렛 ${group+1}`}});

test('a group the kernel cannot remove is marked and not counted as removed',()=>{
 const rows=[row(0,['body3/import2/f1','body3/import2/f2'],true),row(1,['body3/import2/f3'],true),row(2,['body3/import2/f4'],false)];
 const marked=P.cannotRemove(rows,new Set(['body3/import2/f2']));
 assert.deepEqual(marked.map(r=>[r.removed,!!r.cannot]),[[false,true],[true,false],[false,false]]);
 // no set, or an empty one: the rows as they were
 assert.equal(P.cannotRemove(rows,null),rows);assert.equal(P.cannotRemove(rows,new Set()),rows);
 // a group the sizes leave is not marked even if the kernel named it
 assert.equal(P.cannotRemove(rows,new Set(['body3/import2/f4']))[2].cannot,undefined);
 // the face references the kernel names come from its refusal's failed groups
 const f=P.failedGroups({failed:[{group:4,kind:'fillet',size_mm:0.43,faces:['body3/import2/f1','?3']}],complete:true});
 assert.deepEqual(f.refs,['body3/import2/f1']);
});

test('the survey and the preview bar are wired to it',()=>{
 const prep=fs.readFileSync(path.join(__dirname,root,'workspace-cad-prep.mjs'),'utf8');
 assert.ok(prep.includes('const rows=cannotRemove(surveyRows(found,{holes_mm:F.holes_mm,fillets_mm:F.fillets_mm,chamfers_mm:F.chamfers_mm},F.keep??[]),state.cannot);'));
 assert.match(prep,/cannot be removed \(the CAD kernel refused it in the preview\)/);
 const panel=fs.readFileSync(path.join(__dirname,root,'workspace-cad-panel.mjs'),'utf8');
 assert.match(panel,/prepState\.cannot=new Set\(\[\.\.\.\(prepState\.cannot\?\?\[\]\),\.\.\.failedGroups\(shown\.refusal\.params\)\.refs\]\);/);
 assert.match(panel,/ok\.hidden=prep\.unchanged===true;/);
 assert.match(panel,/no\.textContent=prep\.unchanged===true\?word\('Close','닫기'\):word\('Cancel','취소'\);/);
});
