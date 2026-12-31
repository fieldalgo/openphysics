// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// One condition lists at most 128 faces (the reader's limit). The walk of batch 13 selected the 143 other faces of a
// part for its convection and was told "an unknown, missing or wrongly typed entry"; Apply now says it in words before
// the document is touched: in parts for a condition given per area, fewer faces for a force (a total).
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let M,S;
test.before(async()=>{M=await import(root+'workspace-cad-materials.mjs');S=await import(root+'workspace-cad-schema.mjs');});

test('128 faces or fewer: nothing to say',()=>{
 assert.equal(M.CAD_CONDITION_FACES,128);
 for(const n of [1,127,128])assert.equal(M.conditionFacesText('convection',n),null);
});

test('more faces of a condition given per area: apply it in parts with the same values',()=>{
 const t=M.conditionFacesText('convection',143);
 assert.equal(t.en,'A condition takes at most 128 faces; 143 are selected. Apply it in 2 parts: select up to 128 of these faces, apply, then select the rest and apply again with the same values. Nothing was changed.');
 assert.equal(t.ko,'조건 하나에는 면이 128개까지 들어갑니다. 지금 143개를 골랐습니다. 2번에 나눠 적용하세요: 이 면 중 128개까지 골라 적용한 뒤, 나머지를 골라 같은 값으로 다시 적용하세요. 아무것도 바꾸지 않았습니다.');
 for(const k of ['fixed_temperature','heat_flux','pressure','fixed','displacement','symmetry','potential'])assert.match(M.conditionFacesText(k,300).en,/Apply it in 3 parts/);
});

test('more faces for a force: splitting would apply the whole force twice, so fewer faces',()=>{
 const t=M.conditionFacesText('force',143);
 assert.match(t.en,/^A condition takes at most 128 faces; 143 are selected\. A force is the total over its faces, so splitting it into two conditions would apply the whole force twice: select at most 128 faces for this force\. Nothing was changed\.$/);
 assert.ok(!/parts/.test(t.en));
});

test('the reader keeps its limit at the same number, and the form says it before applying',()=>{
 const faces=Array.from({length:129},(_,i)=>`body3/import2/face/${i+1}`);
 const doc=JSON.parse(fs.readFileSync(path.join(__dirname,'cad10_hanging_bar.json'),'utf8'),current);
 doc.conditions[0].faces=faces;
 assert.throws(()=>S.validateCadDocument(doc),e=>e.code==='CAD_SCHEMA'&&/\/conditions\/0\/faces/.test(e.path??''));
 doc.conditions[0].faces=faces.slice(0,128);
 assert.doesNotThrow(()=>S.validateCadDocument(doc));
 const src=fs.readFileSync(path.join(__dirname,root,'workspace-cad-materials.mjs'),'utf8');
 const at=src.indexOf('const over=conditionFacesText(kind.value,chosen.length);if(over)return cadText(note,over);');
 assert.ok(at>0&&at<src.indexOf('const k=kind.value,plan=applyPlan(doc,reply,chosen,k);'),'said before the plan and the operation');
});
