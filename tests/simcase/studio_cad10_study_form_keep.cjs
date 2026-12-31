// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A study form's entries not yet applied when the panel is drawn again: put back while the study is as it was, taken
// as applied after the form's own Apply changed it, and dropped (with words) when something else changed it.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let T;
test.before(async()=>{T=await import(root+'workspace-cad-studies.mjs');});

test('the fate of entries not yet applied',()=>{
 const study={id:'s',name:'S',kind:'structural'};
 const saved={base:JSON.stringify(study),controls:[['cad-study-name','T',false]]};
 assert.equal(T.draftFate(undefined,study),'none');
 assert.equal(T.draftFate(saved,null),'none','the study was deleted');
 assert.equal(T.draftFate(saved,structuredClone(study)),'restore','a mesh made, a material edited, a run finished');
 assert.equal(T.draftFate(saved,{...study,bodies:['body3']}),'dropped','an undo or another edit changed the study');
 assert.equal(T.draftFate({...saved,applied:JSON.stringify({...study,name:'T'})},{...study,name:'T'}),'applied','the form\'s own Apply');
 assert.equal(T.draftFate({...saved,applied:JSON.stringify({...study,name:'T'})},study),'restore','an Apply refused leaves the study and the entries');
});

test('entries marked by an Apply count as applied only against the study that Apply made',()=>{
 const study={id:'s',name:'S',kind:'structural'},made={...study,kind:'thermo_structural',reference_kelvin:293.15};
 const saved={base:JSON.stringify(study),controls:[['cad-study-kind','thermo_structural',false]],applied:JSON.stringify(made)};
 assert.equal(T.draftFate(saved,structuredClone(made)),'applied','the study the Apply made, drawn after it is recorded');
 assert.equal(T.draftFate(saved,structuredClone(study)),'restore','drawn before it is recorded, or after it was refused');
 assert.equal(T.draftFate(saved,{...study,name:'Other'}),'dropped','another edit or an undo made a study the Apply did not');
 const src=require('node:fs').readFileSync(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/workspace-cad-studies.mjs'),'utf8');
 assert.ok(!src.includes("form.addEventListener('submit'"),'the mark is set where the edit is made, not in a listener that runs after the panel may be drawn again');
});
