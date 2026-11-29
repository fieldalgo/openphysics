// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Export this run said the file held the run's fields when the run kept its values only (its
// fields let go); the file holds none. The notice is worded from !!solverRun.field.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const app=fs.readFileSync(path.join(__dirname,STATIC,'workspace-app.mjs'),'utf8');

test('a run without fields is exported with words that say so',async()=>{
 const X=await import(STATIC+'workspace-retention.mjs');
 const text=X.exportValuesOnlyText('studio-run-0000000d.json');
 assert.equal(text,"Run file studio-run-0000000d.json sent to the browser's downloads, with the run's inputs and values; it holds no fields (this run keeps its values only). Add runs from file adds it to a session. The current design is unchanged.");
 assert.equal(text.includes('inputs and fields'),false);
 assert.equal(X.isCompactField(null)??false,false);
 // the page words the notice from whether the run has a field
 const at=app.indexOf("exportRun.id='export-run'");assert.ok(at>0);
 const words=app.slice(app.indexOf('const words=',at),app.indexOf('\n',app.indexOf('const words=',at)));
 assert.ok(words.startsWith('const words=!solverRun.field?exportValuesOnlyText(name):`Run file ${name}'),words.slice(0,80));
});
