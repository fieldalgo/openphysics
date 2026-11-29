// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D fixes Q1–Q12 (agent round 3D-5), pure helpers and the page's own statements. The browser
// checks of the same items are tools/studio_browser/model3d_q_browser.mjs.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const read=name=>fs.readFileSync(path.join(STATIC_DIR,name),'utf8');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card1=()=>JSON.parse(read('model3d-layer-stack-3d.json'));
const record=doc=>({result:'thermal-steady3d-run-v1',run:'r'+Math.random(),document:doc});

test('Q1: the dock heading states the last run, and says nothing is computed only before any run',()=>{
 const doc=card1();
 assert.equal(M.model3dSequenceHeading(doc,[]),'Nothing is computed until you press Run');
 assert.equal(M.model3dSequenceHeading(doc,[record(doc)]),'Run 1 · solved from the current model');
 const changed=card1();changed.geometry.parameters.t_ox={value:'5 um'};
 assert.equal(M.model3dSequenceHeading(changed,[record(doc)]),'Run 1 · the model changed since; press Run to update');
 assert.equal(M.model3dSequenceHeading(changed,[record(doc),record(changed)]),'Run 2 · solved from the current model');
 assert.equal(M.model3dSequenceHeading(doc,[record(doc),record(changed)]),'Run 1 · solved from the current model');
 // the page asks the 3D view for its heading while the 3D model is shown
 assert.ok(read('workspace-app.mjs').includes(" const text=m3View.active()?m3View.sequenceHeading():applicationChosen()&&isOptical()?"));
 assert.ok(read('workspace-model3d-view.mjs').includes("sequenceHeading:()=>model3dSequenceHeading(doc,heat.records),"));
});
