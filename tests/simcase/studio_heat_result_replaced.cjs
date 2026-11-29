// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A heat result survived File › Open, Open project and browser recovery: heatRun was cleared only
// by clearWorkspace, not by applyProject, through which every file, project and recovery open puts
// its inputs (completeLoad). Its Restore run inputs then wrote the previous plate into the new
// model. applyProject now lets it go, as the Joule view's reset does. Plain text extraction only.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const app=fs.readFileSync(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/workspace-app.mjs'),'utf8');
const body=name=>{const at=app.indexOf('\nfunction '+name+'(');assert.ok(at>=0,name);return app.slice(at,app.indexOf('\n}\n',at));};

test('every replacement of the inputs lets the heat result go',()=>{
 const apply=body('applyProject');
 assert.ok(apply.includes('jouleView.reset();'));
 assert.ok(apply.includes('heatRun=null;heatProbe=null;'),'applyProject keeps the heat result');
 // the opens that replace the inputs go through applyProject (a session, inputs file or recovery)
 // or clearWorkspace (a project without a workspace model), which already let it go
 const load=body('completeLoad');assert.equal(load.split('applyProject(').length-1,2);
 assert.ok(body('clearWorkspace').includes('applyProject(DEFAULT_INPUTS'));
});
