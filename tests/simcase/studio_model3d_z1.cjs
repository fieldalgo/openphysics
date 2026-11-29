// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Z1 across tabs (workspace-model3d.mjs, the pure part; the browser part is
// tools/studio_browser/model3d_z1_browser.mjs): the server keeps the newest 10 done runs, so a run another
// tab pushed out answers 404 "no such 3D heat run". Pre-registered: a 404 in those words for record i's run
// id marks record i not live (it offers Recompute, with "Run N is no longer on the server (the server keeps
// the newest 10 runs); recompute it to cut, probe or export."); any other error, another id or another
// record changes nothing.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});

test('Z1 across tabs: a 404 for a record\'s run id marks that record not live, in the agreed words',()=>{
 assert.equal(M.RUN_GONE,'no such 3D heat run');
 assert.equal(M.runGoneText(1),'Run 1 is no longer on the server (the server keeps the newest 10 runs); recompute it to cut, probe or export.');
 const live=['h3d-a','h3d-b',null];
 const r=M.afterRunAnswer(live,0,'h3d-a',new Error(M.RUN_GONE));
 assert.deepEqual(r,{live:[null,'h3d-b',null],gone:true});
 assert.deepEqual(live,['h3d-a','h3d-b',null],'the earlier array is not changed');
 for(const [i,id,e] of [[0,'h3d-a',new Error('cut z = 9 mm is outside the mesh (0 to 2.5 mm)')],[0,'h3d-a',null],
   [0,'h3d-b',new Error(M.RUN_GONE)],[1,'h3d-a',new Error(M.RUN_GONE)],[2,null,new Error(M.RUN_GONE)]]){
  const same=M.afterRunAnswer(live,i,id,e);
  assert.equal(same.gone,false);assert.equal(same.live,live);
 }
});
