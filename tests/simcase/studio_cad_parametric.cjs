// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 3 acceptance corpus (cad_parametric_cases.json). The corpus was registered before any
// stage 3 code existed, so almost every case is registered and reported here as todo: not a pass and
// not a skip. The few wired cases pin behaviour that main already has and stage 3 must keep. They
// apply their steps with the current Studio functions, replay the result in the native worker and
// match faces by area and centroid against the closed-form values of the corpus (checked by
// cad_parametric_oracle.py). Wired cases that need the worker are skipped without
// OPENPHYSICS_CAD_WORKER; a skip is not a pass. The feature list cases (R8-R10b) and the version
// cases (V2, V3, V6) run the document operations of workspace-cad-features.mjs and the reader,
// without the worker.
// The sketch diagnostics cases (G1-G5, V7) replay their fixture in the worker.
const test=require('node:test'),assert=require('node:assert/strict');
const {CORPUS,WORKER,load,begin,step,replay}=require('./lib/cad_parametric_apply.cjs');
test.before(load);

for(const c of CORPUS.cases){
 const name=`${c.id} ${c.title}`;
 if(c.status!=='wired'){test(name,{todo:`registered, not wired: track ${c.blocked_on.join(', ')}`});continue;}
 // a wired case that needs Studio's heat route runs in pytest, from these same steps
 if(c.runner){test(name,{skip:`runs in pytest: ${c.runner.replace(/^pytest:/,'')}`});continue;}
 test(name,c.needs_worker&&!WORKER?{skip:'OPENPHYSICS_CAD_WORKER is not set'}:{},async()=>{
  // every step that changes the document is one entry of a Studio history (for undo_redo_last);
  // a step that drives Studio's asynchronous edit path (R15) is awaited
  let {doc,history}=begin(c);
  for(const s of c.steps)doc=await step(c,doc,s,history);
  if(c.expect?.mesh==='ok')assert.ok(replay(doc,true).ok);
 });
}
