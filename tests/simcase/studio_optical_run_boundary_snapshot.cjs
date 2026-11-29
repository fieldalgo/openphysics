// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// An optical run's job record took its open boundary and PML check from the page after awaiting
// /api/validate and /api/run, while the document had been made before them: toggling Open/Closed
// (or the PML check) during "Validating optical input…" gave a record that did not describe the
// solve. This runs the page's own statements (workspace-app.mjs, the optical run) with a stubbed
// fetch that toggles the page between the awaits. Plain text extraction only.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const app=fs.readFileSync(path.join(__dirname,STATIC,'workspace-app.mjs'),'utf8');
const ALL={left:'open',right:'open',bottom:'open',top:'open'};
const STRIP={name:'Core',type:'rect',material:'Silicon',x:-250,y:0,w:500,h:220};

// the declarations made with doc (openRecord, then doc, on the line of the run's operation), and
// the statements from the first await to the job record
function runStatements(){
 const at=app.indexOf('doc=opticalDocument()');assert.ok(at>0);
 const operation=app.lastIndexOf('const operation=++jobOperation;',at),open=app.indexOf('const openRecord=',operation);
 const declarations=(operation>0&&open>operation&&open<at?app.slice(open+6,app.indexOf(';',open))+',':'')+app.slice(at,app.indexOf(';',at));
 const from=app.indexOf('const em=doc.physics.em1',at),record=app.indexOf('const record=validatePending(',from);
 assert.ok(from>at&&record>from);
 return {declarations,body:app.slice(from,app.indexOf('\n',record))};
}

test('a run keeps the open boundary its document was made with, whatever is toggled while it validates',async()=>{
 const R=await import(STATIC+'workspace-open-run.mjs'),{solverApi}=await import(STATIC+'workspace-api.mjs');
 const {declarations,body}=runStatements();
 for(const toggle of [
  page=>{page.state.openBoundary=null;},                                   // Open → Closed
  page=>{page.state.openBoundary.edges.left='closed';},                    // one edge, in place
  page=>{page.ui.pmlCheck=false;},                                          // the PML check off
 ]){
  const page={state:{shapes:[STRIP],openBoundary:R.openChoice()},ui:{pmlCheck:true}};
  page.state.openBoundary.edges={...ALL};
  const doc={physics:{em1:{pml:{},mode_count:6}}};
  let calls=0;
  const fetchStub=async url=>{calls++;if(calls===1)toggle(page);return {ok:true,json:async()=>url.startsWith('/api/validate')?{ok:true}:{job:'0123abcd'}};};
  const names=['state','ui','opticalDocument','openRunRecord','builderBoundary','solverApi','serverInstance','serverVersion','capture','CLOSED_TARGET_QUERY','validatePending','withoutStudy','$','jobPhase'];
  const run=new Function(...names,`return (async()=>{const ${declarations};${body}\nreturn record;})();`);
  const record=await run(page.state,page.ui,()=>doc,R.openRunRecord,R.builderBoundary,(p,b)=>solverApi(p,b,fetchStub),'f'.repeat(32),'1.0',{input:{},revision:0},'closed_target',r=>r,x=>x,()=>({}),'validating');
  assert.equal(calls,2);
  assert.deepEqual(record.openBoundary,{edges:ALL,target:R.builderBoundary({edges:ALL},[STRIP]).target},String(toggle));
  assert.equal(record.pmlCheck,true,String(toggle));
 }
});

test('a closed run records no open boundary even when one is chosen while it validates',async()=>{
 const R=await import(STATIC+'workspace-open-run.mjs');
 assert.deepEqual(R.openRunRecord(null,[STRIP],true),{});
 const ob=R.openChoice();ob.edges={...ALL};
 const rec=R.openRunRecord(ob,[STRIP],false);assert.equal('pmlCheck' in rec,false);
 ob.edges.left='closed';assert.equal(rec.openBoundary.edges.left,'open');
});
