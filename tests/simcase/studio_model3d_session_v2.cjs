// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Session version 2 of the 3D model (T1, session): workspace-model3d-session.mjs and the recovery form
// (workspace-model3d-recovery.mjs).
// Pre-registered (Studio 3D physics draft §5; never loosened):
// - PX3 (PR): every thermal-steady3d-run-v1 fixture (studio_session_fixtures/model3d-run-record.json)
//   is written in a session of version 1, byte for byte as version 1 writes it; a steady-only model
//   is written as version 1.
// - PX4 (PR half): a version 2 session with each new record (and a transient document) reads back with
//   digests equal after Save and Open; version 1 refuses the new record and document in its words.
// model3d-transient-run-record.json is a record written by an older engine (before the residual redefinition),
// kept to show that such a file still opens. It is the /record?frames=2 of card 1 (thermal.transient3d, the
// window 0.1–0.5 ms, times 0, 0.1, 0.2, 0.5, 1 ms) through POST /api/model3d/run, its run id set to h3d-00000000a001.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let S,R,MS;
before(async()=>{
 S=await import(STATIC+'workspace-model3d-session.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');
 MS=await import(STATIC+'workspace-multiphysics-session.mjs');
});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const steadyRecord=()=>JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-run-record.json'),'utf8'));
const transientRecord=()=>JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-transient-run-record.json'),'utf8'));
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const throwsWords=(fn,words)=>assert.throws(fn,{message:words});

test('PX3: every steady record is written in a version 1 session, byte for byte as version 1 writes it',()=>{
 const doc=card(),record=steadyRecord(),view={camera:'iso'};
 for(const [runs,v] of [[[],null],[[record],null],[[record],view]]){
  const text=S.writeModel3dSession(doc,v,runs);
  const out={format:'openphysics-studio-session',version:1,application:'model3d',document:doc};
  if(v!==null)out.view=v;if(runs.length)out.runs=runs;
  assert.equal(text,MS.sessionJson(out));
  assert.equal(JSON.parse(text).version,1);
  assert.equal(S.sessionVersion(doc,runs),1);
 }
 console.log(`PX3: steady session sha256 ${sha(S.writeModel3dSession(doc,null,[record]))}`);
});

test('PX4: a version 2 session with each new record and a transient document reads back with equal digests',()=>{
 const tdoc=transientRecord().document,record=transientRecord(),values=R.valuesOnlyRecord(record);
 for(const [doc,runs] of [[tdoc,[]],[tdoc,[record]],[tdoc,[values]],[card(),[steadyRecord(),record]]]){
  const text=S.writeModel3dSession(doc,null,runs),parsed=JSON.parse(text);
  assert.equal(parsed.version,2);
  const read=S.readModel3dSession(parsed);
  const again=S.writeModel3dSession(read.document,read.view,read.runs);
  assert.equal(sha(again),sha(text));
 }
 console.log(`PX4: v2 session with the transient record sha256 ${sha(S.writeModel3dSession(tdoc,null,[record]))}`);
});

test('PX4: version 1 holds neither the new record nor a transient document; a version above 3 is newer',()=>{
 const v1=(document,runs)=>({format:'openphysics-studio-session',version:1,application:'model3d',document,...(runs?{runs}:{})});
 throwsWords(()=>S.readModel3dSession(v1(card(),[transientRecord()])),'Run 1 of the model3d session is not a thermal-steady3d-run-v1 record.');
 throwsWords(()=>S.readModel3dSession(v1(transientRecord().document)),'A version 1 model3d session holds no thermal.transient3d document.');
 throwsWords(()=>S.readModel3dSession({...v1(card()),version:4}),'This model3d session is version 4, newer than this Studio reads (version 3). Open it in a newer Studio.');
 const bad=transientRecord();bad.surface.frames=[0,4];
 throwsWords(()=>S.readModel3dSession({...v1(card(),[bad]),version:2}),'Run 1 of the model3d session is not a thermal-steady3d-run-v1, thermal-transient3d-run-v1, joule-steady3d-run-v1, mechanics-thermoelastic3d-run-v1, mechanics-elasticity3d-run-v1, mechanics-modes3d-run-v1, mechanics-elasticity3d-hexahedra-run-v1, mechanics-modes3d-hexahedra-run-v1, mechanics-contact3d-run-v1, mechanics-plasticity3d-run-v1, mechanics-hyperelasticity3d-run-v1, mechanics-contact3d-friction-run-v1, mechanics-finite-strain-plasticity3d-run-v1, em-driven3d-run-v1, em-induction-heating3d-run-v1, acoustics-pressure3d-run-v1, acoustics-modes3d-run-v1, em-magnetostatics3d-run-v1, em-eddy-current3d-run-v1, piezoelectric-modes3d-run-v1, piezoelectric-harmonic3d-run-v1, mechanics-topology3d-run-v1, thermal-conjugate3d-run-v1, flow-stokes3d-run-v1, flow-navier-stokes3d-run-v1, em-moving-conductor3d-run-v1, mechanics-explicit-dynamics3d-run-v1, moisture-transient3d-run-v1, mechanics-hygrothermal3d-run-v1, mechanics-prestressed-modes3d-run-v1, mechanics-homogenization3d-run-v1, thermal-homogenization3d-run-v1, thermoelectric-steady3d-run-v1, thermoelectric-transient3d-run-v1 or mechanics-rotating-modes3d-run-v1 record.');
});

test('recovery keeps a transient record values-only, and version 2 takes both forms',()=>{
 const r=transientRecord(),v=R.valuesOnlyRecord(r);
 assert.equal(v.maps,'not kept');assert.deepEqual(v.frames,[]);
 assert.equal(v.counts.surface_nodes,Buffer.from(r.surface.temperature,'base64').length/4/3);
 assert.ok(S.isRecord(v,2)&&S.isRecord(r,2)&&!S.isRecord(r,1));
});

test('PX4r: a transient model with a transient run goes through browser recovery and back as version 2, its record unchanged',()=>{
 const tdoc=transientRecord().document,record=transientRecord();
 const made=R.model3dRecoveryText(tdoc,[record]);
 assert.equal(made.ok,true);assert.deepEqual(made.notKept,[]);
 assert.equal(made.text,S.writeModel3dSession(tdoc,null,[record]));
 assert.equal(JSON.parse(made.text).version,2);
 const read=R.readModel3dRecovery({version:1,savedAt:'2026-12-04T00:00:00.000Z',session:made.text});
 assert.equal(read.review,false);assert.equal(read.message,'');
 assert.equal(read.offer.session.version,2);
 assert.deepEqual(read.offer.session.document,tdoc);
 assert.deepEqual(read.offer.session.runs,[record]);
 // back again: the recovered model writes the same text
 assert.equal(sha(R.model3dRecoveryText(read.offer.session.document,read.offer.session.runs).text),sha(made.text));
 // a reader past its newest session version does not offer the record and says so in the version words
 // (main's reader from before T1 answers a version 2 record the same way, with "(version 1)")
 const newer=JSON.stringify({...JSON.parse(made.text),version:4});
 const old=R.readModel3dRecovery({version:1,savedAt:'2026-12-04T00:00:00.000Z',session:newer});
 assert.equal(old.offer,null);assert.equal(old.review,true);
 assert.match(old.message,/version 4, newer than this Studio reads \(version 3\)/);
 console.log(`PX4r: recovery text sha256 ${sha(made.text)}, ${made.bytes} bytes`);
});
