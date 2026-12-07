// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 2 acceptance corpus (cad_face_tracking_cases.json), wired to the version 1 to 3 code on
// main. Each wired case applies its steps with the current Studio functions, replays the result in the
// native worker and compares faces by geometry with the closed-form values of the corpus (checked by
// cad_face_tracking_oracle.py). Registered cases have not run anywhere and are reported as todo.
// Cases that need the worker are skipped without OPENPHYSICS_CAD_WORKER; a skip is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),{spawnSync}=require('node:child_process');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const CORPUS=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_face_tracking_cases.json'),'utf8'));
const TOL=CORPUS.tolerances,WORKER=process.env.OPENPHYSICS_CAD_WORKER;
let D,T,S,H,V;
test.before(async()=>{
 D=await import(STATIC+'workspace-cad-document.mjs');T=await import(STATIC+'workspace-cad-topology.mjs');
 V=await import(STATIC+'workspace-cad-selection.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');H=await import(STATIC+'workspace-model3d.mjs');
});

function replay(doc,plc=false){
 const job=spawnSync(WORKER,plc?['--plc']:[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}

/** v3 encoding of a behavioural face label: start, end, side:<line>, half:<line>:<0|1>. */
function reference(doc,label){
 const sketch=doc.commands.find(c=>c.op==='sketch'),extrude=doc.commands.find(c=>c.op==='extrude');
 const prefix=extrude&&sketch?[extrude.body,extrude.id,sketch.id].join('/')+'/':'body1/extrude1/sketch1/';
 if(label==='start'||label==='end')return prefix+label;
 const [kind,line,half]=label.split(':');
 if(kind==='side')return prefix+'side/'+line;
 const split=doc.commands.find(c=>c.op==='split_side'&&c.line===line);
 assert.ok(split,`${label}: side ${line} is not split`);
 return prefix+'side/'+split.children[Number(half)];
}

function heatRuns(doc,depths){
 const start=reference(doc,'start'),end=reference(doc,'end');
 return depths.map(L=>({result:'cad-steady-heat-v1',run:'run-'+L,mesh_key:'a'.repeat(64),document:D.editCad(doc,[],L),
  settings:{h_mm:2,conductivity:10},mesh:{nodes:8,tetrahedra:6},maps:'not kept',
  values:{centre_k:310,centre_mm:[10,5,L/2],minimum_k:300,maximum_k:320,balance_w:0,outward_w:{[start]:40/L,[end]:-40/L}}}));
}

const reopen=doc=>S.readModel3dSession(JSON.parse(S.writeModel3dSession(doc))).document;

/** One step: returns the next document; a step marked refused must throw or return null, keeping the document. */
function apply(doc,step,ctx){
 const ref=label=>reference(doc,label);
 if(doc.version===4){const next=applyV4(doc,step,ctx,ref);if(next!==undefined)return next;}
 const pendingIndex=k=>{const i=(doc.pending_temperatures||[]).findIndex(p=>p.kelvin===k);assert.ok(i>=0,`no pending ${k} K`);return i;};
 switch(step.op){
  case 'set_temperature':return D.setCadTemperature(doc,ref(step.face),step.kelvin);
  case 'remove_temperature':return D.setCadTemperature(doc,ref(step.face),null);
  case 'split':case 'merge':return T.partitionSide(doc,ref(step.face));
  case 'split_raw':return T.partitionSide(doc,step.reference);
  case 'reselect':return T.reselectTemperature(doc,pendingIndex(step.kelvin),ref(step.target));
  case 'reselect_raw':return T.reselectTemperature(doc,pendingIndex(step.kelvin),step.reference);
  case 'set_dimension':return D.editCad(doc,[[step.name,step.value]]);
  case 'set_depth':return D.editCad(doc,[],step.value);
  case 'draw_rectangle':return D.drawCadRectangle(doc,step.first,step.opposite);
  case 'extrude':return D.extrudeCad(doc,step.depth);
  case 'save_reopen':{const back=reopen(doc);assert.deepEqual(back,doc);return back;}
  case 'save_reopen_with_runs':{
   const runs=heatRuns(doc,step.depths),file=JSON.parse(S.writeModel3dSession(doc,null,runs)),back=S.readModel3dSession(file);
   assert.equal(file.version,2);assert.deepEqual(back.runs,runs);ctx.runsChecked=true;return back.document;}
  case 'synthetic_history':
   return T.transferTemperatures(doc,doc,step.changes.map(c=>({from:c.from.map(ref),to:c.to.map(ref)})));
  case 'reverse_winding':{
   const next=structuredClone(doc),sketch=next.commands.find(c=>c.op==='sketch');
   sketch.lines.reverse();for(const l of sketch.lines)[l.start,l.end]=[l.end,l.start];return next;}
  case 'rotate_lines':{
   const next=structuredClone(doc),sketch=next.commands.find(c=>c.op==='sketch');
   for(let i=0;i<step.by;i++)sketch.lines.push(sketch.lines.shift());return next;}
  case 'rename_line':{
   // an imported file that already used this ID: rename the line everywhere it is referenced
   const text=JSON.stringify(doc),from=ref('side:'+step.from),to=from.replace(/[^/]+$/,step.to);
   const next=JSON.parse(text.replaceAll(JSON.stringify(from),JSON.stringify(to)));
   const sketch=next.commands.find(c=>c.op==='sketch');
   for(const l of sketch.lines)if(l.id===step.from)l.id=step.to;
   for(const c of sketch.constraints)if(c.line===step.from)c.line=step.to;
   return next;}
  case 'drop_split':return {...doc,commands:doc.commands.filter(c=>!(c.op==='split_side'&&c.line===step.line))};
  case 'check_pending':ctx.checks.push({at:structuredClone(doc),pending:step.pending});return doc;
  case 'check_reused_id':{
   const splits=doc.commands.filter(c=>c.op==='split_side'),pending=doc.pending_temperatures||[];
   // precondition of the adversarial case in the v3 encoding: the stale pending name is now a live face
   assert.ok(pending.some(p=>splits.some(s=>p.face.endsWith('/'+s.children[0]))),'the ID was not reused; case precondition not met');
   return doc;}
  default:throw new Error('unknown corpus op '+step.op);
 }
}

/** Version 4 operations (cad_document_v4.md section 6); undefined hands the step to apply. Every
 * version 4 case keeps a history of the documents its successful steps produced (ctx.history). */
function applyV4(doc,step,ctx,ref){
 const condition=k=>{const c=doc.conditions.find(c=>c.kelvin===k);assert.ok(c,`no condition at ${k} K`);return c;};
 switch(step.op){
  case 'set_temperature':return V.applyTemperature(doc,[ref(step.face)],step.kelvin);
  case 'set_temperature_faces':return V.applyTemperature(doc,step.faces.map(ref),step.kelvin);
  case 'reselect':return V.resolveItem(doc,condition(step.kelvin).id,0,[ref(step.target)]);
  case 'resolve':return V.resolveItem(doc,condition(step.kelvin).id,0,step.targets.map(ref));
  case 'delete_condition':return V.deleteCondition(doc,condition(step.kelvin).id);
  case 'synthetic_history':
   return V.applyChangeRecord(doc,doc,step.changes.map(c=>({from:c.from.map(ref),to:c.to.map(ref)})));
  case 'check_v4':checkV4(doc,step.conditions,step.blocked);return doc;
  case 'undo_redo_check':{
   // the last step is undone to the byte-identical document before it, then redone
   const h=ctx.history,now=JSON.stringify(doc),before=h.items[h.at-1];assert.ok(before,'nothing to undo');
   assert.equal(JSON.stringify(h.undo()),before);assert.equal(JSON.stringify(h.redo()),now);return doc;}
  case 'check_fresh_ids':{
   const split=doc.commands.find(c=>c.op==='split_side'&&c.line===step.line);
   for(const id of split.children)assert.ok(!ctx.seen.has(id),`${id} was already used earlier in the document`);
   return doc;}
 }
 return undefined;
}

/** Every ID and reference part a document's commands and conditions hold. */
function idsOf(doc){
 const ids=new Set();
 (function walk(v){if(Array.isArray(v))v.forEach(walk);else if(v&&typeof v==='object')Object.values(v).forEach(walk);
  else if(typeof v==='string')for(const part of v.split('/'))ids.add(part);})([doc.commands,doc.conditions||[]]);
 return ids;
}

/** Conditions by value with faces and unresolved candidates as corpus labels; blocked is the code. */
function checkV4(doc,expected,blocked){
 const labelsOf=new Map();
 const labels=['start','end',...doc.commands.find(c=>c.op==='sketch').lines.flatMap(l=>{
  const s=doc.commands.find(c=>c.op==='split_side'&&c.line===l.id);return s?['half:'+l.id+':0','half:'+l.id+':1']:['side:'+l.id];})];
 for(const l of labels)labelsOf.set(reference(doc,l),l);
 const label=r=>{assert.ok(labelsOf.has(r),r+' is not a current face');return labelsOf.get(r);};
 const shape=(list,name)=>list.map(c=>({kelvin:c.kelvin,faces:c.faces.map(name).sort(),
  unresolved:c.unresolved.map(u=>({reason:u.reason,candidates:u.candidates.map(name).sort()}))})).sort((a,b)=>a.kelvin-b.kelvin);
 assert.deepEqual(shape(doc.conditions,label),shape(expected,x=>x));
 const why=V.meshBlock(doc);assert.equal(why?.code??null,blocked);
}

function run(start,steps,ctx){
 let doc=structuredClone(start);
 const v4=start.version===4;
 if(v4){ctx.history=new H.Model3dHistory(doc);ctx.seen=new Set();}
 for(const step of steps){
  if(step.refused!==undefined){
   const before=structuredClone(doc),length=ctx.history?.items.length;let result;
   try{result=apply(doc,step,ctx);}catch(e){
    if(typeof step.refused==='string')assert.match(e.message,new RegExp(step.refused,'i'));
    if(step.code)assert.equal(e.code,step.code);
    assert.deepEqual(doc,before,'a refused step changed the document');
    if(v4)assert.equal(ctx.history.items.length,length,'a refused step was recorded');continue;}
   assert.equal(result,null,`${step.op} was not refused`);assert.deepEqual(doc,before);continue;
  }
  const edit=!step.op.startsWith('check')&&step.op!=='undo_redo_check';
  // ctx.seen: every ID of every document before the latest edit, for check_fresh_ids
  if(v4&&edit)for(const id of idsOf(doc))ctx.seen.add(id);
  doc=apply(doc,step,ctx);assert.ok(doc,`${step.op} returned nothing`);
  if(v4&&edit)ctx.history.record(doc);
 }
 return doc;
}

const fixtures={...CORPUS.fixtures};
function fixture(name){
 if(fixtures[name])return structuredClone(fixtures[name]);
 const derived=CORPUS.derived_fixtures[name];assert.ok(derived,'unknown fixture '+name);
 fixtures[name]=run(fixture(derived.from),derived.steps,{checks:[]});return structuredClone(fixtures[name]);
}

const near=(a,b,rel)=>Math.abs(a-b)<=rel*Math.max(1,Math.abs(b));
/** The corpus label of a worker face, found by area and centroid among the case's expected faces. */
function labelOf(face,faces){
 const hits=Object.entries(faces).filter(([,f])=>near(face.area_mm2,f.area_mm2,TOL.area_rel)
  &&f.centroid_mm.every((c,i)=>Math.abs(c-face.centroid_mm[i])<=TOL.centroid_abs_mm));
 assert.equal(hits.length,1,`face ${JSON.stringify(face)} matches ${hits.length} expected faces`);
 return hits[0][0];
}

function geometricState(doc,expect){
 const reply=replay(doc);assert.ok(reply.ok,reply.refused);
 const faces=CORPUS.faces[expect.geometry];assert.ok(faces,'no faces for '+expect.geometry);
 const byRef=new Map(reply.face_table.map(f=>[f.reference,f]));
 const labels=reply.face_table.map(f=>labelOf(f,faces));
 assert.equal(new Set(labels).size,labels.length,'two kernel faces have the same expected face');
 const conditions=Object.fromEntries(reply.face_table.filter(f=>f.kelvin!==null).map(f=>[labelOf(f,faces),f.kelvin]));
 const pending=(doc.pending_temperatures||[]).map(p=>({kelvin:p.kelvin,reason:p.reason,
  candidates:p.candidates.map(r=>{assert.ok(byRef.has(r),'candidate '+r+' is not a face');return labelOf(byRef.get(r),faces);}).sort()}));
 return {reply,faces:reply.face_table.length,volume:reply.measure.volume,conditions,pending};
}

const sortPending=list=>list.map(p=>({...p,candidates:[...p.candidates].sort()}))
 .sort((a,b)=>a.kelvin-b.kelvin||a.reason.localeCompare(b.reason));

function matches(doc,expect){
 const state=geometricState(doc,expect);
 assert.equal(state.faces,expect.face_count);
 assert.ok(near(state.volume,expect.volume_mm3,TOL.volume_rel),`volume ${state.volume}`);
 assert.deepEqual(state.conditions,expect.conditions);
 assert.deepEqual(sortPending(state.pending),sortPending(expect.pending));
 if(expect.mesh){
  const mesh=replay(doc,true);
  if(expect.mesh==='blocked'){assert.equal(mesh.ok,false);assert.match(mesh.refused,/Reselect unresolved/);}
  else assert.ok(mesh.ok,mesh.refused);
 }
 return state;
}

for(const c of CORPUS.cases){
 const name=`${c.id} ${c.title}`;
 if(c.status!=='wired'){test(name,{todo:`registered, not wired: ${c.blocked_on}`});continue;}
 const node=c.expect?.heat_code?{skip:'the Python half of this case runs in test_cad_face_tracking_corpus.py'}
  :c.needs_worker&&!WORKER?{skip:'OPENPHYSICS_CAD_WORKER is not set'}:{};
 test(name,node,()=>{
  const ctx={checks:[]},start=fixture(c.start),expect=c.expect||{};
  if(c.id==='U1'){
   const history=new H.Model3dHistory(start),docs=[start];let doc=start;
   for(const step of c.steps){doc=apply(doc,step,ctx);assert.ok(history.record(doc),`${step.op} recorded nothing`);docs.push(doc);}
   for(let i=docs.length-2;i>=0;i--)assert.equal(JSON.stringify(history.undo()),JSON.stringify(docs[i]));
   assert.equal(history.canUndo,false);
   for(let i=1;i<docs.length;i++)assert.equal(JSON.stringify(history.redo()),JSON.stringify(docs[i]));
   assert.equal(history.canRedo,false);
   assert.ok(docs.at(-1).pending_temperatures?.length,'the history must cover a pending state');
   return;
  }
  const doc=run(start,c.steps,ctx);
  for(const check of ctx.checks)assert.deepEqual(sortPending(geometricState(check.at,{geometry:c.expect?.geometry??c.expect_one_of[0].geometry}).pending),sortPending(check.pending));
  if(expect.document_equals_start)assert.deepEqual(doc,start);
  if(expect.v4_conditions)checkV4(doc,expect.v4_conditions,expect.blocked);
  if(expect.history_length!==undefined)assert.equal(ctx.history.items.length,expect.history_length);
  if(expect.runs_equal)assert.ok(ctx.runsChecked);
  if(expect.v3_fixed){
   assert.deepEqual(Object.fromEntries((doc.fixed_temperatures||[]).map(f=>[f.face,f.kelvin])),
    Object.fromEntries(Object.entries(expect.v3_fixed).map(([k,v])=>[reference(doc,k),v])));
   assert.deepEqual((doc.pending_temperatures||[]).map(({kelvin,reason,candidates})=>({kelvin,reason,candidates})),expect.v3_pending);
  }
  if(expect.replay_refused){
   assert.ok(replay(start).ok,'the starting model must stay valid');
   const r=replay(doc);assert.equal(r.ok,false);assert.match(r.refused,new RegExp(expect.replay_refused));
  }
  if(expect.mesh&&!expect.geometry){
   const mesh=replay(doc,true);assert.equal(mesh.ok,expect.mesh!=='blocked',mesh.refused);
   if(expect.mesh==='blocked')assert.match(mesh.refused,/Reselect unresolved/);
  }
  if(c.expect_one_of){
   const failures=[];
   for(const option of c.expect_one_of){try{matches(doc,option);return;}catch(e){failures.push(e.message);}}
   assert.fail('no allowed outcome: '+failures.join(' | '));
  }
  if(expect.geometry){
   const state=matches(doc,expect);
   if(expect.same_replay_as_start)assert.deepEqual(state.reply,replay(start));
   if(expect.compare_with_fixture){
    const other=replay(fixture(expect.compare_with_fixture)).face_table,mine=state.reply.face_table;
    assert.equal(mine.length,other.length);
    for(const f of mine){
     const g=other.find(o=>o.reference===f.reference);assert.ok(g,f.reference);
     assert.ok(near(f.area_mm2,g.area_mm2,TOL.unit_change_rel),`${f.reference} area ${f.area_mm2} vs ${g.area_mm2}`);
     f.centroid_mm.forEach((v,i)=>assert.ok(Math.abs(v-g.centroid_mm[i])<=TOL.unit_change_rel*Math.max(1,Math.abs(v)),`${f.reference} centroid`));
    }
   }
  }
 });
}
