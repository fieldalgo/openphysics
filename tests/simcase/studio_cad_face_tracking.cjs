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
let D,T,S,H,K,V;
test.before(async()=>{
 V=await import(STATIC+'workspace-cad-selection.mjs');
 D=await import(STATIC+'workspace-cad-document.mjs');T=await import(STATIC+'workspace-cad-topology.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');H=await import(STATIC+'workspace-model3d.mjs');
 K=await import(STATIC+'workspace-cad-schema.mjs');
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

/** Conditions as version 3 lists: fixed {face, kelvin} and pending {face, kelvin, reason, candidates}. */
const items=doc=>{const {fixed,pending}=K.conditionItems(doc);
 return {fixed:fixed.map(({face,kelvin})=>({face,kelvin})),pending:pending.map(({id,...p})=>p)};};

const reopen=doc=>S.readModel3dSession(JSON.parse(S.writeModel3dSession(doc))).document;

/** One step: returns the next document; a step marked refused must throw or return null, keeping the document. */
function apply(doc,step,ctx){
 const ref=label=>reference(doc,label);
 // Condition edits go through the Studio operations of workspace-cad-selection.mjs (section 6).
 const unresolved=k=>{const c=doc.conditions.find(c=>c.kelvin===k&&c.unresolved.length);assert.ok(c,`no unresolved ${k} K`);return c.id;};
 const condition=k=>{const c=doc.conditions.find(c=>c.kelvin===k);assert.ok(c,`no condition at ${k} K`);return c.id;};
 switch(step.op){
  case 'set_temperature':return V.applyTemperature(doc,[ref(step.face)],step.kelvin);
  case 'set_temperature_faces':return V.applyTemperature(doc,step.faces.map(ref),step.kelvin);
  case 'remove_temperature':return V.removeFaces(doc,[ref(step.face)]);
  case 'delete_condition':return V.deleteCondition(doc,condition(step.kelvin));
  case 'resolve':return V.resolveItem(doc,unresolved(step.kelvin),0,step.targets.map(ref));
  case 'split':case 'merge':return T.partitionSide(doc,ref(step.face));
  case 'split_raw':return T.partitionSide(doc,step.reference);
  case 'reselect':return V.resolveItem(doc,unresolved(step.kelvin),0,[ref(step.target)]);
  case 'reselect_raw':return V.resolveItem(doc,unresolved(step.kelvin),0,[step.reference]);
  case 'set_dimension':return D.editCad(doc,[[step.name,step.value]]);
  case 'set_depth':return D.editCad(doc,[],step.value);
  case 'draw_rectangle':return D.drawCadRectangle(doc,step.first,step.opposite);
  case 'extrude':return D.extrudeCad(doc,step.depth);
  case 'save_reopen':{const back=reopen(doc);assert.deepEqual(back,doc);return back;}
  case 'save_reopen_with_runs':{
   const runs=heatRuns(doc,step.depths),file=JSON.parse(S.writeModel3dSession(doc,null,runs)),back=S.readModel3dSession(file);
   assert.equal(file.version,2);assert.deepEqual(back.runs,runs);ctx.runsChecked=true;return back.document;}
  case 'synthetic_history':
   return V.applyChangeRecord(doc,doc,step.changes.map(c=>({from:c.from.map(ref),to:c.to.map(ref)})));
  case 'check_v4':checkV4(doc,step.conditions,step.blocked);return doc;
  case 'undo_redo_check':{
   // the last edit is undone to the byte-identical document before it, then redone
   const h=ctx.session,now=JSON.stringify(doc),before=h.items[h.at-1];assert.ok(before,'nothing to undo');
   assert.equal(JSON.stringify(h.undo()),before);assert.equal(JSON.stringify(h.redo()),now);return doc;}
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
  case 'open_save_every_file':{
   // every CAD file of the corpus as written (versions 1-3): open, save as version 4, compare replays
   const files=[...Object.entries(CORPUS.fixtures).filter(([,d])=>d.format==='openphysics-cad'),
    ...Object.entries(CORPUS.legacy_files).filter(([name])=>name!=='about')];
   for(const [name,file] of files){
    const opened=K.readCadDocument(file),text=S.writeModel3dSession(opened),saved=JSON.parse(text).document;
    assert.equal(saved.version,4,name);assert.deepEqual(S.readModel3dSession(JSON.parse(text)).document,opened,name);
    assert.deepEqual(items(saved),{fixed:file.fixed_temperatures??[],pending:file.pending_temperatures??[]},name);
    const before=replay(file);assert.ok(before.ok,name+': '+before.refused);
    assert.deepEqual(replay(saved),before,name);
    if(!['empty','sketch'].includes(before.stage))assert.deepEqual(replay(saved,true),replay(file,true),name+' boundary');
    ctx.filesChecked=(ctx.filesChecked??0)+1;
   }
   return doc;}
  case 'open_newer':{
   const file=JSON.parse(S.writeModel3dSession(doc));file.document={...file.document,version:step.version};
   return S.readModel3dSession(file).document;}
  case 'unit_round_trips':{
   const same=(mine,ref,what)=>{
    assert.ok(mine.ok&&ref.ok,what);const close=(a,b,w)=>assert.ok(Math.abs(a-b)<=TOL.unit_change_rel*Math.max(1,Math.abs(b)),`${what} ${w}: ${a} vs ${b}`);
    close(mine.measure.volume,ref.measure.volume,'volume');
    assert.deepEqual(mine.face_table.map(f=>[f.reference,f.kelvin]),ref.face_table.map(f=>[f.reference,f.kelvin]),what);
    mine.face_table.forEach((f,i)=>{close(f.area_mm2,ref.face_table[i].area_mm2,'area');f.centroid_mm.forEach((c,k)=>close(c,ref.face_table[i].centroid_mm[k],'centroid'));});
    const a=mine.mesh.vertices_mm.flat(),b=ref.mesh.vertices_mm.flat();assert.equal(a.length,b.length,what);
    a.forEach((v,i)=>close(v,b[i],'vertex'));
   };
   for(const a of step.units){
    const there=D.changeCadUnit(doc,a),ref=replay(there);
    for(const b of step.units){
     if(a===b)continue;
     const moved=D.changeCadUnit(there,b),back=D.changeCadUnit(moved,a),history=new H.Model3dHistory(there);
     assert.ok(history.record(moved));assert.equal(JSON.stringify(history.undo()),JSON.stringify(there),`${a}->${b} undo`);
     assert.deepEqual(items(back),items(there),`${a}->${b}->${a} conditions`);
     same(replay(moved),ref,`${a}->${b}`);same(replay(back),ref,`${a}->${b}->${a}`);
     ctx.unitRoundTrips=(ctx.unitRoundTrips??0)+1;
    }
   }
   return D.changeCadUnit(D.changeCadUnit(doc,'in'),'mm');}
  case 'workplane_scope':{
   const good=replay(doc);assert.ok(good.ok,good.refused);
   for(const plane of step.planes){
    let d=structuredClone(doc),name=plane;
    if(typeof plane==='object'){const made=K.allocateIds(d,['wp']);d=made.doc;name=made.ids[0];d.workplanes=[{id:name,...plane}];}
    d.commands=d.commands.map(c=>c.op==='sketch'?{...c,plane:name}:c);
    K.validateCadDocument(d);
    const text=S.writeModel3dSession(d);assert.equal(JSON.stringify(S.readModel3dSession(JSON.parse(text)).document),JSON.stringify(d),name);
    const back=D.changeCadUnit(D.changeCadUnit(d,'in'),'mm');
    assert.equal(back.commands.find(c=>c.op==='sketch').plane,name);assert.deepEqual(back.workplanes.map(w=>w.id),d.workplanes.map(w=>w.id));
    const r=replay(d);assert.deepEqual([r.ok,r.code,r.path],[false,'CAD_PLANE_UNSUPPORTED','/commands/0/plane'],name);
    assert.deepEqual(replay(doc),good,'the last valid model is kept');
    ctx.planesChecked=(ctx.planesChecked??0)+1;
   }
   return doc;}
  case 'check_fresh_ids':{
   const split=doc.commands.filter(c=>c.op==='split_side').at(-1),fresh=[split.id,...split.children];
   const earlier=new Set();
   const collect=v=>{if(typeof v==='string')for(const part of v.split('/'))earlier.add(part);
    else if(v&&typeof v==='object')Object.values(v).forEach(collect);};
   ctx.history.slice(0,-1).forEach(collect);
   for(const id of fresh)assert.ok(!earlier.has(id),`${id} occurs in an earlier document`);
   return doc;}
  case 'check_pending':ctx.checks.push({at:structuredClone(doc),pending:step.pending});return doc;
  case 'check_reused_id':{
   const splits=doc.commands.filter(c=>c.op==='split_side'),pending=items(doc).pending;
   // precondition of the adversarial case in the v3 encoding: the stale pending name is now a live face
   assert.ok(pending.some(p=>splits.some(s=>p.face.endsWith('/'+s.children[0]))),'the ID was not reused; case precondition not met');
   return doc;}
  default:throw new Error('unknown corpus op '+step.op);
 }
}

/** Conditions by value, faces and unresolved candidates as corpus labels; blocked is the meshing
 * block's code (CAD_UNRESOLVED) or null. */
function checkV4(doc,expected,blocked){
 const labelsOf=new Map();
 const labels=['start','end',...doc.commands.find(c=>c.op==='sketch').lines.flatMap(l=>{
  const s=doc.commands.find(c=>c.op==='split_side'&&c.line===l.id);return s?['half:'+l.id+':0','half:'+l.id+':1']:['side:'+l.id];})];
 for(const l of labels)labelsOf.set(reference(doc,l),l);
 const label=r=>{assert.ok(labelsOf.has(r),r+' is not a current face');return labelsOf.get(r);};
 const shape=(list,name)=>list.map(c=>({kelvin:c.kelvin,faces:c.faces.map(name).sort(),
  unresolved:c.unresolved.map(u=>({reason:u.reason,candidates:u.candidates.map(name).sort()}))})).sort((a,b)=>a.kelvin-b.kelvin);
 assert.deepEqual(shape(doc.conditions,label),shape(expected,x=>x));
 assert.equal(V.meshBlock(doc)?.code??null,blocked);
}

/** ctx.history: the document before each step; ctx.session: a Studio history of the edits, which a
 * refused step must leave unchanged. */
function run(start,steps,ctx){
 let doc=structuredClone(start);
 ctx.session=new H.Model3dHistory(doc);
 for(const step of steps){
  ctx.history?.push(structuredClone(doc));
  if(step.refused!==undefined){
   const before=structuredClone(doc),recorded=ctx.session.items.length;let result;
   try{result=apply(doc,step,ctx);}catch(e){
    if(typeof step.refused==='string')assert.match(e.message,new RegExp(step.refused,'i'));
    if(step.refused_code)assert.equal(e.code,step.refused_code);
    assert.deepEqual(doc,before,'a refused step changed the document');
    assert.equal(ctx.session.items.length,recorded,'a refused step was recorded');continue;}
   assert.equal(result,null,`${step.op} was not refused`);assert.deepEqual(doc,before);continue;
  }
  doc=apply(doc,step,ctx);assert.ok(doc,`${step.op} returned nothing`);
  if(!step.op.startsWith('check')&&step.op!=='undo_redo_check')ctx.session.record(doc);
 }
 return doc;
}

const fixtures={...CORPUS.fixtures};
function fixture(name){
 // A fixture file is opened as Studio opens it: a CAD document of version 1-3 is upgraded to version 4.
 if(fixtures[name])return fixtures[name].format==='openphysics-cad'?K.readCadDocument(fixtures[name]):structuredClone(fixtures[name]);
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
 const pending=items(doc).pending.map(p=>({kelvin:p.kelvin,reason:p.reason,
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
  const ctx={checks:[],history:[]},start=fixture(c.start),expect=c.expect||{};
  if(c.id==='U1'){
   const history=new H.Model3dHistory(start),docs=[start];let doc=start;
   for(const step of c.steps){doc=apply(doc,step,ctx);assert.ok(history.record(doc),`${step.op} recorded nothing`);docs.push(doc);}
   for(let i=docs.length-2;i>=0;i--)assert.equal(JSON.stringify(history.undo()),JSON.stringify(docs[i]));
   assert.equal(history.canUndo,false);
   for(let i=1;i<docs.length;i++)assert.equal(JSON.stringify(history.redo()),JSON.stringify(docs[i]));
   assert.equal(history.canRedo,false);
   assert.ok(items(docs.at(-1)).pending.length,'the history must cover a pending state');
   return;
  }
  const doc=run(start,c.steps,ctx);
  for(const check of ctx.checks)assert.deepEqual(sortPending(geometricState(check.at,{geometry:c.expect?.geometry??c.expect_one_of[0].geometry}).pending),sortPending(check.pending));
  if(expect.document_equals_start)assert.deepEqual(doc,start);
  if(expect.v4_conditions)checkV4(doc,expect.v4_conditions,expect.blocked);
  if(expect.history_length!==undefined)assert.equal(ctx.session.items.length,expect.history_length);
  if(expect.runs_equal)assert.ok(ctx.runsChecked);
  if(expect.planes_checked!==undefined)assert.equal(ctx.planesChecked,expect.planes_checked);
  if(expect.unit_round_trips!==undefined)assert.equal(ctx.unitRoundTrips,expect.unit_round_trips);
  if(expect.files_checked!==undefined)assert.equal(ctx.filesChecked,expect.files_checked);
  if(expect.newer_replay_code){
   const r=replay({...doc,version:5});assert.equal(r.ok,false);assert.equal(r.code,expect.newer_replay_code);}
  if(expect.v3_fixed){
   assert.deepEqual(Object.fromEntries(items(doc).fixed.map(f=>[f.face,f.kelvin])),
    Object.fromEntries(Object.entries(expect.v3_fixed).map(([k,v])=>[reference(doc,k),v])));
   assert.deepEqual(items(doc).pending.map(({kelvin,reason,candidates})=>({kelvin,reason,candidates})),expect.v3_pending);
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
