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
let D,T,S,H,K,C,G,P,V,X,B;
test.before(async()=>{
 V=await import(STATIC+'workspace-cad-selection.mjs');
 D=await import(STATIC+'workspace-cad-document.mjs');T=await import(STATIC+'workspace-cad-topology.mjs');
 X=await import(STATIC+'workspace-cad-changes.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');H=await import(STATIC+'workspace-model3d.mjs');
 K=await import(STATIC+'workspace-cad-schema.mjs');
 C=await import(STATIC+'workspace-cad-history.mjs');B=await import(STATIC+'workspace-cad-boundaries.mjs');G=await import(STATIC+'workspace-cad-drag.mjs');P=await import(STATIC+'workspace-sketch-drag.mjs');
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

/** A version 1 record embeds the version 5 document it was made from (cad_document_v6.md section
 * 11): since stage 4 that is the current document without its empty version 6 lists (and, since
 * stage 5, without its empty version 7 files, and since stage 6a without its empty version 10 studies). */
function savedV5({files=[],materials,bodies,interfaces,studies=[],...doc}){
 assert.ok(!files.length&&!materials.length&&!bodies.length&&!interfaces.length&&!studies.length);return {...doc,version:5};
}
function heatRuns(doc,depths){
 const start=reference(doc,'start'),end=reference(doc,'end');
 return depths.map(L=>({result:'cad-steady-heat-v1',run:'run-'+L,mesh_key:'a'.repeat(64),document:savedV5(D.editCad(doc,[],L)),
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
  case 'reverse_line':{
   // A raw reversal of one line; its change record keeps each condition on its physical half.
   const next=structuredClone(doc),line=next.commands.find(c=>c.op==='sketch').lines.find(l=>l.id===step.line);
   [line.start,line.end]=[line.end,line.start];
   return V.applyChangeRecord(doc,next,X.changeRecord(doc,next));}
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
   // every CAD file of the corpus as written (versions 1-3): open, save as the version the reader
   // writes (4 in stage 2, 5 since stage 3, cad_document_v5.md section 12), compare replays
   const files=[...Object.entries(CORPUS.fixtures).filter(([,d])=>d.format==='openphysics-cad'),
    ...Object.entries(CORPUS.legacy_files).filter(([name])=>name!=='about')];
   for(const [name,file] of files){
    const opened=K.readCadDocument(file),text=S.writeModel3dSession(opened),saved=JSON.parse(text).document;
    assert.equal(saved.version,K.CAD_DOCUMENT_VERSION,name);assert.deepEqual(S.readModel3dSession(JSON.parse(text)).document,opened,name);
    assert.deepEqual(items(saved),{fixed:file.fixed_temperatures??[],pending:file.pending_temperatures??[]},name);
    const before=replay(file);assert.ok(before.ok,name+': '+before.refused);
    assert.deepEqual(replay(saved),before,name);
    if(!['empty','sketch'].includes(before.stage))assert.deepEqual(replay(saved,true),replay(file,true),name+' boundary');
    ctx.filesChecked=(ctx.filesChecked??0)+1;
   }
   return doc;}
  case 'open_newer':{
   // step.version was registered as newer than the stage 2 reader; a reader that has since learnt
   // that version is given the first version newer than its own
   const file=JSON.parse(S.writeModel3dSession(doc));file.document={...file.document,version:Math.max(step.version,K.CAD_DOCUMENT_VERSION+1)};
   return S.readModel3dSession(file).document;}
  case 'unit_round_trips':{
   const same=(mine,ref,what)=>{
    assert.ok(mine.ok&&ref.ok,what);const close=(a,b,w)=>assert.ok(Math.abs(a-b)<=TOL.unit_change_rel*Math.max(1,Math.abs(b)),`${what} ${w}: ${a} vs ${b}`);
    close(mine.bodies[0].measure.volume,ref.bodies[0].measure.volume,'volume');
    assert.deepEqual(mine.bodies[0].face_table.map(f=>[f.reference,f.kelvin]),ref.bodies[0].face_table.map(f=>[f.reference,f.kelvin]),what);
    mine.bodies[0].face_table.forEach((f,i)=>{close(f.area_mm2,ref.bodies[0].face_table[i].area_mm2,'area');f.centroid_mm.forEach((c,k)=>close(c,ref.bodies[0].face_table[i].centroid_mm[k],'centroid'));});
    const a=mine.bodies[0].mesh.vertices_mm.flat(),b=ref.bodies[0].mesh.vertices_mm.flat();assert.equal(a.length,b.length,what);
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
    // The plane's frame (contract v4 section 4, v5 section 4) maps the XY plate's sketch x, y
    // and extrusion offset to world coordinates; the built plate fills the mapped box.
    const frame=typeof plane==='object'?{o:plane.origin,x:plane.x_axis,n:plane.normal}
     :{YZ:{o:[0,0,0],x:[0,1,0],n:[1,0,0]},ZX:{o:[0,0,0],x:[0,0,1],n:[0,1,0]}}[plane];
    const y=[frame.n[1]*frame.x[2]-frame.n[2]*frame.x[1],frame.n[2]*frame.x[0]-frame.n[0]*frame.x[2],frame.n[0]*frame.x[1]-frame.n[1]*frame.x[0]];
    const map=([u,v,w])=>[0,1,2].map(i=>frame.o[i]+u*frame.x[i]+v*y[i]+w*frame.n[i]);
    const {min,max}=good.bodies[0].measure.bbox,corners=[];
    for(const u of [min[0],max[0]])for(const v of [min[1],max[1]])for(const w of [min[2],max[2]])corners.push(map([u,v,w]));
    const r=replay(d);assert.ok(r.ok,`${name}: ${r.refused}`);
    assert.ok(Math.abs(r.bodies[0].measure.volume-good.bodies[0].measure.volume)<=1e-9*good.bodies[0].measure.volume,`${name} volume ${r.bodies[0].measure.volume}`);
    for(const i of [0,1,2]){
     assert.ok(Math.abs(r.bodies[0].measure.bbox.min[i]-Math.min(...corners.map(c=>c[i])))<=1e-9,`${name} bbox min ${r.bodies[0].measure.bbox.min}`);
     assert.ok(Math.abs(r.bodies[0].measure.bbox.max[i]-Math.max(...corners.map(c=>c[i])))<=1e-9,`${name} bbox max ${r.bodies[0].measure.bbox.max}`);
    }
    assert.deepEqual(replay(doc),good,'the last valid model is kept');
    ctx.planesChecked=(ctx.planesChecked??0)+1;
   }
   return doc;}
  case 'remove_vertex':return D.removeVertex(doc,step.point,D.solvedPoints(doc,replay(doc)));
  case 'insert_vertex':return D.insertVertex(doc,step.line,D.solvedPoints(doc,replay(doc)),step.t);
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


/** The worker as Studio's replay request sees it (the server's {ok, code, refused} on a refusal). */
const workerRequest=async(url,{doc})=>{assert.equal(url,D.CAD_REPLAY);return replay(doc);};

/**
 * History cases (track B): every step goes through applyCadEdit, so it is recorded only after the
 * worker replayed it. A step marked refused must be refused, before the worker (throw or null) or
 * by it, and leave the history's text and length unchanged.
 */
async function historyRun(c,start){
 const history=new H.Model3dHistory(start,undefined,C.OPEN_LABEL);
 for(const step of c.steps){
  const before={text:history.text,length:history.length};let next;
  try{next=apply(JSON.parse(history.text),step,{checks:[]});}
  catch(e){assert.ok(step.refused!==undefined,`${step.op} threw: ${e.message}`);
   if(typeof step.refused==='string')assert.match(e.message,new RegExp(step.refused,'i'));
   assert.deepEqual({text:history.text,length:history.length},before);continue;}
  if(next===null){assert.ok(step.refused!==undefined,`${step.op} returned nothing`);assert.deepEqual({text:history.text,length:history.length},before);continue;}
  const out=await C.applyCadEdit(history,workerRequest,next);
  if(step.refused!==undefined){
   assert.equal(out.status,'refused',`${step.op} was not refused`);
   if(typeof step.refused==='string')assert.match(out.refused,new RegExp(step.refused,'i'));
   assert.deepEqual({text:history.text,length:history.length},before);continue;}
  assert.equal(out.status,'recorded',`${step.op}: ${out.refused??out.status}`);
 }
 return history;
}

/** Case U2: drag the end face through bindProjectedPull with pointer events, as the CAD view does. */
async function dragCase(c,start){
 const history=new H.Model3dHistory(start,undefined,C.OPEN_LABEL),ref=reference(start,'end');let reply=replay(start);
 // the display faces as cad_replay.py builds them from the worker's table: face i has id i
 const faces=()=>reply.bodies[0].face_table.map((f,i)=>({id:i,names:f.reference?[f.reference]:[]}));
 const index=()=>{const i=faces().findIndex(f=>f.names[0]===ref);assert.ok(i>=0,'the end face is not in the face table');return i;};
 const canvas=new EventTarget();let captured=null;
 Object.assign(canvas,{hasPointerCapture:id=>captured===id,setPointerCapture:id=>{captured=id;},releasePointerCapture:()=>{captured=null;},
  classList:{add(){},remove(){}},focus(){},getBoundingClientRect:()=>({left:0,top:0})});
 // a view where one pixel up is 0.1 mm along the end face's normal
 const previews=[],viewer={canvas,get view(){return {faces:faces(),metres_per_unit:10};},pickAt:()=>index(),select(){},onPick(){},
  previewSolid:p=>previews.push(p),frame:()=>({x:[1,0,0],y:[0,1,0],height:1,halfHeight:0.5})};
 // like the panel's pull context: one object per document, so a drag finishes only on the document it began on
 let shown=null;const context=()=>{if(shown?.text!==history.text)shown={text:history.text,document:JSON.parse(history.text),reply,word:en=>en,drafts:new Map()};return shown;};
 const finished=[];
 P.bindProjectedPull(viewer,context,G.cadPull,()=>{},next=>finished.push(next),'Face edit cancelled.');
 const fire=(type,props={})=>{const e=new Event(type);Object.assign(e,{pointerId:1,button:0,isPrimary:true,shiftKey:false,clientX:0,clientY:0},props);canvas.dispatchEvent(e);};
 for(const step of c.steps){
  assert.equal(step.op,'drag_face');assert.equal(step.face,'end');
  const extrude=JSON.parse(history.text).commands.find(x=>x.op==='extrude');
  const pixels=Math.round(step.to_mm*10-extrude.depth*10);
  fire('pointerdown');for(let i=1;i<=pixels;i++)fire('pointermove',{clientY:-i});
  assert.ok(previews.at(-1),'no preview during the drag');
  if(step.escape){fire('keydown',{key:'Escape'});assert.equal(previews.at(-1),null,'Esc left the preview');}
  fire('pointerup',{clientY:-pixels});
  while(finished.length){const out=await C.applyCadEdit(history,workerRequest,finished.shift());assert.equal(out.status,'recorded',out.refused);reply=out.reply;}
 }
 return history;
}


/**
 * A minimal DOM for the CAD condition editor (workspace-cad-boundaries.mjs): elements with children,
 * text, attributes, dataset and simple selectors (tag, #id, .class, [attr] and [attr="value"]).
 * No browser: the editor's own code builds, draws and handles clicks on these nodes.
 */
function fakeDom(){
 const camel=name=>name.slice(5).replace(/-([a-z])/g,(_,c)=>c.toUpperCase());
 class Node{
  constructor(tag){this.tagName=tag.toUpperCase();this.children=[];this.attributes={};this.dataset={};this.ownText='';this.classList={add(){},remove(){},toggle(){}};
   if(tag==='select')this.value='';}
  get textContent(){return this.ownText+this.children.map(c=>c.textContent).join('');}
  set textContent(t){this.ownText=String(t);this.children=[];}
  get className(){return this.attributes.class??'';}set className(v){this.attributes.class=v;}
  get lastChild(){return this.children.at(-1)??null;}
  get options(){return this.children.filter(c=>c.tagName==='OPTION');}
  get valueAsNumber(){return this.value===''||this.value===undefined?NaN:Number(this.value);}
  get elements(){return this.all().filter(n=>['INPUT','BUTTON','SELECT'].includes(n.tagName));}
  setAttribute(k,v){this.attributes[k]=String(v);}getAttribute(k){return this.attr(k);}
  attr(k){if(k.startsWith('data-'))return this.dataset[camel(k)]??null;if(k==='id')return this.id??null;return this.attributes[k]??null;}
  append(...nodes){for(const n of nodes)this.children.push(typeof n==='string'?Object.assign(new Node('#text'),{ownText:n}):n);}
  replaceChildren(...nodes){this.children=[];this.ownText='';this.append(...nodes);}
  insertBefore(node,ref){const i=this.children.indexOf(ref);if(i<0)this.children.push(node);else this.children.splice(i,0,node);}
  add(option){this.children.push(option);}
  all(){return this.children.flatMap(c=>[c,...c.all()]);}
  matches(sel){
   const m=/^([a-z]+)?(?:#([\w-]+))?(?:\.([\w-]+))?((?:\[[^\]]+\])*)$/i.exec(sel.trim());
   if(!m)throw new Error('fake DOM: unsupported selector '+sel);
   if(m[1]&&this.tagName!==m[1].toUpperCase())return false;
   if(m[2]&&this.id!==m[2])return false;
   if(m[3]&&!this.className.split(/\s+/).includes(m[3]))return false;
   for(const [,k,v] of m[4].matchAll(/\[([\w-]+)(?:="([^"]*)")?\]/g)){const a=this.attr(k);if(a===null||a===undefined||(v!==undefined&&String(a)!==v))return false;}
   return true;
  }
  querySelectorAll(sel){return this.all().filter(n=>n.matches(sel));}
  querySelector(sel){return this.querySelectorAll(sel)[0]??null;}
 }
 const document={createElement:tag=>new Node(tag)};
 const Option=function(text,value){const o=new Node('option');o.textContent=text;o.value=value;return o;};
 return {document,Option,Node};
}

/**
 * Case U4: the condition editor of the CAD view, mounted on the fake DOM with the worker's reply.
 * Every edit it makes goes through applyCadEdit, as workspace-model3d-view.mjs does, and after each
 * step the editor is mounted again with the same selection object, as the panel re-renders it.
 */
async function editorCase(c,start){
 const dom=fakeDom(),saved={document:globalThis.document,Option:globalThis.Option};
 globalThis.document=dom.document;globalThis.Option=dom.Option;
 try{
  const history=new H.Model3dHistory(start,undefined,C.OPEN_LABEL),selection={faces:[],camera:'iso'};
  let doc=JSON.parse(history.text),section=null,pending=[];
  const viewer={canvas:dom.document.createElement('canvas'),selected:null,mark(){},select(i){this.selected=i;},setView(){}};
  const apply=(next,label=null)=>{pending.push(C.applyCadEdit(history,workerRequest,next,{label}));};
  const mount=()=>{
   const inspector=dom.document.createElement('div'),host=dom.document.createElement('div');host.append(viewer.canvas);
   B.mountBoundaryEditor(inspector,host,viewer,doc,replay(doc),selection,{word:en=>en,apply,drafts:new Map(),onDraft(){},discard(){}});
   section=inspector.querySelector('#cad-boundaries');
  };
  const settle=async()=>{const outs=await Promise.all(pending.splice(0));doc=JSON.parse(history.text);return outs;};
  const click=b=>{assert.ok(b,'button not found');b.onclick({shiftKey:false,ctrlKey:false,metaKey:false});};
  const status=()=>section.querySelector('p[role="status"]').textContent;
  mount();
  for(const step of c.steps){
   const before={text:history.text,length:history.length,faces:selection.faces.slice()};
   const kept=()=>{assert.deepEqual({text:history.text,length:history.length,faces:selection.faces},before,`${step.op} changed the document, history or selection`);
    mount();assert.deepEqual(selection.faces,before.faces,`${step.op}: the selection did not survive the re-render`);
    for(const f of before.faces)assert.equal(section.querySelector(`button[data-face="${f}"]`).getAttribute('aria-pressed'),'true');};
   switch(step.op){
    case 'select':
     click(section.querySelector(`button[data-face="${reference(doc,step.face)}"]`));
     assert.deepEqual(selection.faces,[reference(doc,step.face)]);break;
    case 'split_selected':{
     // a cap is never offered a split; the operation itself refuses it as well
     assert.equal(section.querySelector('#cad-partition-side'),null,'a split was offered for '+selection.faces);
     assert.throws(()=>T.partitionSide(doc,selection.faces[0]),new RegExp(step.refused,'i'));
     await settle();kept();break;}
    case 'set_dimension':{
     // the dimensions form calls the same apply callback as the condition editor
     apply(D.editCad(doc,[[step.name,step.value]]));
     const [out]=await settle();
     assert.equal(out.status,'refused');assert.match(out.refused,new RegExp(step.refused,'i'));assert.ok(out.code,'a refusal reports its code');
     kept();break;}
    case 'resolve_selected':{
     const id=doc.conditions.find(x=>x.kelvin===step.kelvin&&x.unresolved.length).id;
     const box=section.querySelector(`fieldset[data-condition="${id}"]`);
     click(box.querySelectorAll('button').find(b=>b.textContent==='Use selected faces'));
     assert.equal(pending.length,0,'a refused condition edit reached apply');
     assert.match(status(),new RegExp(step.refused,'i'));
     await settle();kept();break;}
    default:throw new Error('unknown editor step '+step.op);
   }
  }
  return history;
 }finally{globalThis.document=saved.document;globalThis.Option=saved.Option;}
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
 const byRef=new Map(reply.bodies[0].face_table.map(f=>[f.reference,f]));
 const labels=reply.bodies[0].face_table.map(f=>labelOf(f,faces));
 assert.equal(new Set(labels).size,labels.length,'two kernel faces have the same expected face');
 const conditions=Object.fromEntries(reply.bodies[0].face_table.filter(f=>f.kelvin!==null).map(f=>[labelOf(f,faces),f.kelvin]));
 const pending=items(doc).pending.map(p=>({kelvin:p.kelvin,reason:p.reason,
  candidates:p.candidates.map(r=>{assert.ok(byRef.has(r),'candidate '+r+' is not a face');return labelOf(byRef.get(r),faces);}).sort()}));
 return {reply,faces:reply.bodies[0].face_table.length,volume:reply.bodies[0].measure.volume,conditions,pending};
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
 test(name,node,async()=>{
  const ctx={checks:[],history:[]},start=fixture(c.start),expect=c.expect||{};
  if(typeof expect.history==='object'){
   const history=c.steps.some(s=>s.op==='drag_face')?await dragCase(c,start)
    :c.steps.some(s=>['select','split_selected','resolve_selected'].includes(s.op))?await editorCase(c,start):await historyRun(c,start);
   assert.equal(history.length-1,expect.history.entries,'history entries');
   const last=JSON.parse(history.text);
   if(expect.history.depth_mm!==undefined)assert.equal(last.commands.find(x=>x.op==='extrude').depth,expect.history.depth_mm);
   if(expect.history.document_equals_start)assert.equal(history.text,JSON.stringify(start));
   while(history.canUndo)history.undo();
   assert.equal(history.text,JSON.stringify(start),'Undo must restore the starting document byte for byte');
   if(expect.history.undo_conditions_unchanged)assert.deepEqual(items(history.doc),items(start));
   return;
  }
  if(c.id==='U1'){
   const history=new H.Model3dHistory(start),docs=[start];let doc=start;
   for(const step of c.steps){doc=apply(doc,step,ctx);assert.ok(history.record(doc),`${step.op} recorded nothing`);docs.push(doc);}
   for(let i=docs.length-2;i>=0;i--)assert.equal(JSON.stringify(history.undo()),JSON.stringify(docs[i]));
   assert.equal(history.canUndo,false);
   for(let i=1;i<docs.length;i++)assert.equal(JSON.stringify(history.redo()),JSON.stringify(docs[i]));
   assert.equal(history.canRedo,false);
   assert.ok(items(docs.at(-1)).pending.length,'the history must cover a pending state');
   // U4's next_id half: the sequence runs on documents of the current version (4 in stage 2, 5
   // since stage 3) whose next_id moves, and the byte comparisons above include it
   assert.ok(docs.every(d=>d.version===K.CAD_DOCUMENT_VERSION&&d.version>=4),'U1 must run on documents with next_id');
   assert.ok(new Set(docs.map(d=>d.next_id)).size>2,'next_id must change along the sequence');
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
   const r=replay({...doc,version:K.CAD_DOCUMENT_VERSION+1});assert.equal(r.ok,false);assert.equal(r.code,expect.newer_replay_code);}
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
    const other=replay(fixture(expect.compare_with_fixture)).bodies[0].face_table,mine=state.reply.bodies[0].face_table;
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
