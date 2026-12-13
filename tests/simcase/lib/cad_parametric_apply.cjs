// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The steps of the CAD stage 3 corpus (cad_parametric_cases.json) on the current Studio functions and
// the native worker, shared by the Node runner (studio_cad_parametric.cjs) and the step driver that
// the pytest heat cases use (drivers/cad_parametric_driver.cjs). Moved out of studio_cad_parametric.cjs
// unchanged; the document-side steps are track A's cad_parametric_steps.cjs.
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),{spawnSync}=require('node:child_process');
// OPENPHYSICS_STUDIO_STATIC names the Studio static folder to import from (the pytest heat cases pass
// the imported simcase package's, which is the installed wheel in the installed-package run); without
// it, the source tree's.
const STATIC=require('node:url').pathToFileURL(process.env.OPENPHYSICS_STUDIO_STATIC
 ?process.env.OPENPHYSICS_STUDIO_STATIC+path.sep:path.join(__dirname,'../../../packages/simcase/src/simcase/studio/static/')).href;
const CORPUS=JSON.parse(fs.readFileSync(path.join(__dirname,'..','cad_parametric_cases.json'),'utf8'));
const TOL=CORPUS.tolerances,WORKER=process.env.OPENPHYSICS_CAD_WORKER;
const STEPS=require('./cad_parametric_steps.cjs');
let D,K,F,M,R,H,C,V,X,W,SK,T,G,P;
/** Load the Studio modules (once). */
async function load(){
 if(D)return;
 D=await import(STATIC+'workspace-cad-document.mjs');K=await import(STATIC+'workspace-cad-schema.mjs');
 F=await import(STATIC+'workspace-cad-features.mjs');M=await import(STATIC+'workspace-model3d-session.mjs');
 R=await import(STATIC+'workspace-cad-heat-record.mjs');
 H=await import(STATIC+'workspace-model3d.mjs');C=await import(STATIC+'workspace-cad-history.mjs');
 V=await import(STATIC+'workspace-cad-selection.mjs');X=await import(STATIC+'workspace-cad-changes.mjs');
 W=await import(STATIC+'workspace-cad-ko.mjs');SK=await import(STATIC+'workspace-cad-sketcher.mjs');
 T=await import(STATIC+'workspace-cad-tree.mjs');
 G=await import(STATIC+'workspace-cad-drag.mjs');P=await import(STATIC+'workspace-sketch-drag.mjs');
}

/** A corpus number ('4800 - 96*pi', '20 + 10/pi', '125/4*pi', 7) as a float. */
function value(text){
 if(typeof text==='number')return text;
 const s=String(text).replace(/\s+/g,''),term=/([+-]?)(\d+(?:\/\d+)?)?(\*pi\^2|\*pi|\/pi|pi\^2|pi)?/y;
 let total=0;term.lastIndex=0;
 while(term.lastIndex<s.length){
  const at=term.lastIndex,m=term.exec(s);
  if(!m||term.lastIndex===at||!(m[2]||m[3]))throw new Error('cannot read corpus number '+text);
  const [n,d]=(m[2]??'1').split('/').map(Number),k={'*pi':1,pi:1,'*pi^2':2,'pi^2':2,'/pi':-1}[m[3]]??0;
  total+=(m[1]==='-'?-1:1)*(n/(d??1))*Math.PI**k;
 }
 return total;
}

function replay(doc,plc=false){
 const job=spawnSync(WORKER,plc?['--plc']:[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}

const near=(a,b,rel)=>Math.abs(a-b)<=rel*Math.max(1,Math.abs(b));

/** Every worker face matches exactly one expected face by surface kind, area and centroid, and the
 * volume holds. A reply face without a `surface` matches nothing: the kind is part of the
 * expectation, not an optional extra. */
function checkGeometry(doc,name){
 const expected=CORPUS.measures[name],reply=replay(doc);
 assert.ok(reply.ok,reply.refused);
 // Protocol 4: every body's faces, and the volume of all bodies together.
 const table=reply.bodies.flatMap(b=>b.face_table),volume=reply.bodies.reduce((v,b)=>v+b.measure.volume,0);
 const faces=Object.entries(expected.faces),planar=faces.every(([,f])=>f.surface==='plane');
 const rel=planar?TOL.planar_area_rel:TOL.curved_area_rel,abs=planar?TOL.planar_centroid_abs_mm:TOL.curved_centroid_abs_mm;
 assert.ok(near(volume,value(expected.volume_mm3),planar?TOL.planar_volume_rel:TOL.curved_volume_rel),
  `${name} volume ${volume} vs ${expected.volume_mm3}`);
 // The body structure as the corpus states it: each listed body with its volume, else one body.
 const vrel=planar?TOL.planar_volume_rel:TOL.curved_volume_rel;
 if(expected.bodies){
  assert.deepEqual(reply.bodies.map(b=>b.id).sort(),Object.keys(expected.bodies).sort(),`${name} bodies`);
  for(const b of reply.bodies)assert.ok(near(b.measure.volume,value(expected.bodies[b.id]),vrel),
   `${name} ${b.id} volume ${b.measure.volume} vs ${expected.bodies[b.id]}`);
 }
 else assert.equal(reply.bodies.length,1,`${name} is one body`);
 assert.equal(table.length,faces.length,`${name} face count`);
 const used=new Set();
 for(const f of table){
  const hits=faces.filter(([,e])=>f.surface===e.surface&&near(f.area_mm2,value(e.area_mm2),rel)
   &&e.centroid_mm.every((c,i)=>c===null||Math.abs(f.centroid_mm[i]-value(c))<=abs));
  assert.equal(hits.length,1,`${name}: face ${f.reference} (${f.surface}, ${f.area_mm2} mm² at ${f.centroid_mm}) matches ${hits.length} expected faces`);
  const label=hits[0][0];
  assert.ok(!used.has(label),`${name}: ${label} matched twice`);used.add(label);
  // The reference the corpus gives the face: its label, or none for a label starting with "?" (a
  // merged face or a piece of a split face), whose sources are then unresolved.
  if(!label.startsWith('?'))assert.equal(f.reference,label,`${name}: reference of ${label}`);
  else{
   assert.ok(f.reference==null,`${name}: ${label} has reference ${f.reference}`);
   if(reply.unresolved_sources)for(const src of f.sources??[])
    assert.ok(reply.unresolved_sources.includes(src),`${name}: source ${src} of ${label} is not unresolved`);
  }
 }
 if(expected.holes)checkHoles(name,expected,table,volume);
 VERIFIED.add(name);   // S17: this measure was verified through a real replay
 return reply;
}
const VERIFIED=new Set();

/** Each hole's diameter from its wall and from the volume it removes, at the corpus's tolerances.
 * From the wall: d = A_wall / (pi depth). From the volume: d = 2 sqrt((V_box - V) / (pi depth)),
 * with V the replayed volume and V_box the corpus volume plus this hole's exact removed volume (the
 * other holes stay removed, so each hole stands alone). The volume tolerance is the corpus's
 * expression evaluated with that V and V_box, so the error of V is bounded relative to the replayed
 * volume. With one hole this is the page's formula as written. */
function checkHoles(name,expected,table,volume){
 const holes=Object.entries(expected.holes);
 for(const [key,h] of holes){
  const d=value(h.diameter_mm),depth=value(h.depth_mm),wall=key.replace(/\/([^/]+)$/,'/wall/$1');
  const face=table.find(f=>f.reference===wall);
  assert.ok(face,`${name}: no face ${wall}`);
  const fromWall=face.area_mm2/(Math.PI*depth);
  assert.ok(Math.abs(fromWall-d)<=TOL.hole_diameter_from_wall_rel*d,`${name} ${key}: diameter from the wall ${fromWall} vs ${d}`);
  const V=volume,box=value(expected.volume_mm3)+value(h.removed_volume_mm3);
  const fromVolume=2*Math.sqrt((box-V)/(Math.PI*depth));
  const rel=Function('curved_volume_rel','V','V_box',`return ${TOL.hole_diameter_from_volume_rel}`)(TOL.curved_volume_rel,V,box);
  assert.ok(Math.abs(fromVolume-d)<=rel*d,`${name} ${key}: diameter from the volume ${fromVolume} vs ${d} (rel ${rel})`);
 }
}

/** The worker's meshing replay (--plc): it meshes, or refuses with the step's code, reason and,
 * when the step names one, face. A step with `plc` checks the PLC against that measure. */
function meshes(doc,step){
 const r=replay(doc,true);
 if(!step.code){assert.ok(r.ok,r.refused);if(step.plc)checkPlc(r,step.plc);return;}
 assert.deepEqual([r.ok,r.code,r.params?.reason],[false,step.code,step.reason],r.refused);
 if(step.face)assert.equal(r.params.face,step.face,r.refused);
}

/** A PLC version 2 (contract v6 section 8) against measure `name`. Every body's facets are closed
 * (each segment used twice, a contact facet counting for both bodies), each body's facets enclose
 * its exact volume (divergence theorem over the facets' area vectors, a hole traversed the other
 * way subtracting, a contact facet counted against its second body), and the tags are the measure's
 * faces (`?<body>/<n>` for those without a reference) that a contact does not cover wholly, plus
 * the contact tags. Planar models: each
 * face's facets add up to its exact area and the volume holds at the corpus's planar tolerances
 * (1e-9 relative), with a contact covering one face pair adding its area back. A model with curved
 * faces: their triangles are locked and listed in `curved` with a positive deviation, and the
 * volume holds within 2 x deviation x area of each body's curved facets; the chords of curved
 * edges change the areas of the faces they bound, so areas are not compared there. */
function checkPlc(r,name){
 const expected=CORPUS.measures[name],{plc}=r;
 assert.equal(plc.version,2,`${name}: PLC version`);
 assert.equal(plc.regions.length,r.bodies.length,`${name}: one region per body`);
 const V=plc.vertices_mm,add=(m,k,v)=>m.set(k,(m.get(k)??0)+v);
 const owners=t=>t.startsWith('~')?t.slice(1).split('|'):[t.replace(/^\?/,'').split('/')[0]];
 const deviation=new Map(plc.curved.map(c=>[c.tag,c.deviation_mm]));
 for(const i of plc.locked)assert.ok(deviation.get(plc.tags[i])>0,`${name}: locked ${plc.tags[i]} has a deviation`);
 const area=new Map(),volume=new Map(),slack=new Map(),uses=new Map();
 plc.facets.forEach((loops,i)=>{
  const A=[0,0,0];
  for(const loop of loops)loop.forEach((v,j)=>{const w=loop[(j+1)%loop.length],p=V[v],q=V[w];
   A[0]+=(p[1]*q[2]-p[2]*q[1])/2;A[1]+=(p[2]*q[0]-p[0]*q[2])/2;A[2]+=(p[0]*q[1]-p[1]*q[0])/2;
   for(const b of owners(plc.tags[i]))add(uses,`${b}:${Math.min(v,w)},${Math.max(v,w)}`,1);});
  const tag=plc.tags[i],p=V[loops[0][0]],flux=(p[0]*A[0]+p[1]*A[1]+p[2]*A[2])/3,a=Math.hypot(...A);
  add(area,tag.startsWith('?')?'?':tag,a);
  owners(tag).forEach((b,k)=>{add(volume,b,k===0?flux:-flux);add(slack,b,2*(deviation.get(tag)??0)*a);});
 });
 const open=[...uses].filter(([,n])=>n!==2).map(([k])=>k);
 assert.deepEqual(open,[],`${name}: segments not used by exactly two facets of their body`);
 const contacts=new Map(r.contacts.map(c=>[c.tag,c]));
 // a face that a contact covers wholly (exposed_area_mm2 0) has no facet of its own
 const covered=new Set(r.bodies.flatMap(b=>b.face_table.filter(f=>f.exposed_area_mm2===0).map(f=>f.reference)));
 const want=new Map();
 for(const [label,f] of Object.entries(expected.faces))if(!covered.has(label))add(want,label.startsWith('?')?'?':label,value(f.area_mm2));
 assert.deepEqual([...area.keys()].filter(t=>!contacts.has(t)).sort(),[...want.keys()].sort(),`${name}: PLC tags`);
 if(!deviation.size)for(const [tag,a] of want){
  let got=area.get(tag);
  for(const [t,c] of contacts)if(c.faces.length===1&&c.faces[0].includes(tag))got+=area.get(t);
  assert.ok(near(got,a,TOL.planar_area_rel),`${name}: facets of ${tag} ${got} mm² vs ${a}`);
 }
 const bodies=expected.bodies??{[r.bodies[0].id]:expected.volume_mm3};
 assert.deepEqual([...volume.keys()].sort(),Object.keys(bodies).sort(),`${name}: PLC bodies`);
 for(const [id,v] of Object.entries(bodies)){
  const exact=value(v),bound=slack.get(id)||TOL.planar_volume_rel*Math.max(1,exact);
  assert.ok(Math.abs(volume.get(id)-exact)<=bound,`${name}: ${id} encloses ${volume.get(id)} mm³ vs ${v} (bound ${bound})`);
 }
}

function fixture(name){
 const doc=CORPUS.fixtures[name];assert.ok(doc,'unknown fixture '+name);
 return K.readCadDocument(structuredClone(doc));
}

/** A document operation of a `refused` step or of the feature tree (workspace-cad-features.mjs). */
function act(doc,action){
 switch(action.op){
  // workplanes first (a sketch of the action may lie on one), then the commands
  case 'add_commands':return F.addCommands((action.workplanes??[]).reduce((d,w)=>F.addWorkplane(d,w).doc,doc),action.commands);
  case 'move_feature':return F.moveFeature(doc,action.feature,action.to);
  case 'delete_feature':return F.deleteFeature(doc,action.feature);
  case 'edit_feature':return F.editFeature(doc,action.feature,action.set);
  default:throw new Error('unknown wired action '+action.op);
 }
}

/**
 * The current form of a version 5 document, written out here from section 11 of cad_document_v6.md
 * and cad_document_v7.md and section 12 of cad_document_v10.md rather than taken from the reader: the
 * current `version`, `files` as [] after `next_id`, `materials`, `bodies` and `interfaces` as [] after
 * `commands`, and `studies` as [] after `conditions`, in the writer's key order; nothing else changes.
 * Stages 4, 5 and 6a changed the version that Studio reads into; the version 5 cases compare with this
 * exact form.
 */
function v5AsCurrent(doc){
 assert.equal(doc.version,5);
 const {format,name,unit,next_id,conditions,...rest}=structuredClone(doc);
 return {format,version:K.CAD_DOCUMENT_VERSION,name,unit,next_id,files:[],...rest,version:K.CAD_DOCUMENT_VERSION,materials:[],bodies:[],interfaces:[],conditions,studies:[]};
}

/** A case's own steps that need no starting fixture. */
const SPECIAL={
 // V1 (track C): every CAD file of the stage 2 corpus, opened in the version 5 reader and saved as
 // version 5, replays exactly as the file itself: the same measures, references, conditions and
 // unresolved items (the version 4 save of stage 2 replays as the file, stage 2 case O8)
 open_save_every_stage2_file(){
  const stage2=JSON.parse(fs.readFileSync(path.join(__dirname,'..','cad_face_tracking_cases.json'),'utf8'));
  const files=[...Object.entries(stage2.fixtures).filter(([,d])=>d.format==='openphysics-cad'),
   ...Object.entries(stage2.legacy_files).filter(([name])=>name!=='about')];
  for(const [name,file] of files){
   const saved=JSON.parse(M.writeModel3dSession(K.readCadDocument(structuredClone(file)))).document;
   assert.equal(saved.version,K.CAD_DOCUMENT_VERSION,name);
   const before=replay(file);assert.ok(before.ok,`${name}: ${before.refused}`);
   assert.deepEqual(replay(saved),before,name);
  }
  assert.ok(files.length>=8,'the stage 2 corpus has its files');
 },
 // V3: every version 5 fixture reads as exactly its current form (version 6 in stage 4, 7 since
 // stage 5; it read unchanged in stage 3) and saves the same text after reopening, twice
 save_reopen_every_v5_fixture(){
  let n=0;
  for(const [name,raw] of Object.entries(CORPUS.fixtures)){
   if(raw.version!==5)continue;
   const once=M.writeModel3dSession(K.readCadDocument(structuredClone(raw)));
   assert.equal(JSON.stringify(K.readCadDocument(structuredClone(raw))),JSON.stringify(v5AsCurrent(raw)),name);
   assert.equal(JSON.parse(once).document.version,K.CAD_DOCUMENT_VERSION,name);
   const again=M.writeModel3dSession(M.readModel3dSession(JSON.parse(once)).document);
   assert.equal(again,once,name);
   assert.equal(M.writeModel3dSession(M.readModel3dSession(JSON.parse(again)).document),once,name+': second round trip');
   n++;
  }
  assert.ok(n>=30,'the corpus has its version 5 fixtures');
 },
 // V6: a saved version 4 heat run keeps its embedded document byte for byte; reading it upgrades
 // only a copy in memory
 heat_record_keeps_embedded_version(step){
  const embedded=structuredClone(CORPUS.fixtures[step.embedded]),text=JSON.stringify(embedded);
  assert.equal(embedded.version,4);
  const faces=embedded.conditions.flatMap(c=>c.faces);
  const run={result:'cad-steady-heat-v1',run:'r1',mesh_key:'a'.repeat(64),document:embedded,settings:{h_mm:2,conductivity:10},
   mesh:{nodes:8,tetrahedra:6},maps:'not kept',values:{centre_k:310,centre_mm:[10,5,2.5],minimum_k:300,maximum_k:320,balance_w:0,
    outward_w:Object.fromEntries(faces.map(f=>[f,1]))}};
  assert.ok(R.isCadHeatRecord(run));
  const current=K.readCadDocument(structuredClone(embedded));
  const file=JSON.parse(M.writeModel3dSession(current,null,[run]));
  const back=M.readModel3dSession(file);
  assert.equal(back.document.version,K.CAD_DOCUMENT_VERSION);
  assert.equal(JSON.stringify(back.runs[0].document),text,'the run keeps its version 4 document');
  const upgraded=K.readCadDocument(back.runs[0].document);
  assert.equal(upgraded.version,K.CAD_DOCUMENT_VERSION);
  assert.equal(JSON.stringify(back.runs[0].document),text,'recomputing upgrades a copy only');
 },
};

/** Misplaced conditions counted by each case's check_conditions steps (Z1). */
const MISPLACED=new Map();

/** The document after `next` with the conditions of `doc` transferred through both replays. */
function transfer(doc,next){
 const before=replay({...doc,conditions:[]}),after=replay({...next,conditions:[]});
 assert.ok(before.ok,before.refused);assert.ok(after.ok,`${after.code}: ${after.refused}`);
 return X.transferRecorded(doc,before,next,after);
}

/** Steps on the current Studio functions (wired cases only). */
function apply(doc,step,c,history){
 if(Object.hasOwn(SPECIAL,step.op)){SPECIAL[step.op](step);return doc;}
  // edit_sketch add_points: N (track D): Studio adds a point typed in with its two coordinate
  // dimensions (the sketcher's addDimensionedPoint), so a sketch a feature uses stays fully
  // constrained; the points go on the 5 mm grid at the first free spots at least 6 mm from the others
 if(step.op==='edit_sketch'&&typeof step.add_points==='number'){
  const {op,sketch,add_points,...rest}=step;assert.deepEqual(rest,{},'edit_sketch add_points takes nothing else');
  let next=doc;
  for(let n=0;n<add_points;n++){
   const taken=next.commands.find(x=>x.id===sketch).points.map(p=>p.xy);
   const spot=[...Array(16)].flatMap((_,i)=>[...Array(16)].map((_,j)=>[5*(i+1),5*(j+1)])).sort((a,b)=>a[1]-b[1]||a[0]-b[0])
    .find(q=>taken.every(t=>Math.hypot(t[0]-q[0],t[1]-q[1])>=6));
   next=SK.addDimensionedPoint(next,sketch,spot);
  }
  return next;
 }
  // V5 (track D): the stored lengths and angles of a version 5 document, by the contract's list
  // (cad_document_v5.md section 3), each as [pointer, value]; independent of changeCadUnit
 if(['expect_unit_scaled','expect_round_trip','expect_replay_round_trip','unit_change_case'].includes(step.op))return unitStep(doc,step,c,history);
 // expect_command_ids: the IDs of the commands, in order (a deleted feature takes its sketch along)
 if(step.op==='expect_command_ids'){assert.deepEqual(doc.commands.map(x=>x.id),step.ids);return doc;}
 // undo_redo_all (track D): every step before it was one history entry; Undo walks back through every
 // earlier document byte for byte (next_id included) and Redo walks forward the same way
 if(step.op==='undo_redo_all'){
  const at=c.steps.indexOf(step);
  assert.equal(history.length,1+at,`each of the ${at} steps is one history entry`);
  const texts=[...history.items];
  for(let i=texts.length-1;i>=0;i--){assert.equal(history.text,texts[i]);assert.equal(JSON.stringify(history.doc),texts[i]);if(i)history.undo();}
  assert.ok(!history.canUndo);
  for(let i=1;i<texts.length;i++){history.redo();assert.equal(JSON.stringify(history.doc),texts[i]);}
  assert.ok(!history.canRedo);
  return JSON.parse(history.text);
 }
 if(STEPS.DOCUMENT_STEPS.has(step.op)){
  const next=STEPS.documentStep({D,F,K,M},CORPUS,{start:c.start,value,history,index:c.steps.indexOf(step)},doc,step);
  // Track C: a document step of a case with conditions carries them over by the change record of
  // both replays (contract v5 section 9; workspace-cad-changes.mjs transferRecorded). Undo and Redo
  // return a recorded state and carry nothing.
  return step.op!=='undo_redo_last'&&doc?.conditions?.length?transfer(doc,next):next;
 }
 switch(step.op){
  case 'draw_rectangle':return D.drawCadRectangle(doc,step.first,step.opposite);
  case 'extrude':return D.extrudeCad(doc,step.depth);
  case 'set_dimension':return D.editCad(doc,[[step.name,step.value]]);
  case 'set_depth':return D.editCad(doc,[],step.value);
  case 'check':checkGeometry(doc,step.geometry);return doc;
  case 'mesh':meshes(doc,step);return doc;
  case 'mesh_fixture':meshes(fixture(step.fixture),step);return doc;
  // The worker's per-sketch diagnostics (contract section 5), compared exactly: `free` as a set
  // (the contract gives it no order), conflicting and redundant in document order.
  case 'diagnostics':{const r=replay(doc);assert.ok(r.ok,r.refused);
   const unordered=d=>d&&{...d,free:[...d.free].sort()};
   assert.deepEqual(unordered(r.sketches[step.sketch]),unordered(step.expect));return doc;}
  // G9: Studio's explanation of a sketch's diagnostics, through the panel's own path (the reply's
  // `sketches` entry → sketchDiagnostics → cadDiagnostics). What the panel reads must equal the
  // registered expectation of the case that owns the fixture (G1, G4, G5); both languages then give
  // exactly that number of degrees of freedom and every expected free, conflicting and redundant ID;
  // the words come from those fields alone (the same text from a copy that holds only them, and
  // unchanged by any other key of the reply).
  case 'explain_diagnostics':{
   for(const name of step.fixtures){
    // the expectation of the corpus case that registers this fixture's diagnostics (G1, G4, G5)
    const owner=CORPUS.cases.find(k=>k.start===name&&k.steps?.some(x=>x.op==='diagnostics'&&x.sketch===step.sketch));
    assert.ok(owner,`${name}: no corpus case with its diagnostics`);
    const want=owner.steps.find(x=>x.op==='diagnostics'&&x.sketch===step.sketch).expect;
    const r=replay(fixture(name));assert.ok(r.ok,r.refused);
    const d=SK.sketchDiagnostics(r,step.sketch);assert.ok(d,`${name}: no diagnostics for ${step.sketch}`);
    const unordered=x=>({...x,free:[...x.free].sort()});
    const {sketch,...got}=d;
    assert.deepEqual(unordered(got),unordered(want),`${name}: the panel reads ${owner.id}'s diagnostics`);
    const text=W.cadDiagnostics(d),fields=r.sketches[step.sketch];
    // the number of degrees of freedom, read back exactly from each language
    const dofEn=/(\d+) degrees? of freedom left/.exec(text.en),dofKo=/자유도가 (\d+)개/.exec(text.ko);
    if(want.degrees_of_freedom){
     assert.equal(Number(dofEn?.[1]),want.degrees_of_freedom,text.en);assert.equal(Number(dofKo?.[1]),want.degrees_of_freedom,text.ko);
    }else{
     assert.equal(dofEn,null,text.en);assert.equal(dofKo,null,text.ko);
     assert.match(text.en,/No degrees of freedom left|fully constrained/);assert.match(text.ko,/남은 자유도가 없습니다|완전히 구속/);
    }
    for(const [lang,t] of Object.entries(text))
     for(const id of [...want.free,...want.conflicting,...want.redundant])assert.ok(t.includes(id),`${name} ${lang} names ${id}: ${t}`);
    assert.match(text.ko,/[가-힣]/);assert.notEqual(text.en,text.ko);
    assert.equal(/Conflicting/.test(text.en),want.conflicting.length>0);assert.equal(/충돌/.test(text.ko),want.conflicting.length>0);
    assert.equal(/Redundant/.test(text.en),want.redundant.length>0);assert.equal(/중복/.test(text.ko),want.redundant.length>0);
    const only={sketches:{[step.sketch]:{degrees_of_freedom:fields.degrees_of_freedom,free:fields.free,conflicting:fields.conflicting,redundant:fields.redundant}}};
    assert.deepEqual(W.cadDiagnostics(SK.sketchDiagnostics(only,step.sketch)),text);
    const noisy={...r,refused:'any sentence',sketches:{[step.sketch]:{...fields,note:'ignored'}}};
    assert.deepEqual(W.cadDiagnostics(SK.sketchDiagnostics(noisy,step.sketch)),text);
   }
   return doc;}
  // V4's "Also for" fixtures: the fixture opens and replays to its measures; saved and reopened
  // through the session file it has the same commands in the same order (the whole document is
  // unchanged) and replays to the same measures; every sketch's diagnostics are zero before and after.
  case 'reopen_fixture':{
   const opened=fixture(step.fixture),sketches=opened.commands.filter(c=>c.op==='sketch').map(c=>c.id);
   const zero={degrees_of_freedom:0,free:[],conflicting:[],redundant:[]};
   const diagnosed=d=>{const r=checkGeometry(d,step.geometry);return sketches.map(id=>r.sketches[id]);};
   assert.deepEqual(diagnosed(opened),sketches.map(()=>zero),`${step.fixture} diagnostics`);
   const back=M.readModel3dSession(JSON.parse(M.writeModel3dSession(opened))).document;
   assert.deepEqual(back.commands.map(c=>c.id),opened.commands.map(c=>c.id));
   assert.deepEqual(back,opened);
   assert.deepEqual(diagnosed(back),sketches.map(()=>zero),`${step.fixture} diagnostics after reopening`);
   return doc;}
  // Save and reopen through the session file; the document comes back unchanged.
  case 'save_reopen':{const back=M.readModel3dSession(JSON.parse(M.writeModel3dSession(doc))).document;
   assert.deepEqual(back,doc);return back;}
  case 'refused':{
   // The operation is refused with its code, path and params, and the document and the history are
   // unchanged. As in stage 2's history cases, the action runs on the document of a Studio history
   // (Model3dHistory) and a document it returns is recorded there, so an operation that returned
   // instead of refusing would add an entry and fail. Studio's own entry point for feature tree
   // edits, and the selection half of `unchanged`, are track D's (R15).
   const before=JSON.stringify(doc),history=new H.Model3dHistory(doc,undefined,C.OPEN_LABEL);
   const kept={text:history.text,length:history.length};
   let refusal=null;
   try{
    const next=act(JSON.parse(history.text),step.action);
    // A document the reader accepts goes to the worker, as Studio's edit does (transferThroughEdit
    // replays it without conditions): only a document that replays is recorded (track C).
    const r=replay({...next,conditions:[]});
    if(r.ok)history.record(next);
    else refusal={worker:true,code:r.code,path:r.path,params:r.params,message:r.refused};
   }catch(e){refusal=e;}
   if(step.unchanged?.includes('history'))assert.deepEqual({text:history.text,length:history.length},kept,'the history is unchanged');
   if(step.unchanged?.includes('document'))assert.equal(JSON.stringify(doc),before);
   assert.ok(refusal,`${step.action.op} was not refused`);
   assert.ok(refusal.worker||refusal instanceof K.CadDocumentError,refusal.message);
   assert.equal(refusal.code,step.code,refusal.message);
   if(step.path!==undefined)assert.equal(refusal.path,step.path);
   if(step.params!==undefined)assert.deepEqual(refusal.params,step.params);
   return doc;}
  // Track C: conditions (contract v4 section 6 and v5 section 9).
  case 'set_condition':return V.applyTemperature(doc,step.faces,step.kelvin);
  case 'check_conditions':{
   const got=(doc.conditions??[]).map(x=>({kelvin:x.kelvin,faces:x.faces,unresolved:x.unresolved}));
   // a condition on a face the transfer rule does not give it: a face of `got` outside the
   // expected faces of the condition with the same value
   const misplaced=got.reduce((n,g)=>n+g.faces.filter(f=>!step.conditions.find(e=>e.kelvin===g.kelvin)?.faces.includes(f)).length,0);
   MISPLACED.set(c.id,(MISPLACED.get(c.id)??0)+misplaced);
   assert.equal(misplaced,step.misplaced??0,'misplaced conditions');
   assert.deepEqual(got,step.conditions);
   assert.ok(!JSON.stringify(doc).includes('"?'),'an unnamed successor reached the document');
   return doc;}
  case 'check_body_count':{const r=replay(doc);assert.ok(r.ok,r.refused);assert.equal(r.bodies.length,step.bodies);return doc;}
  case 'open':return K.readCadDocument(doc);
  // V2: a version 5 fixture is compared in its exact current form, the version Studio reads into
  // (6 since stage 4, 7 since stage 5a, 8 since stage 5b; section 11 of versions 6 and 7, section 9 of 8)
  case 'compare_document':{const expected=CORPUS.fixtures[step.with];
   assert.equal(JSON.stringify(doc),JSON.stringify(expected.version===5?v5AsCurrent(expected):expected));return doc;}
  default:throw new Error('unknown wired op '+step.op);
 }
}


/** A case's document after its start fixture, with the Studio history the runner records in. */
function begin(c){
 const doc=c.start===undefined?null:fixture(c.start);
 return {doc,history:new H.Model3dHistory(doc??{},undefined,C.OPEN_LABEL)};
}

/**
 * R15 (track D): the refusals of the listed cases done through Studio's own edit path. Each case runs
 * its steps as usual; at each `refused` step, with a face of the model on screen selected, the action
 * is done as the panel does it: the feature list operation (a document refusal is shown and nothing is
 * applied), else Studio's one entry point runCadEdit (transfer of conditions, replay, record) with the
 * worker. The refusal's code (and path) must be the case's; the history (text and length), the
 * document text, the selection and the model on screen must be unchanged; and the panel's words for
 * the refusal must exist in English and Korean, built from code, params and path (naming the command
 * or workplane at the path).
 */
async function studioRefusals(step){
 let count=0;
 for(const id of step.cases){
  const c=CORPUS.cases.find(k=>k.id===id);assert.ok(c,'no case '+id);
  let {doc,history}=begin(c);
  for(const s of c.steps){
   if(s.op!=='refused'){doc=stepOf(c,doc,s,history);continue;}
   await studioRefusal(id,doc,s,history);count++;
  }
 }
 assert.ok(count>=step.cases.length,'every listed case has a refusal');
}

/** One refused step done through Studio with a face selected (see studioRefusals). */
async function studioRefusal(id,doc,s,history){
 const shown=replay(doc);assert.ok(shown.ok,`${id}: the model on screen replays`);
 const shownText=JSON.stringify(shown);
 const first=(shown.bodies??[]).flatMap(b=>b.face_table).find(f=>f.reference);
 const selection={faces:first?[first.reference]:[],camera:'iso'},kept=JSON.stringify(selection);
 const before={text:history.text,length:history.length},docText=JSON.stringify(doc);
 let refusal=null,candidate=null;
 try{candidate=act(JSON.parse(history.text),s.action);}catch(e){refusal={code:e.code,path:e.path,params:e.params};}
 if(!refusal){
  const out=await T.runCadEdit({history,doc,reply:shown,request:(_,body)=>replay(body.doc)},candidate);
  assert.equal(out.status,'refused',`${id}: ${s.action.op} was ${out.status}`);
  refusal={code:out.code,path:out.path,params:out.params};
 }
 assert.equal(refusal.code,s.code,`${id}: ${JSON.stringify(refusal)}`);
 if(s.path!==undefined)assert.equal(refusal.path,s.path,id);
 assert.deepEqual({text:history.text,length:history.length},before,`${id}: the history is unchanged`);
 assert.equal(JSON.stringify(doc),docText,`${id}: the document is unchanged`);
 // the same face, by reference, is selected before and after, and the model on screen still shows it
 assert.equal(JSON.stringify(selection),kept,`${id}: the selection is unchanged`);
 assert.equal(JSON.stringify(shown),shownText,`${id}: the model on screen is kept`);
 if(first)assert.ok((shown.bodies??[]).some(b=>b.face_table.some(f=>f.reference===selection.faces[0])),`${id}: the selected face ${first.reference} is still shown`);
 const words=W.cadRefusal(refusal,doc);
 assert.ok(words,`${id}: ${refusal.code} has words`);
 assert.match(words.ko,/[가-힣]/,id);assert.notEqual(words.en,words.ko,id);
 const at=/^\/commands\/(\d+)/.exec(refusal.path??'');
 const named=at&&doc.commands[Number(at[1])]?.id;
 if(named)assert.ok(words.en.includes(named)&&words.ko.includes(named),`${id}: the words name ${named}: ${words.en}`);
}

/**
 * A face drag of `mm` millimetres along the face's normal through Studio's gesture binding
 * (bindProjectedPull with the version 5 drag cadPull5), with synthetic pointer and key events, as the
 * CAD view runs it: the picked face is the display face whose first name is `face`; one pixel is
 * 0.1 mm along the normal. Returns the documents the gesture finished with, the feedback lines and the
 * previews; Esc before the release cancels.
 */
function gestureDrag(doc,reply,face,mm,{escape=false}={}){
 const faces=reply.bodies.flatMap(b=>b.face_table).map((f,i)=>({id:i,names:f.reference?[f.reference]:[]}));
 const index=faces.findIndex(f=>f.names[0]===face);
 assert.ok(index>=0,`${face} is not a face of the model`);
 const canvas=new EventTarget();let captured=null;
 Object.assign(canvas,{hasPointerCapture:id=>captured===id,setPointerCapture:id=>{captured=id;},releasePointerCapture:()=>{captured=null;},
  classList:{add(){},remove(){}},focus(){},getBoundingClientRect:()=>({left:0,top:0})});
 const previews=[],feedback=[],finished=[];
 const viewer={canvas,view:{faces,metres_per_unit:10},pickAt:()=>index,select(){},onPick(){},previewSolid:x=>previews.push(x),
  frame:()=>({x:[1,0,0],y:[0,1,0],height:1,halfHeight:0.5})};
 const context={document:doc,reply,word:en=>en,drafts:new Map()};
 P.bindProjectedPull(viewer,()=>context,G.cadPull5,t=>feedback.push(t),next=>finished.push(next),'Face edit cancelled.');
 const fire=(type,props={})=>{const e=new Event(type);Object.assign(e,{pointerId:1,button:0,isPrimary:true,shiftKey:false,clientX:0,clientY:0},props);canvas.dispatchEvent(e);};
 // the screen direction the binding projects the normal on: x for a normal with an x part, else up
 let normal=null;try{normal=G.cadPull5(context,faces[index]).normal;}catch{/* a refused face starts no drag */}
 const alongX=normal&&Math.abs(normal[0])>0.15,pixels=Math.round(mm*10),sign=alongX?Math.sign(normal[0]):1;
 const at=i=>alongX?{clientX:sign*i}:{clientY:-i};
 fire('pointerdown');
 for(let i=1;i<=pixels;i++)fire('pointermove',at(i));
 if(escape)fire('keydown',{key:'Escape'});
 fire('pointerup',at(pixels));
 return {finished,feedback,previews};
}

/** The document with one stored value set: a feature's depth or a sketch dimension ("sketch1/width"). */
function withValue(doc,{face,depth,dimension,value}){
 const next=structuredClone(doc);
 if(depth!==undefined)next.commands.find(c=>c.id===face.split('/')[1]).depth=depth;
 else{const [sketch,id]=dimension.split('/');next.commands.find(c=>c.id===sketch).constraints.find(r=>r.id===id).value=value;}
 return next;
}

/** Track D's drag steps (D1-D5): the gesture, then Studio's entry point for the edit it finishes. */
async function dragStep(doc,s,history){
 if(s.op==='drag_face'||s.op==='drag_escape'){
  const k=K.CAD_UNITS[doc.unit];
  const reply=replay(doc);assert.ok(reply.ok,reply.refused);
  const current=s.depth!==undefined?doc.commands.find(c=>c.id===s.face.split('/')[1]).depth
   :doc.commands.find(c=>c.id===s.dimension.split('/')[0]).constraints.find(r=>r.id===s.dimension.split('/')[1]).value;
  const target=s.depth??s.value,kept={text:history.text,length:history.length};
  const g=gestureDrag(doc,reply,s.face,(target-current)*k,{escape:s.op==='drag_escape'});
  assert.ok(g.previews.length,'the drag started');
  if(s.op==='drag_escape'){
   assert.deepEqual(g.finished,[],'Esc records nothing');assert.equal(g.previews.at(-1),null,'Esc clears the preview');
   assert.equal(g.feedback.at(-1),'Face edit cancelled.');
   assert.deepEqual({text:history.text,length:history.length},kept,'the history is unchanged');
   return doc;
  }
  assert.equal(g.finished.length,1,'one edit on release');
  // exactly the one stored value changes
  assert.deepEqual(g.finished[0],withValue(doc,s));
  const out=await T.runCadEdit({history,doc,reply,request:(_,body)=>replay(body.doc)},g.finished[0]);
  assert.equal(out.status,'recorded',out.refused);
  assert.equal(history.length,kept.length+1,'one history entry');
  return out.doc;
 }
 if(s.op==='drag_refused'){
  const start=fixture(s.fixture),reply=replay(start);assert.ok(reply.ok,reply.refused);
  const history=new H.Model3dHistory(start,undefined,C.OPEN_LABEL),kept=history.text,text=JSON.stringify(start);
  const g=gestureDrag(start,reply,s.face,1);
  assert.deepEqual([g.finished,g.previews],[[],[]],'no drag starts');
  assert.equal(history.text,kept);assert.equal(history.length,1);assert.equal(JSON.stringify(start),text);
  let refusal=null;try{G.faceDragTarget(start,s.face);}catch(e){refusal=e;}
  assert.ok(refusal?.params?.instead?.length,`${s.face}: the refusal names a dimension to edit`);
  for(const d of refusal.params.instead)assert.ok(g.feedback.at(-1).includes(`${d.owner} ${d.id}`),g.feedback.at(-1));
  const words=G.dragRefusalText(refusal.params);
  for(const d of refusal.params.instead)assert.ok(words.ko.includes(`${d.owner} ${d.id}`)&&/[가-힣]/.test(words.ko),words.ko);
  if(s.names)assert.ok(g.feedback.at(-1).includes(s.names),g.feedback.at(-1));
  return doc;
 }
}
const DRAG_STEPS=new Set(['drag_face','drag_escape','drag_refused']);

/** Lengths and angles of a version 5 document by contract section 3: {lengths: [[ptr, v]], angles: [[ptr, v]]}. */
function storedMeasures(doc){
 const lengths=[],angles=[];
 doc.workplanes.forEach((w,i)=>{
  if(w.origin)w.origin.forEach((v,j)=>lengths.push([`/workplanes/${i}/origin/${j}`,v]));
  if(typeof w.offset==='number')lengths.push([`/workplanes/${i}/offset`,w.offset]);
 });
 doc.commands.forEach((c,i)=>{
  const at=`/commands/${i}`;
  if(c.op==='sketch'){
   c.points.forEach((p,j)=>p.xy.forEach((v,k)=>lengths.push([`${at}/points/${j}/xy/${k}`,v])));
   (c.circles??[]).forEach((x,j)=>lengths.push([`${at}/circles/${j}/r`,x.r]));
   c.constraints.forEach((r,j)=>{
    if(['length','coordinate','distance','radius','diameter'].includes(r.kind))lengths.push([`${at}/constraints/${j}/value`,r.value]);
    if(r.kind==='angle')angles.push([`${at}/constraints/${j}/value`,r.value]);
   });
  }
  if(c.op==='extrude')lengths.push([`${at}/depth`,c.depth]);
  if(c.op==='hole'){lengths.push([`${at}/diameter`,c.diameter]);if(typeof c.depth==='number')lengths.push([`${at}/depth`,c.depth]);}
  if(c.op==='revolve')angles.push([`${at}/angle`,c.angle]);
 });
 return {lengths,angles};
}
const ulps=(a,b)=>Math.abs(a-b)/Math.max(Number.MIN_VALUE,Number.EPSILON*Math.max(Math.abs(a),Math.abs(b)));

/** One unit change checked against the document before it: every length times the exact ratio, angles as they were. */
function checkScaled(before,after){
 assert.notEqual(before.unit,after.unit,'a unit change');
 const k=K.CAD_UNITS[before.unit]/K.CAD_UNITS[after.unit],b=storedMeasures(before),a=storedMeasures(after);
 assert.deepEqual(a.lengths.map(x=>x[0]),b.lengths.map(x=>x[0]),'the same length fields');
 assert.ok(b.lengths.length>0,'the document has lengths');
 b.lengths.forEach(([ptr,v],i)=>{const got=a.lengths[i][1],want=v*k;
  assert.ok(want===got||ulps(got,want)<=2,`${ptr}: ${v} ${before.unit} → ${got} ${after.unit}, expected ${want}`);});
 assert.deepEqual(a.angles,b.angles,'angles are unchanged');
 return b.lengths.length;
}

/** After a round trip of units: every length back to the reference document's within unit_change_rel. */
function checkRoundTrip(doc,reference){
 assert.equal(doc.unit,reference.unit);
 const a=storedMeasures(doc),b=storedMeasures(reference),rel=CORPUS.tolerances.unit_change_rel;
 b.lengths.forEach(([ptr,v],i)=>assert.ok(Math.abs(a.lengths[i][1]-v)<=rel*Math.max(1,Math.abs(v)),`${ptr}: ${a.lengths[i][1]} vs ${v}`));
 assert.deepEqual(a.angles,b.angles);
}

/**
 * The replayed geometry of two documents compared within unit_change_rel·max(1, |x|) (as stage 2's N2):
 * total and per-body volume, and every face's area and centroid matched by reference.
 */
function sameReplay(a,b,what){
 const ra=replay(a),rb=replay(b),rel=CORPUS.tolerances.unit_change_rel;
 assert.ok(ra.ok&&rb.ok,`${what}: both replay`);
 const close=(x,y,label)=>assert.ok(Math.abs(x-y)<=rel*Math.max(1,Math.abs(y)),`${what} ${label}: ${x} vs ${y} (rel ${Math.abs(x-y)/Math.max(1,Math.abs(y))})`);
 const vol=r=>r.bodies.reduce((v,x)=>v+x.measure.volume,0);
 close(vol(ra),vol(rb),'volume');
 assert.deepEqual(ra.bodies.map(x=>x.id),rb.bodies.map(x=>x.id),`${what} bodies`);
 ra.bodies.forEach((x,i)=>close(x.measure.volume,rb.bodies[i].measure.volume,`${x.id} volume`));
 const faces=r=>new Map(r.bodies.flatMap(x=>x.face_table).map(f=>[f.reference,f]));
 const fa=faces(ra),fb=faces(rb);
 assert.ok(![...fb.keys()].includes(null)&&![...fb.keys()].includes(undefined),`${what}: every face has a reference`);
 assert.deepEqual([...fa.keys()].sort(),[...fb.keys()].sort(),`${what} face references`);
 for(const [ref,f] of fb){
  const g=fa.get(ref);close(g.area_mm2,f.area_mm2,`${ref} area`);
  f.centroid_mm.forEach((v,i)=>close(g.centroid_mm[i],v,`${ref} centroid ${'xyz'[i]}`));
 }
 return fb.size;
}

function unitStep(doc,step,c,history){
 if(step.op==='expect_unit_scaled'){checkScaled(JSON.parse(history.items[history.at-1]),doc);return doc;}
 if(step.op==='expect_round_trip'){checkRoundTrip(doc,CORPUS.fixtures[step.with]);return doc;}
 if(step.op==='expect_replay_round_trip'){sameReplay(doc,CORPUS.fixtures[step.with],step.with);return doc;}
 // unit_change_case: the same checks on another fixture: its geometry, each unit change one undo step
 // scaling every length exactly, the round trip within unit_change_rel and the geometry again
 const start=fixture(step.fixture),h=new H.Model3dHistory(start,undefined,C.OPEN_LABEL);
 checkGeometry(start,step.geometry);
 let d=start;
 for(const unit of step.units){
  const next=D.changeCadUnit(d,unit);checkScaled(d,next);
  const length=h.length;assert.ok(h.record(next));assert.equal(h.length,length+1,'one undo step');
  assert.equal(JSON.stringify(h.undo()),JSON.stringify(d));assert.equal(JSON.stringify(h.redo()),JSON.stringify(next));
  d=next;
 }
 checkRoundTrip(d,start);sameReplay(d,start,step.fixture);checkGeometry(d,step.geometry);
 return doc;
}

/**
 * G10 (track D): lines drawn with the sketcher's own snap and edit functions (snapPoint, axisSnap,
 * addLine) on a new sketch, each recorded through Studio's entry point runCadEdit with the worker.
 * A grid snap writes coordinates only; a snap onto a point writes one coincident, onto a curve one
 * point_on, onto a line's midpoint one midpoint, onto the horizontal one horizontal - each in the same
 * history entry as its line, and Undo takes the line and its constraint back byte-identically.
 */
async function snapDraws(s){
 const start=fixture(s.fixture),history=new H.Model3dHistory(start,undefined,C.OPEN_LABEL);
 const request=(_,body)=>replay(body.doc);
 const record=async next=>{const out=await T.runCadEdit({history,doc:JSON.parse(history.text),reply:replay(JSON.parse(history.text)),request},next);
  assert.equal(out.status,'recorded',out.refused);return out.doc;};
 let doc=await record(F.addSketch(start,{plane:'XY'}).doc);
 const id=doc.commands.at(-1).id,sketch=()=>doc.commands.find(c=>c.id===id),tol=0.5,grid=1;
 const at=p=>{const hit=SK.snapPoint(sketch(),new Map(),p,tol,grid);return {xy:hit.xy,snap:hit};};
 // a grid line: coordinates only
 const before0=sketch().constraints.length;
 doc=await record(SK.addLine(doc,id,at([0.2,-0.3]),at([20.4,0.3])));
 assert.equal(sketch().constraints.length,before0,'a grid snap writes no constraint');
 assert.deepEqual(sketch().points.slice(-2).map(p=>p.xy),[[0,0],[20,0]],'a grid snap sets the coordinates');
 const base=sketch().lines.at(-1);
 for(const [what,from,to,want,axis] of [
   ['point',[0,10],[20.2,0.1],r=>r.kind==='coincident'&&r.points[0]===base.end,null],
   ['curve',[5,10],[5,0.2],r=>r.kind==='point_on'&&r.curve===base.id,null],
   ['midpoint',[10,15],[10.1,0.2],r=>r.kind==='midpoint'&&r.line===base.id,null],
   ['horizontal',[30,7],[40,7.3],r=>r.kind==='horizontal',true]]){
  const kept={text:history.text,length:history.length};
  let a=at(from),b=at(to);
  assert.equal(a.snap.kind,'grid',`${what}: the start is on the grid`);
  if(axis){const ax=SK.axisSnap(a.xy,b.xy,tol);assert.equal(ax?.kind,'horizontal');b={xy:ax.xy,snap:{kind:'grid',xy:ax.xy}};}
  else assert.equal(b.snap.kind,what,`${what}: the end snaps`);
  doc=await record(SK.addLine(doc,id,a,b,{axis:axis?'horizontal':null}));
  assert.equal(history.length,kept.length+1,`${what}: one history entry`);
  const added=sketch().constraints.slice(-1),line=sketch().lines.at(-1);
  assert.equal(sketch().constraints.length,JSON.parse(kept.text).commands.find(c=>c.id===id).constraints.length+1,`${what}: one constraint`);
  assert.ok(want(added[0]),`${what}: ${JSON.stringify(added[0])}`);
  if(axis)assert.equal(added[0].line,line.id,'the horizontal constraint is on the drawn line');
  else assert.ok([added[0].point,...(added[0].points??[])].includes(line.end),'the constraint holds the drawn end');
  // Undo removes the line and its constraint together; Redo brings both back
  history.undo();assert.equal(history.text,kept.text,`${what}: Undo is byte-identical`);
  history.redo();assert.equal(JSON.stringify(history.doc),JSON.stringify(doc));
 }
}

/**
 * Z1 (track D): every check_conditions step of every case of the corpus, run with the case's steps
 * before it (and none after the last), here in Node, including the cases whose later heat steps run
 * in pytest (M7): the conditions on a face the transfer rule does not give it, summed, are zero.
 * Every case with a check_conditions step must run: a case that cannot is a failure, not a skip.
 */
async function misplacedTotal(){
 const checked=CORPUS.cases.filter(k=>(k.steps??[]).some(x=>x.op==='check_conditions'));
 assert.ok(checked.length>0);
 let steps=0;
 for(const k of checked){
  assert.equal(k.status,'wired',`${k.id} has a check_conditions step but is not wired`);
  const last=k.steps.map(x=>x.op).lastIndexOf('check_conditions');
  const ops=k.steps.slice(0,last+1).map(x=>x.op);
  assert.ok(!ops.includes('heat')&&!ops.includes('save_heat_record'),`${k.id}: a heat step comes before its conditions`);
  MISPLACED.delete(k.id);
  let {doc,history}=begin(k);
  for(const x of k.steps.slice(0,last+1))doc=await step(k,doc,x,history);
  steps+=ops.filter(o=>o==='check_conditions').length;
  assert.ok(MISPLACED.has(k.id),`${k.id}: its conditions were checked`);
 }
 const total=checked.reduce((n,k)=>n+MISPLACED.get(k.id),0);
 assert.equal(total,0,'conditions on a face the transfer rule does not give them');
 assert.equal(steps,checked.reduce((n,k)=>n+k.steps.filter(x=>x.op==='check_conditions').length,0));
}

/**
 * S17 (track D): every solid of the corpus (every key of `measures`) is verified through a real
 * replay by checkGeometry, which asserts the face count, a one-to-one match of every face by surface
 * kind, area and centroid (so the counts per surface kind are the measures'), the volume, the bodies
 * and the references. For each measure the first wired case that names it is run, up to the last
 * step that names one, in Node. In a case that runs in pytest (`runner`), the heat and
 * save_heat_record steps are passed over: there they never change the document
 * (test_studio_cad_parametric_heat.py keeps it), and pytest checks them. A heat step in any other case
 * fails, as an unknown step.
 */
async function everyMeasureChecked(){
 const names=Object.keys(CORPUS.measures),owners=new Map();
 for(const name of names){
  const owner=CORPUS.cases.find(k=>k.status==='wired'&&k.id!=='S17'&&(k.steps??[]).some(x=>JSON.stringify(x).includes(`"${name}"`)));
  assert.ok(owner,`no wired case checks ${name}`);
  if(!owners.has(owner))owners.set(owner,[]);
  owners.get(owner).push(name);
 }
 VERIFIED.clear();
 for(const [k,wanted] of owners){
  const last=Math.max(...k.steps.map((x,i)=>wanted.some(n=>JSON.stringify(x).includes(`"${n}"`))?i:-1));
  let {doc,history}=begin(k);
  for(const x of k.steps.slice(0,last+1)){
   if(k.runner&&(x.op==='heat'||x.op==='save_heat_record'))continue;
   doc=await step(k,doc,x,history);
  }
 }
 const missing=names.filter(n=>!VERIFIED.has(n));
 assert.deepEqual(missing,[],'every measure verified through a replay');
 return {measures:names.length,cases:owners.size};
}

/** One step of case `c`: the next document, recorded in `history` when it changed. */
function step(c,doc,s,history){
 if(s.op==='studio_refusals')return studioRefusals(s).then(()=>doc);
 // a refused step whose `unchanged` names the selection is also done through Studio (track D): the
 // document-side check of the runner first, then the same action through the panel's path
 if(s.op==='refused'&&s.unchanged?.includes('selection')){
  const after=stepOf(c,doc,s,history);
  return studioRefusal(c.id,doc,s,history).then(()=>after);
 }
 if(DRAG_STEPS.has(s.op))return dragStep(doc,s,history);
 // A case that walks its whole history (undo_redo_all, U1) has every editing step recorded by Studio:
 // the step's document goes through Studio's edit entry point runCadEdit (transfer, replay, record),
 // the runner records nothing itself, and Studio must have added exactly one entry
 if(c.steps.some(x=>x.op==='undo_redo_all')&&s.op!=='undo_redo_all')return studioEdit(c,doc,s,history);
 if(s.op==='snap_draws')return snapDraws(s).then(()=>doc);
 if(s.op==='misplaced_total')return misplacedTotal().then(()=>doc);
 if(s.op==='every_measure_checked')return everyMeasureChecked().then(()=>doc);
 return stepOf(c,doc,s,history);
}
async function studioEdit(c,doc,s,history){
 // the document step itself (track A resolves and remembers added_by_step, keyed by this history)
 const next=apply(doc,s,c,history);
 if(!next||JSON.stringify(next)===history.text)return next;
 const length=history.length;
 const out=await T.runCadEdit({history,doc,reply:replay(doc),request:(_,body)=>replay(body.doc)},next);
 assert.equal(out.status,'recorded',`${c.id} ${s.op}: ${out.refused??out.status}`);
 assert.equal(history.length,length+1,`${c.id} ${s.op}: Studio records exactly one entry`);
 return out.doc;
}
const ASYNC_STEPS=new Set(['studio_refusals','snap_draws','misplaced_total','every_measure_checked',...DRAG_STEPS]);   // and a refused step with selection
function stepOf(c,doc,s,history){
 const next=apply(doc,s,c,history);
 // only the steps listed in ASYNC_STEPS may be asynchronous, and step() returns their promise for the
 // runner to await: a promise from any other step would let a failing check pass unseen
 if(typeof next?.then==='function')throw new Error(`step ${s.op} returned a promise outside ASYNC_STEPS`);
 if(next&&JSON.stringify(next)!==history.text&&s.op!=='undo_redo_last')history.record(next);
 return next;
}

module.exports={STATIC,CORPUS,WORKER,load,begin,step,replay,fixture};
