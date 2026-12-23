// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The document-side steps of the CAD stage 3 corpus (cad_parametric_cases.json): the steps that
// change or check the document only, run with the Studio document functions
// (workspace-cad-document.mjs, workspace-cad-features.mjs, workspace-cad-schema.mjs and the 3D
// session file). Steps that need the worker (check, diagnostics, mesh, heat), the change record
// (set_condition, check_conditions) or Studio's own editing (drag, undo, selection) belong to the
// runner of the track that wires them. Shared by studio_cad_parametric.cjs and studio_cad_features.cjs.
const assert=require('node:assert/strict');

/** The step names this module runs. */
const DOCUMENT_STEPS=new Set(['build_from_blank','edit_dimensions','edit_feature','add_commands','move_feature','delete_feature',
 'add_sketch','add_feature','edit_sketch','change_plane','unit_change','unit_round_trip','expect_document_values','undo_redo_last']);
// save_reopen is the worker's runner step (studio_cad_parametric.cjs); it is not made twice.

/**
 * The keys each document step accepts besides `op` (and the descriptive `note`). Any other key is an
 * error, so a misspelled key is never ignored silently.
 */
const KINDS=['points','lines','arcs','circles','constraints'];
const STEP_KEYS={build_from_blank:[],edit_dimensions:['values'],edit_feature:['feature','set'],add_commands:['commands'],
 move_feature:['feature','to'],delete_feature:['feature'],add_sketch:['like','on_face','offset'],add_feature:['like'],
 edit_sketch:['sketch','plane',...KINDS.flatMap(k=>['add_'+k,'remove_'+k])],change_plane:['sketch','plane'],
 unit_change:['unit'],unit_round_trip:['units'],expect_document_values:['values'],undo_redo_last:[]};

/** The integer suffix of an ID, as next_id counts it (version 4 contract section 2). */
const suffix=id=>{const m=/(\d+)$/.exec(id),k=m?Number(m[1]):0;return k<Number.MAX_SAFE_INTEGER?k:0;};
/** Every entity ID of a document, as the reader counts them. */
function allIds(doc){
 const out=[...doc.workplanes.map(w=>w.id),...doc.conditions.map(c=>c.id)];
 for(const c of doc.commands){
  out.push(c.id);
  if(c.op==='sketch')for(const k of ['points','lines','arcs','circles','constraints'])out.push(...c[k].map(x=>x.id));
  if(c.op==='split_side')out.push(...c.children);
  if((c.op==='extrude'||c.op==='revolve')&&c.operation==='new')out.push(c.body);
 }
 return out;
}
/** next_id gives no ID that the document already has: it exceeds every integer suffix. */
function nextIdIsFresh(doc,what){
 const top=Math.max(0,...allIds(doc).map(suffix));
 assert.ok(doc.next_id>top,`${what}: next_id ${doc.next_id} does not exceed the suffix ${top}`);
}

/** A JSON pointer's value in a document. */
const at=(doc,pointer)=>pointer.split('/').slice(1).reduce((o,k)=>o?.[k.replaceAll('~1','/').replaceAll('~0','~')],doc);

/**
 * Run one document step. `m` holds the modules {D, F, K, M}, `corpus` the parsed corpus, `start`
 * the case's start fixture name, `value` the corpus number reader and `history` the Studio history
 * (Model3dHistory) in which the runner records each step that changes the document. Returns the
 * next document.
 */
/**
 * The command IDs that add_sketch and add_feature steps returned, by step index, per case run (keyed
 * by its history). A later step names such a command as {"added_by_step": i}, since its ID comes
 * from next_id and so depends on what Studio allocated before it.
 */
const ADDED=new WeakMap();
const addedIn=history=>{assert.ok(history,'added_by_step needs the case history');if(!ADDED.has(history))ADDED.set(history,new Map());return ADDED.get(history);};
function resolveAdded(step,history){
 const out={...step};
 for(const [key,v] of Object.entries(step)){
  if(v===null||typeof v!=='object'||Array.isArray(v)||!Object.hasOwn(v,'added_by_step'))continue;
  assert.deepEqual(Object.keys(v),['added_by_step'],`${step.op}.${key}`);
  const id=addedIn(history).get(v.added_by_step);
  assert.ok(typeof id==='string',`${step.op}.${key}: step ${v.added_by_step} added no sketch or feature`);
  out[key]=id;
 }
 return out;
}

function documentStep(m,corpus,{start,value,history,index},doc,given){
 const {D,F,K,M}=m,step=resolveAdded(given,history);
 // the step index under which an add step records the ID it got
 const remember=made=>{if(index!==undefined&&history)addedIn(history).set(index,made.id);return made.doc;};
 for(const key of Object.keys(step))
  if(key!=='op'&&key!=='note'&&!STEP_KEYS[step.op]?.includes(key))throw new Error(`${step.op} has no key ${JSON.stringify(key)}`);
 const like=ref=>{const [name,id]=ref.split('/');const c=corpus.fixtures[name].commands.find(x=>x.id===id);assert.ok(c,'unknown command '+ref);return structuredClone(c);};
 switch(step.op){
  case 'build_from_blank':{
   const target=K.readCadDocument(structuredClone(corpus.fixtures[start]));
   const built=F.rebuildFromBlank(target);
   assert.equal(JSON.stringify(built),JSON.stringify(target),start);
   nextIdIsFresh(built,start);
   return built;}
  case 'edit_dimensions':return D.editDimensions(doc,step.values);
  case 'edit_feature':return F.editFeature(doc,step.feature,step.set);
  case 'add_commands':return F.addCommands(doc,step.commands);
  case 'move_feature':return F.moveFeature(doc,step.feature,step.to);
  case 'delete_feature':return F.deleteFeature(doc,step.feature);
  case 'add_sketch':{
   // a sketch like a fixture's: its ID, and each entity ID that next_id gives at that point, from
   // next_id (the rule of rebuildFromBlank); other entity IDs as written
   const {id,op,plane,...sketch}=like(step.like);
   let n=doc.next_id+(step.on_face!==undefined?2:1);
   const prefixes={points:'p',lines:'l',arcs:'arc',circles:'circle',constraints:'k'};
   // an ID kept as written moves next_id past it, as addSketch does
   for(const [key,prefix] of Object.entries(prefixes))
    sketch[key]=sketch[key].map(x=>{if(x.id!==`${prefix}${n}`){n=Math.max(n,suffix(x.id)+1);return x;}n++;const {id:_,...rest}=x;return rest;});
   return remember(F.addSketch(doc,step.on_face!==undefined?{...sketch,on_face:step.on_face,offset:step.offset??0}:{...sketch,plane}));}
  case 'add_feature':{
   // a feature like a fixture's, on the last sketch: ID and a new body from next_id
   const {id,...feature}=like(step.like),sketches=doc.commands.filter(c=>c.op==='sketch');
   if(feature.sketch!==undefined)feature.sketch=sketches.at(-1).id;
   if(feature.operation==='new')delete feature.body;
   return remember(F.addFeature(doc,feature));}
  case 'edit_sketch':{
   // The corpus names removals by kind (remove_points, remove_lines, ...); editSketch takes them
   // as one `remove` list. Every other key goes through as written, and editSketch refuses a key it
   // does not know, so no part of a step is dropped.
   const {op,sketch,...given}=step,edit={},remove=[];
   if(typeof given.add_points==='number')throw new Error('edit_sketch add_points by count is driven by Studio (track D)');
   for(const [key,v] of Object.entries(given)){
    if(/^remove_(points|lines|arcs|circles|constraints)$/.test(key)){assert.ok(Array.isArray(v),key);remove.push(...v);}
    else edit[key]=v;
   }
   if(remove.length)edit.remove=remove;
   const next=F.editSketch(doc,sketch,edit);
   const sketchOf=d=>d.commands.find(c=>c.id===sketch);
   for(const gone of remove)assert.ok(!['points','lines','arcs','circles','constraints'].some(k=>sketchOf(next)[k].some(x=>x.id===gone)),`${gone} was removed`);
   return next;}
  case 'change_plane':return F.editSketch(doc,step.sketch,{plane:step.plane});
  case 'unit_change':return D.changeCadUnit(doc,step.unit);
  case 'unit_round_trip':return step.units.reduce((d,u)=>D.changeCadUnit(d,u),doc);
  case 'expect_document_values':
   for(const [pointer,want] of Object.entries(step.values)){
    const got=at(doc,pointer),v=value(want);
    assert.ok(typeof got==='number'&&Math.abs(got-v)<=4*Number.EPSILON*Math.max(1,Math.abs(v)),`${pointer}: ${got} vs ${want}`);
   }
   return doc;
  case 'undo_redo_last':{
   // Undo restores the byte-identical document before the last recorded step, Redo the one after
   // it (contract version 4 section 7); the runner records every step that changes the document.
   // This checks Model3dHistory's exact restore of what was recorded. That a Studio action makes
   // exactly one entry is Studio's own editing path and is checked with Studio (U1 and the D cases).
   assert.ok(history&&history.canUndo,'undo_redo_last needs a recorded step');
   const after=history.text,before=history.items[history.at-1];
   assert.equal(JSON.stringify(history.undo()),before,'undo gives the document before the step');
   assert.equal(JSON.stringify(history.redo()),after,'redo gives the document after it');
   assert.equal(history.text,after);
   return JSON.parse(after);}
  default:throw new Error('not a document step: '+step.op);
 }
}

module.exports={DOCUMENT_STEPS,STEP_KEYS,documentStep,nextIdIsFresh};
