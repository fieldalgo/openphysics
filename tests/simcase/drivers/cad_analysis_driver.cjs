// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The document side of the CAD stage 4 acceptance corpus (cad_analysis_cases.json) as a command,
// for its pytest runner (test_cad_analysis_runner.py). Each call reads {doc, step} on stdin and runs
// one step with Studio's own document operations (workspace-cad-physics.mjs, track A), as the
// corpus's `steps` describe them; it prints {doc} or, for an operation Studio refuses,
// {error: {code, path, params}}. Other calls:
//   read            {doc}                     Studio's version 6 copy of a version 1-6 document
//   run_material    {doc, conductivity, q}    assignRunMaterial: the run material of a version 1-5 run
//   save_reopen     {doc}                     the document written to a session file and read back
//   run_status      {record, doc, settings}   runStatus: whether a result is current (section 9 History)
//   heat_record     {record}                  isCadHeatRecord: Studio's record reader accepts it
//   open_session    {doc, runs}               a session file with these runs written and read back by
//                                             Studio: {document, runs} as Studio opened them
// OPENPHYSICS_STUDIO_STATIC names the Studio static folder to import from, so the installed-package
// run uses the installed wheel's modules. It lives outside tests/simcase/*.cjs: a command, not a test.
const path=require('node:path'),fs=require('node:fs');
const STATIC=require('node:url').pathToFileURL(process.env.OPENPHYSICS_STUDIO_STATIC
 ?process.env.OPENPHYSICS_STUDIO_STATIC+path.sep:path.join(__dirname,'../../../packages/simcase/src/simcase/studio/static/')).href;

/** The value fields of each condition kind, as the corpus writes them on a set_condition step. */
const VALUES={fixed_temperature:['kelvin'],convection:['coefficient','ambient_kelvin'],heat_flux:['flux'],mesh_size:['size']};
/** The keys each step accepts besides `op`: any other key is an error, so none is ignored silently. */
const KEYS={set_material:['body','thermal_conductivity','code'],set_source:['body','heat_source_density','code'],
 set_interface:['bodies','state'],set_condition:['kind','faces','replace','code',...new Set(Object.values(VALUES).flat())],
 remove_condition:['faces','category'],change_unit:['unit'],edit_feature:['feature','set'],edit_condition:['faces','kelvin'],
 edit_sketch:['sketch','remove_points','remove_lines','remove_arcs','remove_circles','remove_constraints']};

(async()=>{
 const [mode]=process.argv.slice(2),input=JSON.parse(fs.readFileSync(0,'utf8'));
 const S=await import(STATIC+'workspace-cad-schema.mjs'),P=await import(STATIC+'workspace-cad-physics.mjs');
 const out=x=>process.stdout.write(JSON.stringify(x));
 try{
  switch(mode){
   case 'read':return out({doc:S.readCadDocument(input.doc)});
   case 'run_material':return out({doc:P.assignRunMaterial(input.doc,input.conductivity,input.q??0)});
   case 'save_reopen':{
    const M=await import(STATIC+'workspace-model3d-session.mjs');
    return out({doc:M.readModel3dSession(JSON.parse(M.writeModel3dSession(input.doc))).document});}
   case 'run_status':{const R=await import(STATIC+'workspace-cad-materials.mjs');return out(R.runStatus(input.record,input.doc,input.settings));}
   case 'open_session':{
    const M=await import(STATIC+'workspace-model3d-session.mjs');
    const opened=M.readModel3dSession(JSON.parse(M.writeModel3dSession(input.doc,null,input.runs)));
    return out({document:opened.document,runs:opened.runs});}
   case 'heat_record':{const R=await import(STATIC+'workspace-cad-heat-record.mjs');return out(R.isCadHeatRecord(input.record));}
   case 'step':return out({doc:await step(S,P,input.doc,input.step)});
  }
 }catch(e){
  if(e?.name!=='CadDocumentError')throw e;
  return out({error:{code:e.code,path:e.path,params:e.params??null}});
 }
 throw new Error('unknown mode '+mode);
})().catch(e=>{process.stderr.write(String(e?.stack??e));process.exit(1);});

/** The worker's reply for a document without its conditions (the stage 3 runner's replay). */
function replay(doc){
 const {spawnSync}=require('node:child_process');
 const worker=process.env.OPENPHYSICS_CAD_WORKER||'openphysics-cad-worker';
 const job=spawnSync(worker,[],{input:JSON.stringify({...doc,conditions:[]}),encoding:'utf8',timeout:60000,maxBuffer:1<<28});
 if(job.status!==0)throw new Error(job.stderr||String(job.error));
 const r=JSON.parse(job.stdout);
 if(!r.ok)throw new Error(`${r.code}: ${r.refused}`);
 return r;
}
/** A geometry edit with the conditions transferred, as Studio and the stage 3 runner do (contract
 * version 5 section 9: workspace-cad-changes.mjs transferRecorded on both replays). */
async function transfer(before,after){
 if(!before.conditions.length)return after;
 const X=await import(STATIC+'workspace-cad-changes.mjs');
 return X.transferRecorded(before,replay(before),after,replay(after));
}

async function step(S,P,doc,s){
 for(const key of Object.keys(s))if(key!=='op'&&!KEYS[s.op]?.includes(key))throw new Error(`${s.op} has no key ${JSON.stringify(key)}`);
 switch(s.op){
  case 'set_material':{
   // "a material of its own" (steps.set_material): the body's material when no other body uses it
   // takes the new conductivity; otherwise a new material is added and assigned to the body
   const entry=doc.bodies.find(b=>b.body===s.body);
   const own=entry?.material!==undefined&&!doc.bodies.some(b=>b.body!==s.body&&b.material===entry.material);
   if(own)return P.setMaterialConductivity(doc,entry.material,s.thermal_conductivity);
   const made=P.addMaterial(doc,{name:'Material '+s.body,thermal_conductivity:s.thermal_conductivity});
   return P.setBodySettings(made.doc,[s.body],{material:made.id});}
  case 'set_source':return P.setBodySettings(doc,[s.body],{heat_source_density:s.heat_source_density});
  case 'set_interface':return P.setInterfaceState(doc,s.bodies[0],s.bodies[1],s.state);
  case 'set_condition':{
   const values=Object.fromEntries(VALUES[s.kind].map(k=>[k,s[k]]));
   for(const k of Object.keys(s))if(!['op','kind','faces','replace','code'].includes(k)&&!VALUES[s.kind].includes(k))
    throw new Error(`a ${s.kind} step has no value ${k}`);
   return (s.replace?P.replaceCondition:P.applyCondition)(doc,s.faces,s.kind,values);}
  case 'remove_condition':return P.removeConditionFaces(doc,s.faces,s.category);
  case 'change_unit':{const D=await import(STATIC+'workspace-cad-document.mjs');return D.changeCadUnit(doc,s.unit);}
  case 'edit_feature':{const F=await import(STATIC+'workspace-cad-features.mjs');return transfer(doc,F.editFeature(doc,s.feature,s.set));}
  case 'edit_condition':{
   // the temperature of the condition that holds these faces: the whole condition takes the value
   const c=doc.conditions.find(x=>x.kind==='fixed_temperature'&&s.faces.every(f=>x.faces.includes(f)));
   if(!c)throw new Error('no fixed temperature holds '+s.faces.join(', '));
   return P.applyCondition(doc,c.faces,'fixed_temperature',{kelvin:s.kelvin});}
  case 'edit_sketch':{
   // as in the stage 3 corpus: removals by kind go to editSketch as one remove list
   const F=await import(STATIC+'workspace-cad-features.mjs'),remove=[];
   for(const [k,v] of Object.entries(s))if(k.startsWith('remove_'))remove.push(...v);
   return transfer(doc,F.editSketch(doc,s.sketch,{remove}));}
 }
 throw new Error('not a document step: '+s.op);
}
