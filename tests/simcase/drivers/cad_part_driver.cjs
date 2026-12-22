// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The document side of the CAD stage 5a acceptance corpus (cad_part_cases.json) as a command, for its
// pytest runner (test_cad_part_runner.py). Each call reads JSON on stdin, runs one operation with
// Studio's own document code (workspace-cad-schema.mjs, workspace-cad-features.mjs and the condition
// transfer of workspace-cad-changes.mjs) and prints the result, or {error: {code, path, params}} for an
// operation Studio refuses:
//   read          {doc}                       Studio's version 7 copy of a version 1-7 document
//   add_command   {doc, command}              addFeature, with the conditions transferred as Studio does
//                                             on a geometry edit (transferRecorded on both replays)
//   decode        {bytes_b64}                 a chosen file's bytes read as File › Import CAD file… reads them
//                                             (workspace-cad-import.mjs: decodeStepFile, the limit of one
//                                             file): {text} or the refusal
//   edit_feature  {doc, id, set}              editFeature: change parameters of a command, with the
//                                             replay and condition transfer of add_command
//   add_import    {doc, name, text, solids}   addImport: a file and its imports in one entry
//   save_reopen   {doc}                       the document written to a session file and read back
// The physics steps (materials, conditions) use the stage 4 driver, cad_analysis_driver.cjs.
// OPENPHYSICS_STUDIO_STATIC names the Studio static folder to import from, so the installed-package run
// uses the installed wheel's modules. It lives outside tests/simcase/*.cjs: a command, not a test.
const path=require('node:path'),fs=require('node:fs');
const STATIC=require('node:url').pathToFileURL(process.env.OPENPHYSICS_STUDIO_STATIC
 ?process.env.OPENPHYSICS_STUDIO_STATIC+path.sep:path.join(__dirname,'../../../packages/simcase/src/simcase/studio/static/')).href;

/** The worker's reply for a document without its conditions, as Studio's change record reads it. */
function replay(doc){
 const {spawnSync}=require('node:child_process');
 const worker=process.env.OPENPHYSICS_CAD_WORKER||'openphysics-cad-worker';
 const job=spawnSync(worker,[],{input:JSON.stringify({...doc,conditions:[]}),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 if(job.status!==0)throw new Error(job.stderr||String(job.error));
 return JSON.parse(job.stdout);
}

(async()=>{
 const [mode]=process.argv.slice(2),input=JSON.parse(fs.readFileSync(0,'utf8'));
 const S=await import(STATIC+'workspace-cad-schema.mjs'),F=await import(STATIC+'workspace-cad-features.mjs');
 const out=x=>process.stdout.write(JSON.stringify(x));
 try{
  switch(mode){
   case 'read':return out({doc:S.readCadDocument(input.doc)});
   case 'decode':{
    const I=await import(STATIC+'workspace-cad-import.mjs');
    const text=I.decodeStepFile(new Uint8Array(Buffer.from(input.bytes_b64,'base64')));
    if(I.utf8Bytes(text)>I.FILES_LIMIT)I.checkFilesLimit({files:[]},I.utf8Bytes(text));
    return out({text});}
   case 'add_command':
   case 'edit_feature':{
    const before=input.doc;
    const after=mode==='add_command'?F.addFeature(before,input.command).doc:F.editFeature(before,input.id,input.set);
    // a refusal of the worker is the edit's refusal (version 5 section 9): the last valid model stays
    const now=replay(after);
    if(!now.ok)return out({error:{code:now.code,path:now.path??null,params:now.params??null}});
    if(!before.conditions.length)return out({doc:after});
    const X=await import(STATIC+'workspace-cad-changes.mjs');
    return out({doc:X.transferRecorded(before,replay(before),after,now)});}
   case 'add_import':{
    const made=F.addImport(input.doc,{name:input.name,text:input.text,solids:input.solids});
    return out({doc:made.doc,file:made.file,ids:made.ids,bodies:made.bodies});}
   case 'save_reopen':{
    const M=await import(STATIC+'workspace-model3d-session.mjs');
    return out({doc:M.readModel3dSession(JSON.parse(M.writeModel3dSession(input.doc))).document});}
  }
 }catch(e){
  if(e?.name!=='CadDocumentError'&&e?.name!=='CadRefusal')throw e;
  return out({error:{code:e.code,path:e.path,params:e.params??null}});
 }
 throw new Error('unknown mode '+mode);
})().catch(e=>{process.stderr.write(String(e?.stack??e));process.exit(1);});
