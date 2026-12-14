// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's CAD document reader as a command, for the pytest checks that compare it with the worker
// and the oracles (cad_document_v6.md sections 9, 11 and 13):
//   node cad_document_driver.cjs read                 reads a document on stdin, prints Studio's
//                                                     version 6 copy, or {"error": {code, path, params}}
//   node cad_document_driver.cjs run-material <k> <q> reads a version 1-5 document on stdin, prints
//                                                     assignRunMaterial(doc, k, q)
//   node cad_document_driver.cjs assembly-diagnostics reads {document, faces} on stdin, prints
//                                                     cadAssemblyDiagnostics(document, faces) or
//                                                     {"error": {code, path, params}}
// OPENPHYSICS_STUDIO_STATIC names the Studio static folder to import from, so the installed-package
// run uses the installed wheel's modules. It lives outside tests/simcase/*.cjs: a command, not a test.
const path=require('node:path'),fs=require('node:fs');
const STATIC=require('node:url').pathToFileURL(process.env.OPENPHYSICS_STUDIO_STATIC
 ?process.env.OPENPHYSICS_STUDIO_STATIC+path.sep:path.join(__dirname,'../../../packages/simcase/src/simcase/studio/static/')).href;

(async()=>{
 const [mode,...args]=process.argv.slice(2),doc=JSON.parse(fs.readFileSync(0,'utf8'));
 try{
  if(mode==='read'){const S=await import(STATIC+'workspace-cad-schema.mjs');process.stdout.write(JSON.stringify(S.readCadDocument(doc)));return;}
  if(mode==='assembly-diagnostics'){
   const A=await import(STATIC+'workspace-cad-assembly.mjs');
   process.stdout.write(JSON.stringify(A.cadAssemblyDiagnostics(doc.document,doc.faces)));return;
  }
  if(mode==='run-material'){
   const P=await import(STATIC+'workspace-cad-physics.mjs');
   process.stdout.write(JSON.stringify(P.assignRunMaterial(doc,Number(args[0]),Number(args[1]??0))));return;
  }
 }catch(e){
  if(e?.name!=='CadDocumentError'&&e?.name!=='CadRefusal')throw e;
  process.stdout.write(JSON.stringify({error:{code:e.code,path:e.path,params:e.params??null}}));return;
 }
 throw new Error('unknown mode '+mode);
})().catch(e=>{process.stderr.write(String(e?.stack??e));process.exit(1);});
