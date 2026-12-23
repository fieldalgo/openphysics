// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// One step of a CAD stage 3 corpus case for the pytest-run cases (test_studio_cad_parametric_heat.py):
//   node cad_parametric_driver.cjs <case id> start        prints the case's start document
//   node cad_parametric_driver.cjs <case id> <step index> reads a document on stdin, prints the next
//   node cad_parametric_driver.cjs --heat-type <kind>     prints whether the reader knows that kind
//   node cad_parametric_driver.cjs --material <k>         reads a version 6 or 7 document on stdin, prints it
//                                                         with one material of conductivity k on every body
//   node cad_parametric_driver.cjs --heat-record          reads a heat record on stdin, prints
//                                                         whether Studio's record reader accepts it
// The step runs exactly as in the Node runner (lib/cad_parametric_apply.cjs); the steps that need the
// heat route stay in pytest. A failed check exits with status 1 and its message on stderr. It lives
// outside tests/simcase/*.cjs, which `node --test` runs as test files: this is a command, not a test.
const {CORPUS,STATIC,load,begin,step}=require('../lib/cad_parametric_apply.cjs');

(async()=>{
 const [id,at]=process.argv.slice(2);
 if(id==='--heat-type'){                // whether Studio's record reader knows a result kind
  const R=await import(STATIC+'workspace-cad-heat-record.mjs');
  process.stdout.write(JSON.stringify(R.isCadHeatType(at)));return;
 }
 if(id==='--material'){                 // a version 6 or 7 document with one material of conductivity <k> on
  // every body, through Studio's document operations (cad_document_v6.md section 7): what Studio holds once
  // the user gives the model a material
  const P=await import(STATIC+'workspace-cad-physics.mjs');
  const doc=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
  const made=P.addMaterial(doc,{name:'Material',thermal_conductivity:Number(at)});
  process.stdout.write(JSON.stringify(P.setBodySettings(made.doc,P.liveBodies(made.doc),{material:made.id})));return;
 }
 if(id==='--heat-record'){
  const R=await import(STATIC+'workspace-cad-heat-record.mjs');
  process.stdout.write(JSON.stringify(R.isCadHeatRecord(JSON.parse(require('node:fs').readFileSync(0,'utf8')))));return;
 }
 const c=CORPUS.cases.find(x=>x.id===id);
 if(!c)throw new Error('unknown case '+id);
 await load();
 const started=begin(c);
 if(at==='start'){process.stdout.write(JSON.stringify(started.doc));return;}
 const s=c.steps[Number(at)];
 if(!s)throw new Error(`case ${id} has no step ${at}`);
 const input=require('node:fs').readFileSync(0,'utf8'),doc=input?JSON.parse(input):null;
 // a history of this document alone: the steps run here record one entry, none undoes
 const history=begin({...c,start:undefined}).history;
 if(doc)history.record(doc);
 process.stdout.write(JSON.stringify(step(c,doc,s,history)??null));
})().catch(e=>{process.stderr.write(String(e?.stack??e));process.exit(1);});
