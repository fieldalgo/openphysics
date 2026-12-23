// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_fracture.py: reads one JSON request on stdin, runs the 2D physics
// page modules (workspace-physics2d.mjs with the phase-field fracture adapter) on it and writes one JSON answer on
// stdout. Actions:
//   units                 -> the adapter's unit spellings
//   edit   {doc, ops}     -> {doc} or {error}
//   check  {record}       -> {ok} or {error}: the shell's record check
//   paths  {doc, paths}   -> the tree row each refusal or warning path names
//   tables {record, instant} -> the step's words, rows, values, warnings, history and the history's marker as the
//                               page reads them
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const A=await import(root+'workspace-physics2d-fracture.mjs');
P.registerAdapter(A.FRACTURE_ADAPTER);
const request=JSON.parse(readFileSync(0,'utf8'));
const SETTERS={setMaterial:A.setMaterial,setPlane:A.setPlane,setCrackDensity:A.setCrackDensity,setSplit:A.setSplit,
 setLengthScale:A.setLengthScale,setBoundary:A.setBoundary,setRamp:A.setRamp,setSolver:A.setSolver,setElementSize:A.setElementSize};
let answer;
const a=request.action;
if(a==='units')answer=A.UNITS;
else if(a==='edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}answer={doc:d};}
 catch(e){answer={error:e.message};}
}else if(a==='check'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={error:e.message};}
}else if(a==='paths')answer=request.paths.map(p=>A.rowOfPath(request.doc,p));
else if(a==='tables'){
 const r=P.atInstant(request.record,request.instant);
 answer={words:P.instantText(request.record,request.instant),kept:P.keptText(request.record),axis:P.axisOf(request.record),
  boundary:P.boundaryTable(r),values:P.valueRows(r),warnings:P.warningsOf(r),history:P.historyOf(r),
  notes:r.fields.map(f=>P.fieldSpec(r,f.name).note??''),
  mark:P.historiesOf(request.record).map(h=>P.historyMarkAt(h,request.record,request.instant))};
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
