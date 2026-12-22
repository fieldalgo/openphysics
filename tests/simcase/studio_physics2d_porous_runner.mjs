// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_porous.py: reads one JSON request on stdin, runs the 2D physics
// page modules (workspace-physics2d.mjs with the flow, conjugate heat and porous-media adapters, the session) on it and writes one
// JSON answer on stdout. Actions:
//   tables   {record, instant?}  -> the boundary table, balance line, value rows and warnings, as the page shows them (N3),
//                                  at a transient record's instant when one is given, with its words and the history
//   check    {record}            -> {ok} or {error}: the shell's record check (S1, S2)
//   edit     {doc, ops}          -> {doc} or {error}
//   units                        -> the porous-media adapter's unit spellings
//   rows     {doc, record}       -> the tree rows
//   paths    {doc, paths}        -> the tree row each refusal or warning path names
//   session  {doc, runs}         -> {text} or {error}; read {text} -> {document, runs}
//   probe    {record, field, points} -> the probe texts
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const F=await import(root+'workspace-physics2d-flow.mjs');
const C0=await import(root+'workspace-physics2d-conjugate.mjs');
const C=await import(root+'workspace-physics2d-porous.mjs');
P.registerAdapter(F.FLOW_ADAPTER);P.registerAdapter(C0.CONJUGATE_ADAPTER);P.registerAdapter(C.POROUS_ADAPTER);
const S=await import(root+'workspace-physics2d-session.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
const SETTERS={setMedium:C.setMedium,setBoundary:C.setBoundary,setSource:C.setSource,setElementOrder:C.setElementOrder,
 setElementSize:C.setElementSize,setSubdivisions:C.setSubdivisions,setType:C.setType,setInitialPressure:C.setInitialPressure,
 setIntegration:C.setIntegration,setStudyTimes:C.setStudyTimes,setSkeleton:C.setSkeleton,setMechanics:C.setMechanics};
let answer;
const a=request.action;
if(a==='tables'){
 const r=request.instant===undefined?request.record:P.atInstant(request.record,request.instant);
 answer={kept:P.keptText(request.record),instants:P.instantsOf(request.record),time:request.instant===undefined?null:P.instantText(request.record,request.instant),history:P.historyOf(r),boundary:P.boundaryTable(r),balance:P.balanceText(r),values:P.valueRows(r),warnings:P.warningsOf(r),
  bars:r.fields.map(f=>{const m=P.fieldModel(r,f.name,request.range?{range:request.range}:{});return [f.name,m.min,m.max,m.flat,m.rangeNote??null];})};
}else if(a==='check'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={error:e.message};}
}else if(a==='edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}answer={doc:d};}
 catch(e){answer={error:e.message};}
}else if(a==='units'){
 answer=C.UNITS;
}else if(a==='rows'){
 answer=C.treeRows(request.doc,request.refusal??null,request.record??null);
}else if(a==='paths'){
 answer=request.paths.map(p=>C.rowOfPath(request.doc,p));
}else if(a==='session'){
 try{answer={text:S.writePhysics2dSession(request.doc,request.runs??[])};}catch(e){answer={error:e.message};}
}else if(a==='read'){
 try{const s=S.readPhysics2dSession(JSON.parse(request.text));answer={document:s.document,runs:s.runs};}catch(e){answer={error:e.message};}
}else if(a==='probe'){
 const r=request.record;answer=request.points.map(p=>P.probeText(r,request.field,p));
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
