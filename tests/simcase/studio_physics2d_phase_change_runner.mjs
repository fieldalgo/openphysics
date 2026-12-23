// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_phase_change.py: reads one JSON request on stdin, runs the 2D
// physics page modules (workspace-physics2d.mjs with the phase-change adapter, the session) on it and writes one JSON
// answer on stdout. Actions:
//   isolines {record}            -> per kept instant, the record's isolines as the page computes them (segments, words)
//   tables   {record, instant}   -> the boundary table, value rows, warnings and history at an instant, as the page shows them
//   check    {record}            -> {ok} or {error}: the shell's record check
//   edit     {doc, ops}          -> {doc} or {error}
//   build    {geometry, ...ops}  -> {doc} or {error}: newDocument, then the ops
//   rows     {doc, refusal}      -> the tree rows
//   paths    {doc, paths}        -> the tree row each refusal or warning path names
//   lines    {checked}           -> the adapter's check lines
//   session  {doc, runs}         -> {text} or {error}; read {text} -> {document, runs}
// The argument is the URL of the Studio's static folder.
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const C=await import(root+'workspace-physics2d-phase-change.mjs');
P.registerAdapter(C.PHASE_CHANGE_ADAPTER);
const S=await import(root+'workspace-physics2d-session.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
const SETTERS={setPhase:C.setPhase,setLatentHeat:C.setLatentHeat,setMelting:C.setMelting,setInitialTemperature:C.setInitialTemperature,
 setSide:C.setSide,setSource:C.setSource,setMass:C.setMass,setSubdivisions:C.setSubdivisions,setStudyTimes:C.setStudyTimes,setType:C.setType};
const apply=(d,ops)=>{for(const [name,...args] of ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}return d;};
let answer;
const a=request.action;
if(a==='isolines'){
 const r=P.checkRecord(request.record);
 answer=Array.from({length:P.instantsOf(r)},(_,k)=>{const at=P.atInstant(r,k);
  return P.isolinesOf(at).map(s=>({title:s.title,...P.isolineSegments(at,s.field,s.value),text:P.isolineText(at,s)}));});
}else if(a==='tables'){
 const r=P.atInstant(request.record,request.instant);
 answer={time:P.instantText(request.record,request.instant),kept:P.keptText(request.record),boundary:P.boundaryTable(r),values:P.valueRows(r),
  warnings:P.warningsOf(r),history:P.historiesOf(r).map(h=>({title:h.title,series:h.series.map(s=>s.name)})),balance:P.balanceText(r)};
}else if(a==='check'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={error:e.message};}
}else if(a==='edit'){
 try{answer={doc:apply(request.doc,request.ops)};}catch(e){answer={error:e.message};}
}else if(a==='build'){
 try{answer={doc:apply(C.newDocument(request.start),request.ops)};}catch(e){answer={error:e.message};}
}else if(a==='rows'){
 answer=C.treeRows(request.doc,request.refusal??null);
}else if(a==='paths'){
 answer=request.paths.map(p=>C.rowOfPath(request.doc,p));
}else if(a==='lines'){
 answer=C.checkLines(request.checked);
}else if(a==='session'){
 try{answer={text:S.writePhysics2dSession(request.doc,request.runs??[])};}catch(e){answer={error:e.message};}
}else if(a==='read'){
 try{const s=S.readPhysics2dSession(JSON.parse(request.text));answer={document:s.document,runs:s.runs};}catch(e){answer={error:e.message};}
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
