// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_species_page.py: reads one JSON request on stdin, runs the 2D
// physics page modules (workspace-physics2d.mjs with every adapter, the session) on it and writes one JSON answer on
// stdout. Actions:
//   fields   {record, instant?}          -> {name: [values]}: each field as the page draws it (SP3)
//   probe    {record, field, points, instant?} -> the probe's values at the points (SP3)
//   tables   {record, instant?}          -> the boundary table, value rows, warnings and history, as the page shows them
//   check    {record}                    -> {ok} or {error}: the shell's record check
//   edit     {doc, ops}                  -> {doc} or {error}
//   units                                -> the species adapter's unit spellings
//   rows     {doc, record?}              -> the tree rows;  paths {doc, paths} -> the row each path names
//   session  {doc, runs}                 -> {text} or {error}; read {text} -> {document, runs} or {error}
//   older    {text}                      -> an older Studio (the adapters before this one) reads the session: {error}
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const request=JSON.parse(readFileSync(0,'utf8'));
const P=await import(root+'workspace-physics2d.mjs');
const older=request.action==='older';
for(const [file,name] of [['flow','FLOW_ADAPTER'],['conjugate','CONJUGATE_ADAPTER'],['porous','POROUS_ADAPTER'],
 ['semiconductor','SEMICONDUCTOR_ADAPTER'],...(older?[]:[['species','SPECIES_ADAPTER']])])
 P.registerAdapter((await import(root+`workspace-physics2d-${file}.mjs`))[name]);
const C=await import(root+'workspace-physics2d-species.mjs');
const S=await import(root+'workspace-physics2d-session.mjs');
const SETTERS={setDiffusion:C.setDiffusion,setRate:C.setRate,setVelocity:C.setVelocity,setTemperature:C.setTemperature,
 setCondition:C.setCondition,setStabilization:C.setStabilization,setElementSize:C.setElementSize,setStudy:C.setStudy,
 setInitial:C.setInitial,setStudyTimes:C.setStudyTimes,setTimeStepping:C.setTimeStepping};
const at=r=>request.instant===undefined||request.instant===null?r:P.atInstant(r,request.instant);
let answer;
const a=request.action;
if(a==='fields'){
 const r=at(request.record);answer=Object.fromEntries(r.fields.map(f=>[f.name,Array.from(P.fieldValues(r,f.name))]));
}else if(a==='probe'){
 const r=at(request.record);answer=request.points.map(p=>{const v=P.probeAt(r,request.field,p);return v?v.value:null;});
}else if(a==='tables'){
 const r=at(request.record);
 answer={boundary:P.boundaryTable(r),values:P.valueRows(r),warnings:P.warningsOf(r),history:P.historyOf(r),
  time:request.instant===undefined?null:P.instantText(request.record,request.instant)};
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
}else if(a==='read'||a==='older'){
 try{const s=S.readPhysics2dSession(JSON.parse(request.text));answer={document:s.document,runs:s.runs};}catch(e){answer={error:e.message};}
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
