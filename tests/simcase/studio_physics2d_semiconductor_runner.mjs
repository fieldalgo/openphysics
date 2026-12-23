// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_semiconductor.py: reads one JSON request on stdin, runs the 2D
// physics page modules (workspace-physics2d.mjs with every adapter, the view's I–V graph, the session) on it and
// writes one JSON answer on stdout. Actions:
//   tables   {record, instant?, range?} -> the boundary table, balance line, value rows, warnings, the slider's words,
//                                         the kept note, the I–V history and each field's colour model (N3, S5–S8)
//   iv       {record, instant?}          -> the I–V graph as the page draws it (its SVG) and the history's model
//   check    {record}                    -> {ok} or {error}: the shell's record check
//   edit     {doc, ops}                  -> {doc} or {error}
//   units                                -> the semiconductor adapter's unit spellings
//   rows     {doc, refusal?}             -> the tree rows
//   paths    {doc, paths}                -> the tree row each refusal or warning path names
//   session  {doc, runs}                 -> {text} or {error}; read {text} -> {document, runs}
//   probe    {record, instant?, field, points} -> the probe texts
//   paint    {record, instant?, field, range?, width, height} -> per pixel the value painted (NaN: masked) and the
//                                         colour of a few pixels, on a transform fitted to the mesh
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const V=await import(root+'workspace-physics2d-view.mjs');      // registers every adapter
const C=await import(root+'workspace-physics2d-semiconductor.mjs');
const S=await import(root+'workspace-physics2d-session.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
const SETTERS={setTemperature:C.setTemperature,setRecombination:C.setRecombination,setMethod:C.setMethod,setDoping:C.setDoping,
 setProfile:C.setProfile,setVoltage:C.setVoltage,setWorkFunction:C.setWorkFunction,setMaterial:C.setMaterial,
 setElementSize:C.setElementSize,setType:C.setType};
const at=()=>request.instant===undefined?request.record:P.atInstant(request.record,request.instant);
let answer;
const a=request.action;
if(a==='tables'){
 const r=at();
 answer={kept:P.keptText(request.record),instants:P.instantsOf(request.record),
  point:request.instant===undefined?null:P.instantText(request.record,request.instant),history:P.historyOf(r),
  boundary:P.boundaryTable(r),balance:P.balanceText(r),values:P.valueRows(r),warnings:P.warningsOf(r),
  bars:r.fields.map(f=>{const m=P.fieldModel(r,f.name,request.range?{range:request.range}:{});
   return {name:f.name,min:m.min,max:m.max,flat:m.flat,log:!!m.log,floor:m.floor??null,logNote:m.logNote??null,maskNote:m.maskNote??null,rangeNote:m.rangeNote??null};})};
}else if(a==='iv'){
 const r=at(),h=P.historyOf(r),whole=request.record;
 answer={history:h,svg:V.ivSvg(h,{at:request.instant===undefined?null:h.x.values[whole.sweep.points[request.instant].index]})};
}else if(a==='apply_unchanged'){
 // A1 (review): every doping or profile row's form, applied as the page fills it, leaves the document byte-identical
 const out=[];let d=request.doc;
 for(const [key] of C.treeRows(d).filter(([k])=>k.startsWith('doping.')||k==='profile')){
  const seen={},h={esc:x=>String(x),form:(_a,_l,body)=>body,refusedAt:()=>'',input:(name,_l,value)=>{seen[name]=String(value??'');return '';},
   select:(name,_l,_o,value)=>{seen[name]=value;return '';}};
  C.settingsOf(d,key,h);
  const next=key==='profile'?C.setProfile(d,seen):C.setDoping(d,key.slice('doping.'.length),seen);
  out.push([key,seen,P.canonicalJson(next)===P.canonicalJson(d)]);d=next;
 }
 answer={rows:out,same:JSON.stringify(d)===JSON.stringify(request.doc)};
}else if(a==='check'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={error:e.message};}
}else if(a==='edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}answer={doc:d};}
 catch(e){answer={error:e.message};}
}else if(a==='units'){
 answer=C.UNITS;
}else if(a==='rows'){
 answer=C.treeRows(request.doc,request.refusal??null);
}else if(a==='paths'){
 answer=request.paths.map(p=>C.rowOfPath(request.doc,p));
}else if(a==='session'){
 try{answer={text:S.writePhysics2dSession(request.doc,request.runs??[])};}catch(e){answer={error:e.message};}
}else if(a==='read'){
 try{const s=S.readPhysics2dSession(JSON.parse(request.text));answer={document:s.document,runs:s.runs};}catch(e){answer={error:e.message};}
}else if(a==='probe'){
 const r=at();answer=request.points.map(p=>P.probeText(r,request.field,p));
}else if(a==='paint'){
 const r=at(),w=request.width,h=request.height,image={width:w,height:h,data:new Uint8ClampedArray(4*w*h)},sample=new Float64Array(w*h).fill(Infinity);
 const tr=P.makeTransform(P.meshOf(r).domain,w,h,{margin:0});
 P.paintField(image,r,request.field,tr,{sample,range:request.range??'all'});
 const colours=(request.pixels??[]).map(([x,y])=>{const o=4*(y*w+x);return [image.data[o],image.data[o+1],image.data[o+2]];});
 answer={sample:[...sample].map(v=>Number.isNaN(v)?'nan':v===Infinity?null:v),colours,
  world:(request.pixels??[]).map(([x,y])=>tr.toWorld([x+0.5,y+0.5]))};
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
