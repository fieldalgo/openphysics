// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_electrochem.py: reads one JSON request on stdin, runs the 2D
// physics page modules (workspace-physics2d.mjs with every adapter, the view's I–V graph, the session) on it and
// writes one JSON answer on stdout. Actions:
//   tables   {record, instant?, range?} -> the boundary table, balance line, value rows, warnings, the slider's words,
//                                         the kept note, the I–V history and each field's colour model (N3, S5–S8)
//                                         and the warnings that belong to the instant (here)
//   every    {record}                    -> the tables of every instant in one answer
//   strings                              -> the shell's and the adapter's words
//   refused  {doc, error}                -> a run refused by the stubbed server: the selection, the refusal shown, the
//                                         tree rows, the status and the records kept
//   late_refusal {doc, row, values, path, detail?, code?} -> a refusal that arrives after an edit of the document
//   late_open {doc, other, error}        -> a refusal that arrives after another document was opened
//   confirm  {doc, estimate, confirm?}   -> S9 on a stubbed server: whether Run asked first, and how many runs started
//   check    {record}                    -> {ok} or {error}: the shell's record check
//   edit     {doc, ops}                  -> {doc} or {error}
//   fields   {doc}                       -> each row field's document path, the reader's quantity and its kind
//   settings {doc, row, menus?}          -> a row's settings as text (each input's label)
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
const C=await import(root+'workspace-physics2d-electrochem.mjs');
const S=await import(root+'workspace-physics2d-session.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
if(request.menus)C.useMenus(request.menus);   // the server's /api/quantities, as the shell passes it
const SETTERS={setRow:C.setRow,setStudyTimes:C.setStudyTimes,setType:C.setType};
const at=()=>request.instant===undefined?request.record:P.atInstant(request.record,request.instant);
let answer;
const a=request.action;
const tables=r=>({boundary:P.boundaryTable(r),balance:P.balanceText(r),values:P.valueRows(r),here:P.warningsAt(r)});
if(a==='every'){
 // every instant's tables in one answer ({record}): [{boundary, balance, values, here, absent, note}] (one for a
 // record without time)
 const n=P.instantsOf(request.record);
 answer=(n?Array.from({length:n},(_,k)=>P.atInstant(request.record,k)):[request.record]).map(r=>{const m=P.fieldModel(r,r.default_field);
  return {...tables(r),absent:!!m.absent,note:m.absentNote??null};});
}else if(a==='tables'){
 const r=at();
 answer={kept:P.keptText(request.record),instants:P.instantsOf(request.record),
  point:request.instant===undefined?null:P.instantText(request.record,request.instant),history:P.historyOf(r),
  boundary:P.boundaryTable(r),balance:P.balanceText(r),values:P.valueRows(r),warnings:P.warningsOf(r),here:P.warningsAt(r),
  bars:r.fields.map(f=>{const m=P.fieldModel(r,f.name,request.range?{range:request.range}:{});
   return {name:f.name,min:m.min,max:m.max,flat:m.flat,log:!!m.log,floor:m.floor??null,logNote:m.logNote??null,maskNote:m.maskNote??null,rangeNote:m.rangeNote??null};})};
}else if(a==='strings'){
 answer=[P.STRINGS,C.STRINGS];
}else if(a==='confirm'){
 // S9 on a stubbed server: does Run ask first? {doc, estimate} -> {asked, ran}
 let ran=0;const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url){if(url==='/api/physics2d/check')return {ok:true,adapter:C.ID,estimated_triangles:1,estimated_seconds:request.estimate};
   if(url==='/api/physics2d/run'){ran++;return {run:'p2d-1'};}return {};},
  async get(url){return url.endsWith('/record')?{result:P.RECORD,adapter:C.ID,document:request.doc}:{run:'p2d-1',status:'done',seconds:1};}};
 const view=V.createPhysics2dView(ctx);view.open(request.doc);await new Promise(r=>setTimeout(r,0));
 await view.run();const asked=view.asking();if(request.confirm)await view.run({confirmed:true});
 answer={asked,ran,records:view.records().length};
}else if(a==='late_refusal'){
 // a run refused after the document was edited ({doc, row, values, path}): what the edited document shows, and
 // what the next Run sends
 const ran=[];let release;const late=new Promise(r=>{release=r;});
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url,body){if(url==='/api/physics2d/check')return {ok:true,adapter:C.ID};
   if(url==='/api/physics2d/run'){ran.push(body.doc);return {run:`p2d-${ran.length}`};}return {};},
  async get(url){if(url.endsWith('/record'))return {result:P.RECORD,adapter:C.ID,document:ran.at(-1)};
   return ran.length===1?late:{run:'p2d-2',status:'done',seconds:1};}};
 const tick=()=>new Promise(r=>setTimeout(r,0));
 const view=V.createPhysics2dView(ctx);view.open(request.doc);await tick();
 const first=view.run();await tick();await tick();
 view.edit(d=>C.setRow(d,request.row,request.values));await tick();
 const before=view.selection();
 release({run:'p2d-1',status:'failed',error:{detail:request.detail??'refused for the earlier text.',code:request.code??'E-SOLVE-STOPPED',path:request.path}});await first;
 const after={refusal:view.refusal(),selectionKept:view.selection()===before,status:view.status(),
  rows:C.treeRows(view.document(),view.refusal())};
 await view.run();
 answer={...after,ran:ran.length,second:ran[1]??null,records:view.records().length};
}else if(a==='refused'||a==='late_open'){
 // a run the server refuses ({doc, error}); late_open: the refusal arrives after another document ({other}) opened
 let release;const late=new Promise(r=>{release=r;});const ran=[];
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url,body){if(url==='/api/physics2d/check')return {ok:true,adapter:C.ID};
   if(url==='/api/physics2d/run'){ran.push(body.doc);return {run:`p2d-${ran.length}`};}return {};},
  async get(url){return a==='late_open'?late:{run:'p2d-1',status:'failed',error:request.error};}};
 const tick=()=>new Promise(r=>setTimeout(r,0));
 const view=V.createPhysics2dView(ctx);view.open(request.doc);await tick();
 const first=view.run();await tick();await tick();
 let before=null;
 if(a==='late_open'){view.open(request.other);await tick();before=view.selection();release({run:'p2d-1',status:'failed',error:request.error});}
 await first;
 answer={selection:view.selection(),refusal:view.refusal(),status:view.status(),records:view.records().length,
  rows:C.treeRows(view.document(),view.refusal()),document:view.document().name??null,...(before===null?{}:{selectionKept:view.selection()===before})};
}else if(a==='check'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={error:e.message};}
}else if(a==='edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}answer={doc:d};}
 catch(e){answer={error:e.message};}
}else if(a==='fields'){
 // each row's fields as the page writes them: {row, label, path (from the document root), quantity, kind}
 const {name}=C.entryOf(request.doc);
 answer=C.rows(request.doc).flatMap(([row,,,fields])=>fields.map(f=>({row,label:f.label,
  path:(f.root?(f.root.length?f.root:[]):['physics',name]).concat(f.path).join('.'),quantity:f.quantity??null,
  kind:Array.isArray(f.kind)?'choice':f.kind??'quantity'})));
}else if(a==='settings'){
 // the settings HTML of a row, on stub helpers that print each input's label
 const h={esc:x=>String(x),input:(n,label,v)=>`[${label}=${v}]`,select:(n,label)=>`[${label}]`,form:(attr,legend,body)=>body,refusedAt:()=>''};
 answer=C.settingsOf(request.doc,request.row,h);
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
