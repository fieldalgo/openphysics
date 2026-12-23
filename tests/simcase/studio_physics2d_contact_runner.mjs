// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_contact.py: reads one JSON request on stdin, runs the 2D physics
// page modules (workspace-physics2d.mjs with every adapter, the view's profile graph) on it and writes one JSON answer
// on stdout. Actions:
//   tables   {record, instant?} -> the boundary table, balance line, value rows, warnings, the slider's words, the kept
//                                  note, each pair's profile and legend, the outline at the starting scale, the
//                                  field models (S10-S14)
//   strings                     -> the shell's and the adapter's words
//   confirm  {doc, estimate}     -> S9 on a stubbed server: whether Run asked first, and how many runs started
//   check    {record}            -> {ok} or {error}: the shell's record check
//   edit     {doc, ops}          -> {doc} or {error}
//   fields   {doc}              -> each row field's document path, the reader's quantity and its kind
//   settings {doc, row, menus?}  -> a row's settings as text (each input's label and value)
//   rows     {doc, refusal?}     -> the tree rows
//   paths    {doc, paths}        -> the tree row each refusal or warning path names
//   unsettled {unsettled}        -> the lines of a load path that did not settle
//   probe    {record, instant?, field, points} -> the probe texts
//   apply_unchanged {doc}        -> per row: the values its form shows, and whether Apply with them leaves the
//                                  document canonical-JSON identical ({row, values, same, error?})
//   refused  {doc, refusal}      -> the row a run refusal names, its settings form's refusal paragraphs ([row, words])
//                                  written with the view's own helpers, and the tree rows
//   run_refused {doc, ops, error} -> the view on a stubbed server: the forms' setters applied through edit, then Run
//                                  answered with `error`; the view's document, selection and refusal, and the
//                                  refusal paragraphs of the selected row's form
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const V=await import(root+'workspace-physics2d-view.mjs');      // registers every adapter
const C=await import(root+'workspace-physics2d-contact.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
if(request.menus&&C.useMenus)C.useMenus(request.menus);   // the server's /api/quantities, as the shell passes it
const SETTERS={setRow:C.setRow,setType:C.setType};
const unescape=t=>t.replace(/&(amp|lt|gt|quot|#39);/g,(_,c)=>({amp:'&',lt:'<',gt:'>',quot:'"','#39':"'"})[c]);
/** The refusal paragraphs of a settings form: [[row, words]]. */
const refusedIn=html=>[...html.matchAll(/data-p2d-refused="([^"]*)">([^<]*)<\/p>/g)].map(m=>[unescape(m[1]),unescape(m[2])]);
const at=()=>request.instant===undefined?request.record:P.atInstant(request.record,request.instant);
let answer;
const a=request.action;
if(a==='tables'){
 const r=at(),s=P.deformationScale(r);
 answer={kept:P.keptText(request.record),instants:P.instantsOf(request.record),
  point:request.instant===undefined||!P.instantsOf(request.record)?null:P.instantText(request.record,request.instant),
  boundary:P.boundaryTable(r),balance:P.balanceText(r),values:P.valueRows(r),warnings:P.warningsOf(r),scale:s,
  profiles:(r.contact?.pairs??[]).map(p=>{const pr=P.profileOf(r,p.name);return {...pr,legend:P.marksLegend(r,p.name),svg:V.profileSvg(pr)};}),
  outline:P.outlineOf(r,s).deformed,
  bars:r.fields.map(f=>{const m=P.fieldModel(r,f.name);return {name:f.name,min:m.min,max:m.max,absent:!!m.absent,absentNote:m.absentNote??null};})};
}else if(a==='strings'){
 answer=[P.STRINGS,C.STRINGS];
}else if(a==='confirm'){
 let ran=0;const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url){if(url==='/api/physics2d/check')return {ok:true,adapter:C.ID,estimated_triangles:1,estimated_seconds:request.estimate};
   if(url==='/api/physics2d/run'){ran++;return {run:'p2d-1'};}return {};},
  async get(url){return url.endsWith('/record')?{result:P.RECORD,adapter:C.ID,document:request.doc}:{run:'p2d-1',status:'done',seconds:1};}};
 const view=V.createPhysics2dView(ctx);view.open(request.doc);await new Promise(r=>setTimeout(r,0));
 await view.run();answer={asked:view.asking(),ran};
}else if(a==='check'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={error:e.message};}
}else if(a==='edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}answer={doc:d};}
 catch(e){answer={error:e.message};}
}else if(a==='fields'){
 const {name}=C.entryOf(request.doc);
 answer=C.rows(request.doc).flatMap(([row,,,fields])=>fields.map(f=>({row,label:f.label,
  path:(f.root?(f.root.length?f.root:[]):['physics',name]).concat(f.path).join('.'),quantity:f.quantity??null,
  kind:Array.isArray(f.kind)?'choice':f.kind??'quantity'})));
}else if(a==='settings'){
 const h={esc:x=>String(x),input:(n,label,v)=>`[${label}=${v}]`,select:(n,label)=>`[${label}]`,form:(attr,legend,body)=>body,refusedAt:()=>''};
 answer=C.settingsOf(request.doc,request.row,h);
}else if(a==='rows'){
 answer=C.treeRows(request.doc,request.refusal??null);
}else if(a==='paths'){
 answer=request.paths.map(p=>C.rowOfPath(request.doc,p));
}else if(a==='unsettled'){
 answer=C.unsettledLines(request.unsettled);
}else if(a==='probe'){
 const r=at();answer=request.points.map(p=>P.probeText(r,request.field,p));
}else if(a==='apply_unchanged'){
 // each row's form as the page shows it (stub helpers capturing each field's shown text), submitted unchanged
 answer=C.rows(request.doc).filter(r=>r[3].length).map(([row])=>{
  const values={},h={esc:x=>String(x),input:(name,label,value)=>{values[name]=String(value??'');return '';},
   select:(name,label,options,value)=>{values[name]=value;return '';},form:()=> '',refusedAt:()=>''};
  C.settingsOf(request.doc,row,h);
  try{const out=C.setRow(request.doc,row,values);return {row,values,same:P.canonicalJson(out)===P.canonicalJson(request.doc)};}
  catch(e){return {row,values,same:false,error:e.message};}
 });
}else if(a==='refused'){
 const row=C.rowOfPath(request.doc,request.refusal.path);
 answer={row,refused:refusedIn(C.settingsOf(request.doc,row,V.settingsHelpers(r=>r===row?request.refusal.detail:null))),
  tree:C.treeRows(request.doc,request.refusal)};
}else if(a==='run_refused'){
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url){if(url==='/api/physics2d/check')return {ok:true,adapter:C.ID,estimated_triangles:1,estimated_seconds:1};
   if(url==='/api/physics2d/run')return {run:'p2d-1'};return {};},
  async get(){return {run:'p2d-1',status:'failed',error:request.error};}};
 const view=V.createPhysics2dView(ctx);view.open(request.doc);await new Promise(r=>setTimeout(r,0));
 for(const [name,...args] of request.ops){view.edit(d=>SETTERS[name](d,...args));await new Promise(r=>setTimeout(r,0));}
 const edited=view.document(),editRefusal=view.refusal();
 await view.run();
 const refusal=view.refusal(),doc=view.document(),selection=view.selection();
 // the view's own rule (its settings helpers): the refusal's words at the row its path names
 const helpers=V.settingsHelpers(row=>refusal&&C.rowOfPath(doc,refusal.path)===row?refusal.detail:null);
 answer={doc:edited,editRefusal,refusal,selection,refused:refusedIn(C.settingsOf(doc,selection,helpers)),tree:C.treeRows(doc,refusal)};
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
