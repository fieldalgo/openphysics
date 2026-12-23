// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_richards.py: reads one JSON request on stdin, runs the 2D physics
// page modules (workspace-physics2d.mjs with every adapter, the view, the Richards page module) on it and writes one
// JSON answer on stdout. Actions:
//   tables_every {record}                -> per instant: the slider's words, value rows, balance, boundary table
//   tables   {record, instant?}          -> the boundary table, value rows, warnings, history, kept note at one instant
//   strings                              -> the shell's and the adapter's words
//   confirm  {doc, check}                -> S9 on a stubbed server: whether Run asked first, and the check lines
//   edit     {doc, ops, menus?}          -> {doc} or {error}
//   fields   {doc}                       -> each row field's document path, the reader's quantity and its kind
//   settings {doc, row, record?, menus?} -> a row's settings HTML on the view's own helpers
//   rows     {doc, refusal?, record?}    -> the tree rows
//   paths    {doc, paths}                -> the tree row each refusal or warning path names
//   curves   {model, heads?}             -> the page's soil in SI, θ and K at the heads, the air-entry factor, the
//                                           curves' SVG paths and words
//   render   {doc, record, instant?, refusal?} -> the view's real render after a stubbed run returned the record:
//                                           the results HTML, the tree HTML and the settings HTML
//   late     {doc, op, path}             -> a refusal for the text before an edit: what the edited document shows
//   check_record {record}                -> {ok} or {error}: the shell's record check
//   conditions                           -> the condition-type table
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const V=await import(root+'workspace-physics2d-view.mjs');      // registers every adapter
const R=await import(root+'workspace-physics2d-richards.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
if(request.menus)R.useMenus(request.menus);   // the server's /api/quantities, as the shell passes it
const SETTERS={setRow:R.setRow,setLaw:R.setLaw,setBoundary:R.setBoundary,addCondition:R.addCondition,setGravity:R.setGravity,
 setWaterTable:R.setWaterTable,setResolutionCheck:R.setResolutionCheck,setSubdivision:R.setSubdivision,setAccept:R.setAccept,setType:R.setType};
const at=()=>request.instant===undefined?request.record:P.atInstant(request.record,request.instant);

// a small stand-in for the browser: enough for the view's render (its HTML is what the tests read)
function stub(){const fn=function(){};return new Proxy(fn,{get:(t,k)=>k==='getBoundingClientRect'?()=>({width:400,height:300,left:0,top:0}):
 k==='getContext'?()=>null:k==='querySelectorAll'?()=>[]:k===Symbol.toPrimitive?()=>'':k==='then'?undefined:(k in t?t[k]:stub()),set:()=>true,apply:()=>stub()});}
function host(){const h={innerHTML:'',textContent:'',hidden:false,dataset:{},classList:{toggle(){}},querySelector:()=>stub(),querySelectorAll:()=>[],
 setAttribute(){},addEventListener(){},focus(){}};return h;}
function browser(){
 const hosts={};
 globalThis.document={querySelector:()=>host(),querySelectorAll:()=>[],createElement:()=>stub()};
 globalThis.ResizeObserver=class{observe(){} disconnect(){}};
 globalThis.requestAnimationFrame=()=>0;globalThis.CSS={escape:s=>String(s)};
 globalThis.fetch=async()=>({ok:true,json:async()=>[]});
 return {$:id=>hosts[id]??=host(),hosts};
}

let answer;
const a=request.action;
if(a==='tables'){
 const r=at();
 answer={kept:P.keptText(request.record),instants:P.instantsOf(request.record),
  point:request.instant===undefined?null:P.instantText(request.record,request.instant),history:P.historyOf(r),
  boundary:P.boundaryTable(r),balance:P.balanceText(r),values:P.valueRows(r),warnings:P.warningsOf(r),
  absent:r.fields.map(f=>P.fieldModel(r,f.name).absent??false)};
}else if(a==='tables_every'){
 answer=Array.from({length:Math.max(1,P.instantsOf(request.record))},(_,k)=>{const r=P.instantsOf(request.record)?P.atInstant(request.record,k):request.record;
  return {point:P.instantsOf(request.record)?P.instantText(request.record,k):null,values:P.valueRows(r),balance:P.balanceText(r),
   boundary:P.boundaryTable(r),rows:r.boundary?.rows??null,raw_values:r.values};});
}else if(a==='strings'){
 answer=[P.STRINGS,R.STRINGS];
}else if(a==='conditions'){
 answer={conditions:R.CONDITIONS,options:R.settingsOf(request.doc,request.row,V.settingsHelpers(),null)};
}else if(a==='confirm'){
 let ran=0;const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url){if(url==='/api/physics2d/check')return request.check;
   if(url==='/api/physics2d/run'){ran++;return {run:'p2d-1'};}return {};},
  async get(url){return url.endsWith('/record')?{result:P.RECORD,adapter:R.ID,document:request.doc}:{run:'p2d-1',status:'done',seconds:1};}};
 const view=V.createPhysics2dView(ctx);view.open(request.doc);await new Promise(r=>setTimeout(r,0));
 await view.run();const asked=view.asking();
 answer={asked,ran,lines:R.checkLines(view.checked()),checked:view.checked()};
}else if(a==='edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}answer={doc:d,text:JSON.stringify(d)};}
 catch(e){answer={error:e.message};}
}else if(a==='fields'){
 const {name}=R.entryOf(request.doc);
 answer=R.rows(request.doc).flatMap(([row,,,fields])=>fields.map(f=>({row,label:f.label,
  path:(f.root?(f.root.length?f.root:[]):['physics',name]).concat(f.path).join('.'),quantity:f.quantity??null,
  kind:f.kind??'quantity',optional:!!f.optional})));
}else if(a==='settings'){
 const refusal=request.refusal??null;
 const h=V.settingsHelpers(row=>refusal&&R.rowOfPath(request.doc,refusal.path)===row?refusal.detail:null);
 answer=R.settingsOf(request.doc,request.row,h,request.record??null);
}else if(a==='rows'){
 answer=R.treeRows(request.doc,request.refusal??null,request.record??null);
}else if(a==='paths'){
 answer=request.paths.map(p=>R.rowOfPath(request.doc,p));
}else if(a==='curves'){
 const soil=R.soilOf(request.model),heads=request.heads??R.CURVE_HEADS;
 if(soil.missing)answer={missing:soil.missing};
 else{const c=R.curvesSvg(soil),paths=[...c.svg.matchAll(/points="([^"]*)"/g)].map(m=>m[1]);
  answer={soil,heads,theta:heads.map(h=>R.thetaOf(soil,h)),k:heads.map(h=>R.conductivityOf(soil,h)),
   factor:soil.law==='van_genuchten_mualem'&&soil.hs!==null&&soil.hs!==undefined?R.airEntry(soil).factor:null,
   notes:c.notes,paths,svg:c.svg,curves:c.curves};}
}else if(a==='render'){
 const b=browser(),rec=request.record;
 const ctx={ui:{page:'Model'},notice(){},$:b.$,applications(){},
  async request(url){if(url==='/api/physics2d/check')return {ok:true,adapter:R.ID};if(url==='/api/physics2d/run')return {run:'p2d-1'};return {};},
  async get(url){return url.endsWith('/record')?rec:{run:'p2d-1',status:'done',seconds:1};}};
 let view;ctx.render=()=>view?.renderPage();
 view=V.createPhysics2dView(ctx);view.open(request.doc);await new Promise(r=>setTimeout(r,0));
 await view.run();if(request.instant!==undefined)view.showInstant(request.instant);
 if(request.row){view.renderPage();}
 view.renderPage();
 answer={results:b.$('canvas').innerHTML,tree:b.$('tree').innerHTML,settings:b.$('inspector').innerHTML,records:view.records().length,status:view.status()};
}else if(a==='late'){
 const ran=[];let release;const late=new Promise(r=>{release=r;});
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url,body){if(url==='/api/physics2d/check')return {ok:true,adapter:R.ID};
   if(url==='/api/physics2d/run'){ran.push(body.doc);return {run:`p2d-${ran.length}`};}return {};},
  async get(url){if(url.endsWith('/record'))return {result:P.RECORD,adapter:R.ID,document:ran.at(-1)};
   return ran.length===1?late:{run:'p2d-2',status:'done',seconds:1};}};
 const tick=()=>new Promise(r=>setTimeout(r,0));
 const view=V.createPhysics2dView(ctx);view.open(request.doc);await tick();
 const first=view.run();await tick();await tick();
 view.edit(d=>SETTERS[request.op[0]](d,...request.op.slice(1)));await tick();
 release({run:'p2d-1',status:'failed',error:{detail:'refused for the earlier text.',code:'E-DOMAIN',path:request.path}});await first;
 answer={refusal:view.refusal(),status:view.status(),rows:R.treeRows(view.document(),view.refusal()),ran:ran.length};
}else if(a==='check_record'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={ok:false,error:e.message};}
}else answer={error:`no action ${a}`};
process.stdout.write(JSON.stringify(answer,(k,v)=>typeof v==='number'&&!Number.isFinite(v)?String(v):v));
