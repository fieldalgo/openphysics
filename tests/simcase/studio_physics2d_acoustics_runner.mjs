// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d_acoustics.py: reads one JSON request on stdin, runs the 2D
// physics page modules (workspace-physics2d.mjs with every adapter, the view's I–V graph, the session) on it and
// writes one JSON answer on stdout. Actions:
//   tables   {record, instant?, range?} -> the boundary table, balance line, value rows, warnings, the slider's words,
//                                         the kept note, the history and each field's colour model (N3, S15–S19)
//   strings                              -> the shell's and the adapter's words
//   confirm  {doc, estimate, confirm?}   -> S9 on a stubbed server: whether Run asked first, and how many runs started
//   check    {record}                    -> {ok} or {error}: the shell's record check
//   edit     {doc, ops}                  -> {doc} or {error}
//   fields   {doc}                       -> each row field's document path, the reader's quantity and its kind
//   apply_unchanged {doc, menus?}       -> every row's form submitted with the values it shows: the document text
//                                         after each (byte-identical to the input when nothing changed)
//   settings {doc, row, menus?}          -> a row's settings as text (each input's label)
//   form     {doc, row, layout?, refusal?, fill?} -> the row's forms as the user sees them, on the shell's own rules for
//                                         fields that belong to a choice: [{attr, fields: [{name, label, hint, value,
//                                         options?, needs, more, shown}]}]; `fill` {name: value} are the choices made
//   html     {doc, row, layout?}         -> the row's settings as the shell writes them
//   submit   {doc, row, layout?, fill?, form?} -> {doc} or {error}: the user fills fields that show and applies the form
//                                         (bindSettingsOf, as the page binds it); a field that is hidden cannot be filled
//   remove   {doc, row, layout?, button?} -> {doc, says, buttons}: the row's Remove button (the one of that name) pressed,
//                                         the words beside it, and the names of all of them
//   rows     {doc, refusal?}             -> the tree rows
//   paths    {doc, paths}                -> the tree row each refusal or warning path names
//   session  {doc, runs}                 -> {text} or {error}; read {text} -> {document, runs}
//   probe    {record, instant?, field, points} -> the probe texts
//   values   {record, instant?, field, points} -> the field's value at each point (NaN as 'nan')
//   bands    {record}                    -> the graphs over frequency and the tables of the one-third octave bands
//   cut      {record, from, to}          -> the cut line's rows: the region and the frame's displacement
//   spectrum {record}                    -> the history over frequency as the view draws it (its SVG)
//   paint    {record, instant?, field, range?, width, height} -> per pixel the value painted (NaN: masked) and the
//                                         colour of a few pixels, on a transform fitted to the mesh
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const V=await import(root+'workspace-physics2d-view.mjs');      // registers every adapter
const C=await import(root+'workspace-physics2d-acoustics.mjs');
const S=await import(root+'workspace-physics2d-session.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
if(request.menus)C.useMenus(request.menus);   // the server's /api/quantities, as the shell passes it
const SETTERS={setRow:C.setRow,setFrequencies:C.setFrequencies,setBoundary:C.setBoundary,addBoundary:C.addBoundary,setSlipWalls:C.setSlipWalls,
 setTransmission:C.setTransmission,setAbsorption:C.setAbsorption,setType:C.setType};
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
}else if(a==='tables_every'){
 answer=Array.from({length:P.instantsOf(request.record)},(_,k)=>{const r=P.atInstant(request.record,k);
  return {point:P.instantText(request.record,k),values:P.valueRows(r),balance:P.balanceText(r),boundary:P.boundaryTable(r)};});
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
 // a run refused after the document was edited ({doc, op: [setter, ...args], path}): what the edited document shows, and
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
 view.edit(d=>SETTERS[request.op[0]](d,...request.op.slice(1)));await tick();
 const before=view.selection();
 release({run:'p2d-1',status:'failed',error:{detail:'refused for the earlier text.',code:'E-CONTRACT',path:request.path}});await first;
 const after={refusal:view.refusal(),selectionKept:view.selection()===before,status:view.status(),
  rows:C.treeRows(view.document(),view.refusal())};
 await view.run();
 answer={...after,ran:ran.length,second:ran[1]??null,records:view.records().length};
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
}else if(a==='apply_unchanged'){
 // each row's settings rendered on stub helpers that keep the values shown, then submitted as the page binds them
 let forms=[],current=null;
 const h={esc:x=>String(x),input:(n,label,v)=>{current[n]=String(v??'');return '';},select:(n,label,opts,v)=>{current[n]=String(v??'');return '';},
  form:(attr,legend,body)=>'',refusedAt:()=>'',more:(t,html)=>'',when:(needs,now,html)=>html(),layout:()=>request.layout??null};
 const wrap=h.form;h.form=(attr,legend,body)=>{forms.push({attr,values:current});current={};return wrap(attr,legend,body);};
 const before=JSON.stringify(request.doc),out=[];
 for(const [row] of C.rows(request.doc)){forms=[];current={};C.settingsOf(request.doc,row,h);
  for(const {attr,values} of forms){const key=(/="([^"]*)"/.exec(attr)??[])[1];let d=request.doc;
   try{
    if(attr.startsWith('data-ac-row'))d=C.setRow(d,key,values);
    else if(attr.startsWith('data-ac-frequency'))d=C.setFrequency(d,values);
    else if(attr.startsWith('data-ac-boundary'))d=C.setBoundary(d,key,values.condition,values.value);
    else if(attr.startsWith('data-ac-walls'))d=C.setSlipWalls(d,values.walls);
    else if(attr.startsWith('data-ac-transmission'))d=C.setTransmission(d,values.from,values.to);
    else if(attr.startsWith('data-ac-absorption'))d=C.setAbsorption(d,values.at);
    else if(attr.startsWith('data-ac-plate'))d=C.setPlate(d,key,values);
    else if(attr.startsWith('data-ac-screen'))d=C.setScreen(d,key,values);
    else if(attr.startsWith('data-ac-porous'))d=C.setAbsorber(d,key,values,request.layout??null);
    else continue;
    out.push({row,form:attr,same:JSON.stringify(d)===before});
   }catch(e){out.push({row,form:attr,error:e.message});}}}
 answer=out;
}else if(a==='form'||a==='submit'||a==='remove'){
 const forms=[],needs=[],buttons=[];let current=[],more=null;
 const real=V.settingsHelpers(row=>request.refusal&&C.rowOfPath(request.doc,request.refusal.path)===row?request.refusal.detail:null);
 const add=f=>{current.push({...f,needs:needs.map(x=>x),more});return '';};
 const h={...real,layout:()=>request.layout??null,refusal:()=>request.refusal??null,
  input:(name,label,value,extra='',hint='')=>add({name,label,hint,value:String(value??'')}),
  select:(name,label,options,value)=>add({name,label,hint:'',value:String(options.some(([v])=>v===value)?value:options[0]?.[0]??''),options}),
  when:(n,now,html)=>{needs.push(n);const out=html();needs.pop();return out;},
  more:(title,html,open=false)=>{const own=typeof html==='function';const before=more;more={title,open};const text=own?html():html;more=before;
   for(const m of text.matchAll(/<button[^>]*data-ac-remove="([^"]*)" data-ac-name="([^"]*)"/g))buttons.push({dataset:{acRemove:m[1],acName:m[2]},says:text.replace(/<[^>]*>/g,' ')});return text;},
  form:(attr,legend,body)=>{const hidden=[...body.matchAll(/<input type="hidden" name="([^"]*)" value="([^"]*)">/g)].map(m=>[m[1],m[2].replace(/&quot;/g,'"').replace(/&amp;/g,'&')]);
   forms.push({attr,fields:current,hidden});current=[];return '';}};
 const html=C.settingsOf(request.doc,request.row,h);
 for(const f of forms){const now=Object.fromEntries(f.fields.filter(x=>x.options).map(x=>[x.name,x.value]));
  const see=()=>f.fields.forEach(x=>{x.shown=x.needs.every(n=>V.choiceHolds(n,now));});see();
  const fill={...(request.fill??{})};let moved=true;                       // choices first: a choice can show the next one
  while(moved){moved=false;for(const x of f.fields)if(x.name in fill&&x.shown){if(x.options&&!x.options.some(([v])=>v===fill[x.name]))throw new Error(`${x.name} does not offer ${fill[x.name]}`);
   x.value=fill[x.name];if(x.options)now[x.name]=x.value;delete fill[x.name];see();moved=true;}}
  f.left=Object.keys(fill);}
 const doc=()=>request.doc;let result=null;
 const edit=fn=>{try{result={doc:fn(doc())};}catch(e){result={error:e.message};}};
 globalThis.FormData=class{constructor(f){this.list=f.hidden.concat(f.fields.filter(x=>x.shown).map(x=>[x.name,x.value]));}get(k){return this.list.find(([n])=>n===k)?.[1]??null;}entries(){return this.list[Symbol.iterator]();}};
 const camel=k=>k.replace(/-([a-z])/g,(_,c)=>c.toUpperCase());
 for(const b of buttons)b.dataset.acLayout=JSON.stringify(request.layout??null);
 for(const f of forms){f.dataset={};for(const m of f.attr.matchAll(/data-([\w-]+)(?:="([^"]*)")?/g))f.dataset[camel(m[1])]=(m[2]??'').replace(/&quot;/g,'"').replace(/&amp;/g,'&');}
 C.bindSettingsOf({querySelectorAll:sel=>{const k=camel(/^\[data-([\w-]+)\]$/.exec(sel)[1]);return k==='acRemove'?buttons:forms.filter(f=>k in f.dataset);}},edit);
 if(a==='form')answer={forms:forms.map(({attr,fields,left})=>({attr,fields,left})),text:html.replace(/<[^>]*>/g,' ')};
 else if(a==='remove'){if(!buttons.length)answer={error:'no Remove button'};else{const b=request.button?buttons.find(x=>x.dataset.acName===request.button):buttons[0];b.onclick();answer={...result,says:b.says,buttons:buttons.map(x=>x.dataset.acName)};}}
 else{const f=forms[request.form??0];if(!f)answer={error:'no form'};
  else if(f.left.length)answer={error:`the form does not show ${f.left.join(', ')}`};
  else{f.onsubmit({preventDefault(){}});answer=result;}}
}else if(a==='html'){
 answer=C.settingsOf(request.doc,request.row,{...V.settingsHelpers(),layout:()=>request.layout??null});   // the shell's own helpers
}else if(a==='settings'){
 // the settings HTML of a row, on stub helpers that print each input's label
 const h={esc:x=>String(x),input:(n,label,v)=>`[${label}=${v}]`,select:(n,label)=>`[${label}]`,form:(attr,legend,body)=>body,refusedAt:()=>'',more:(t,html)=>html,when:(needs,now,html)=>html(),layout:()=>request.layout??null};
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
}else if(a==='values'){
 const r=at();answer=request.points.map(p=>{const v=P.fieldAt(r,request.field,p);return v===null?null:Number.isNaN(v)?'nan':v;});
}else if(a==='cut'){
 // the cut line's rows through a record: {region, u: the frame's displacement or null}
 const {cutLine}=await import(root+'workspace-physics2d-cutline.mjs');
 answer=cutLine(at(),request.from,request.to).rows.map(r=>({region:r.region,u:r.values.frame_displacement_magnitude}));
}else if(a==='spectrum'){
 const r=at(),h=P.historyOf(r);answer={history:h,svg:V.spectrumSvg(h,{at:request.at??null})};
}else if(a==='bands'){
 const h=P.historyOf(at());answer={svg:V.spectrumSvg(h,{}),table:V.bandTables(h)};
}else if(a==='check_record'){
 try{P.checkRecord(request.record);answer={ok:true};}catch(e){answer={ok:false,error:e.message};}
}else if(a==='dropped'){
 // a frequency without fields: its note, the pixels painted, the probe at the domain's centre, the kept-fields words
 const r=at(),f=r.default_field,w=40,h=40,image={width:w,height:h,data:new Uint8ClampedArray(4*w*h)};
 const d=P.meshOf(r).domain,tr=P.makeTransform(d,w,h,{margin:0}),c=[(d.xmin+d.xmax)/2,(d.ymin+d.ymax)/2];
 answer={note:P.fieldModel(r,f).absentNote??null,painted:P.paintField(image,r,f,tr),probe:P.probeText(r,f,c),
  kept:P.keptText(request.record),vector:r.vector??null};
}else if(a==='paint'){
 const r=at(),w=request.width,h=request.height,image={width:w,height:h,data:new Uint8ClampedArray(4*w*h)},sample=new Float64Array(w*h).fill(Infinity);
 const tr=P.makeTransform(P.meshOf(r).domain,w,h,{margin:0});
 P.paintField(image,r,request.field,tr,{sample,range:request.range??'all'});
 const colours=(request.pixels??[]).map(([x,y])=>{const o=4*(y*w+x);return [image.data[o],image.data[o+1],image.data[o+2]];});
 answer={sample:[...sample].map(v=>Number.isNaN(v)?'nan':v===Infinity?null:v),colours,
  world:(request.pixels??[]).map(([x,y])=>tr.toWorld([x+0.5,y+0.5]))};
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
