// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's page of plates and shells (workspace-shell-view.mjs) driven without a browser: another document opened during a
// check or a run, a document edited after its run, a material whose name has a dot. Each test fails on the page as it was
// on 2026-12-23. The page's hosts are stand-ins that keep the HTML and find what was bound; three.js, which the page
// imports from the server's /vendor, is an empty module and no canvas is drawn.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {registerHooks}=require('node:module');
registerHooks({resolve:(specifier,context,next)=>specifier.startsWith('/vendor/three-')?{url:'data:text/javascript,',shortCircuit:true}:next(specifier,context)});
const DIR='../../packages/simcase/src/simcase/studio/static/';
const record=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures',`shell-${name}-run-record.json`),'utf8'));
const PLATE=record('plate-mindlin'),PLIES=record('plate-three-ply');
const tick=()=>new Promise(r=>setTimeout(r,0));
let V;
test.before(async()=>{V=await import(DIR+'workspace-shell-view.mjs');});

const unescape=s=>s.replace(/&(amp|lt|gt|quot|#39);/g,(_,k)=>({amp:'&',lt:'<',gt:'>',quot:'"','#39':"'"})[k]);
/** An element that keeps its HTML; querySelectorAll('[data-x]') gives one stand-in per occurrence, kept until the HTML changes. */
function host(){
 let html='',found=new Map();
 return {dataset:{},classList:{toggle(){}},get innerHTML(){return html;},set innerHTML(v){html=v;found=new Map();},
  querySelectorAll(selector){
   const attribute=/^\[([\w-]+)\]$/.exec(selector)?.[1];if(!attribute)return [];
   if(!found.has(selector)){const key=attribute.slice(5).replace(/-(\w)/g,(_,c)=>c.toUpperCase());
    found.set(selector,[...html.matchAll(new RegExp(` ${attribute}(?:="([^"]*)")?(?=[ >])`,'g'))].map(m=>({dataset:{[key]:unescape(m[1]??'')},addEventListener(){}})));}
   return found.get(selector);},
  querySelector(selector){return selector==='[data-shell-canvas]'?null:this.querySelectorAll(selector)[0]??null;}};
}
/** The page with a server whose answers are given by hand: take(part) gives the oldest request to it. */
function page(){
 const hosts={},$=id=>hosts[id]??=host(),calls=[],ui={page:'Model'};
 const ask=(url,body)=>new Promise((answer,fail)=>calls.push({url,body,answer,fail}));
 globalThis.document={querySelector:()=>host(),querySelectorAll:()=>[]};
 globalThis.requestAnimationFrame=()=>{};
 globalThis.FormData=class{constructor(form){this.form=form;}get(name){return this.form.values[name];}};
 globalThis.fetch=async()=>({ok:true,json:async()=>[]});
 const view=V.createShellView({$,ui,notice(){},request:ask,get:url=>ask(url),render:()=>view.renderPage(),applications(){}});
 const take=async part=>{for(let i=0;i<400;i++){const k=calls.findIndex(c=>c.url.includes(part));if(k>=0)return calls.splice(k,1)[0];await new Promise(r=>setTimeout(r,5));}throw new Error(`no request to ${part}`);};
 return {view,$,take,async pass(){(await take('/check')).answer({ok:true,estimated_seconds:1,triangles:128});await tick();},
  select(key){const row=$('tree').querySelectorAll('[data-shell-select]').find(b=>b.dataset.shellSelect===key);assert.ok(row,`no row ${key}`);row.onclick();},
  /** The grid form of the page, filled in and applied. */
  async cells(nx,ny){this.select('cells');const form=$('inspector').querySelector('[data-shell-cells]');form.values={nx:String(nx),ny:String(ny)};
   const drawn=name=>unescape(new RegExp(`<input[^>]*name="${name}"[^>]*>`).exec($('inspector').innerHTML)[0].match(/ value="([^"]*)"/)[1]);
   form.elements=Object.entries(form.values).map(([name,value])=>({name,type:'number',value,defaultValue:drawn(name)}));form.onsubmit({preventDefault(){}});await this.pass();},
  text:()=>$('canvas').innerHTML+$('inspector').innerHTML,runOff:()=>/data-shell-run disabled/.test($('canvas').innerHTML)};
}
const REFUSED={status:'failed',error:{detail:'a refusal of the first document',path:'mesh.subdivision_count',code:'E-CONTRACT'}};

test('a late check of the document before does not refuse the one opened after it, nor give it its estimate',async()=>{
 for(const end of ['refused','lost']){
  const p=page();p.view.open(PLATE.document);const late=await p.take('/check');
  p.view.open(PLIES.document);await p.pass();
  if(end==='refused')late.answer({ok:false,detail:'a refusal of the first document',path:'mesh.subdivision_count'});else late.fail(new Error('a refusal of the first document'));
  await tick();assert.equal(p.view.refusal(),null);assert.ok(!p.text().includes('a refusal of the first document'));
 }
 const p=page();p.view.open(PLATE.document);await p.pass();assert.match(p.text(),/data-shell-run-estimate/);
 p.view.open(PLIES.document);assert.doesNotMatch(p.text(),/data-shell-run-estimate/);
});

for(const end of ['done','failed'])
 test(`a run that ends (${end}) after another document was opened leaves no trace in it`,async()=>{
  const p=page();p.view.open(PLATE.document);await p.pass();
  const run=p.view.run();(await p.take('/run')).answer({run:'r'});const poll=await p.take('/runs/r');
  p.view.open(PLIES.document);await p.pass();
  assert.match(p.text(),/data-shell-left-run/);assert.ok(p.runOff());                      // the server still runs the first one
  poll.answer(end==='done'?{status:'done',seconds:1}:REFUSED);await tick();
  if(end==='done')p.take('/record').then(c=>c.answer(structuredClone(PLATE)),()=>{});      // asked for by the old page only
  await run;
  assert.deepEqual(p.view.records(),[]);assert.equal(p.view.refusal(),null);
  assert.deepEqual(p.view.document(),PLIES.document);
  assert.ok(!p.text().includes('a refusal of the first document')&&!/Run 1 complete/.test(p.text()));
  assert.ok(!p.runOff()&&!/data-shell-left-run/.test(p.text()));
 });

test('a run\'s refusal is put at its row while the values are those that ran, and only told after an edit',async()=>{
 for(const edited of [false,true]){
  const p=page();p.view.open(PLATE.document);await p.pass();
  const run=p.view.run();(await p.take('/run')).answer({run:'r'});const poll=await p.take('/runs/r');
  if(edited)await p.cells(4,4);
  poll.answer(REFUSED);await run;
  assert.equal(p.view.refusal()?.path??null,edited?null:REFUSED.error.path);
  assert.ok(p.text().includes('a refusal of the first document'));
 }
});

test('a result says when the document has changed since, and stops saying it when the values are back',async()=>{
 const p=page();p.view.open(PLATE.document,{runs:[structuredClone(PLATE)]});await p.pass();
 assert.doesNotMatch(p.text(),/data-shell-stale/);
 const [nx,ny]=PLATE.document.mesh.subdivision_count;
 await p.cells(nx+1,ny);
 assert.match(p.text(),/data-shell-stale>The document has changed since Run 1\./);
 await p.cells(nx,ny);
 assert.doesNotMatch(p.text(),/data-shell-stale/);
});

test('a document rewritten in other units is the case that ran; a changed value is not',async()=>{
 const S=await import(DIR+'workspace-shell.mjs');
 for(const {document:doc} of [PLATE,PLIES,record('shell-roof')]){
  let other=S.switchUnits(doc,'length_unit','um');
  for(const [kind,units] of Object.entries(S.UNITS))other=S.switchUnits(other,kind,Object.keys(units).at(-1));
  assert.notDeepEqual(other,doc);assert.ok(S.sameCase(doc,other)&&S.sameCase(other,doc));
  const p=page();p.view.open(other,{runs:[{...structuredClone(PLATE),document:doc}]});await p.pass();assert.doesNotMatch(p.text(),/data-shell-stale/);
  const moved=structuredClone(other);moved.geometry.domain.xmax*=1+1e-12;assert.ok(!S.sameCase(doc,moved));
  const unread=structuredClone(doc);S.entryOf(unread).e.gauge_pressure={value:'1 Pa',accept:{}};
  const twice=structuredClone(unread);S.entryOf(twice).e.gauge_pressure.value='2 Pa';assert.ok(!S.sameCase(unread,twice));
 }
});

test('with ?lang=ko the notes about the run are Korean',async()=>{
 const p=page();globalThis.location={href:'http://127.0.0.1/?lang=ko'};
 try{
  p.view.open(PLATE.document,{runs:[structuredClone(PLATE)]});await p.pass();const [nx,ny]=PLATE.document.mesh.subdivision_count;await p.cells(nx+1,ny);
  assert.match(p.text(),/lang="ko" data-shell-stale>Run 1 뒤에 문서가 바뀌었습니다\./);
 }finally{delete globalThis.location;}
});

test('a material whose name has dots opens its settings',async()=>{
 const doc=JSON.parse(JSON.stringify(PLIES.document)),[name]=Object.keys(doc.materials);
 const dotted=JSON.parse(JSON.stringify(doc).replaceAll(JSON.stringify(name),'"IM7.8552.v2"'));
 const p=page();p.view.open(dotted);await p.pass();p.select('material.IM7.8552.v2');
 assert.ok(p.text().includes('data-shell-material="IM7.8552.v2"'));
});
