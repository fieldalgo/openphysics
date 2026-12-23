// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page, every adapter (2026-12-23, after the same defect on three pages): open each shipped example
// of each registered adapter, select each tree row, and submit each of its forms unchanged through the adapter's own
// settingsOf and bindSettingsOf. The document must stay byte-identical (JSON.stringify, key order included), and Apply
// must not refuse it. The forms are parsed from the adapter's HTML into a small fake DOM (forms, inputs, selects,
// buttons; attribute selectors; FormData); a page added later is checked here without a change to this file.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const STATIC=path.resolve(__dirname,'../../packages/simcase/src/simcase/studio/static');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,V;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});

const unescape=s=>s.replace(/&quot;/g,'"').replace(/&#39;/g,"'").replace(/&lt;/g,'<').replace(/&gt;/g,'>').replace(/&amp;/g,'&');
const attrsOf=text=>{const out={};for(const m of text.matchAll(/([\w-]+)(?:="([^"]*)")?/g))out[m[1]]=m[2]===undefined?'':unescape(m[2]);return out;};
const camel=k=>k.replace(/-([a-z])/g,(_,c)=>c.toUpperCase());
function element(tag,attrs){
 const dataset={};for(const [k,v] of Object.entries(attrs))if(k.startsWith('data-'))dataset[camel(k.slice(5))]=v;
 const listeners={};
 return {tag,attrs,dataset,value:attrs.value??'',checked:'checked' in attrs,children:[],listeners,
  getAttribute:k=>attrs[k]??null,hasAttribute:k=>k in attrs,
  addEventListener(type,fn){(listeners[type]??=[]).push(fn);},
  querySelectorAll(sel){return select(this.children,sel);},querySelector(sel){return select(this.children,sel)[0]??null;}};
}
/** '[data-x]', '[data-x="v"]', 'tag', 'tag[data-x]', then ':not([data-y])' (each part may repeat), comma lists. */
function matches(el,sel){
 const has=(a,v)=>a in el.attrs&&(v===undefined||el.attrs[a]===v);
 return sel.split(',').some(part=>{const m=/^\s*([a-z]*)((?:\[[^\]]+\])*)((?::not\(\[[^\]]+\]\))*)\s*$/.exec(part);if(!m)throw new Error(`selector ${part} is not covered`);
  if(m[1]&&m[1]!==el.tag)return false;
  for(const a of m[2].matchAll(/\[([\w-]+)(?:="([^"]*)")?\]/g))if(!has(a[1],a[2]))return false;
  for(const a of m[3].matchAll(/\[([\w-]+)(?:="([^"]*)")?\]/g))if(has(a[1],a[2]))return false;
  return true;});
}
const select=(list,sel)=>list.filter(el=>matches(el,sel));
/** The forms and their controls of an HTML string, as a host element. */
function host(html){
 const all=[],forms=[];let form=null,sel=null;
 for(const m of html.matchAll(/<(\/?)(form|input|select|option|button|textarea)\b([^>]*)>/g)){
  const [,close,tag,rest]=m;
  if(close){if(tag==='form')form=null;if(tag==='select')sel=null;continue;}
  const el=element(tag,attrsOf(rest));
  // its controls never read as unchanged, so that the edit behind each form is still made and must be none
  if(tag==='form'){el.elements=[{name:'any',value:'',defaultValue:null}];forms.push(el);form=el;all.push(el);continue;}
  if(tag==='option'){if(sel){sel.options.push(el);if('selected' in el.attrs)sel.value=el.attrs.value??'';}continue;}
  if(tag==='select'){el.options=[];sel=el;}
  all.push(el);if(form)form.children.push(el);
 }
 for(const el of all)if(el.tag==='select'&&!el.options.some(o=>'selected' in o.attrs))el.value=el.options[0]?.attrs.value??'';
 return {forms,all,querySelectorAll:s=>select(all,s),querySelector:s=>select(all,s)[0]??null};
}
global.FormData=class{
 constructor(form){this.list=[];for(const c of form.children){const name=c.attrs.name;if(name===undefined||c.tag==='button')continue;
  if(c.tag==='input'&&(c.attrs.type==='checkbox'||c.attrs.type==='radio')){if(c.checked)this.list.push([name,c.attrs.value??'on']);continue;}
  this.list.push([name,c.value]);}}
 get(k){return this.list.find(([n])=>n===k)?.[1]??null;} getAll(k){return this.list.filter(([n])=>n===k).map(([,v])=>v);}
 has(k){return this.list.some(([n])=>n===k);} entries(){return this.list[Symbol.iterator]();} [Symbol.iterator](){return this.list[Symbol.iterator]();}
};
/** Where two texts first differ, with a little of each around it. */
const firstChange=(a,b)=>{let i=0;while(i<a.length&&a[i]===b[i])i++;return `…${a.slice(Math.max(0,i-40),i+60)}… became …${b.slice(Math.max(0,i-40),i+60)}…`;};
const examplesOf=a=>JSON.parse(fs.readFileSync(path.join(STATIC,path.basename(a.examplesUrl)),'utf8'));

/** Every row's forms of one document, submitted as shown: what changed or was refused goes to `found`. */
function submitAll(a,name,document,seen,found){
 const helpers=V.settingsHelpers(),doc=JSON.parse(JSON.stringify(document)),text=JSON.stringify(doc);
 for(const [row] of a.treeRows(doc,null,null)){
  const h=host(a.settingsOf(doc,row,helpers,null)??'');
  if(!h.forms.length)continue;
  const results=[];
  a.bindSettingsOf(h,(fn)=>{try{results.push({doc:fn(JSON.parse(text))});}catch(e){results.push({error:e.message});}});
  for(const f of h.forms){
   const submit={preventDefault(){},target:f,currentTarget:f};
   const before=results.length;
   if(typeof f.onsubmit==='function')f.onsubmit(submit);
   for(const fn of f.listeners.submit??[])fn(submit);
   const where=`${a.id} · ${name} · row ${row} · form ${Object.keys(f.attrs).join(' ')}`;
   assert.ok(results.length>before,`${where}: the form is bound to an edit`);
   for(const r of results.slice(before)){
    if(r.error!==undefined)found.push(`${where}: Apply alone refused: ${r.error}`);
    else if(JSON.stringify(r.doc)!==text)found.push(`${where}: Apply alone changed the document: ${firstChange(text,JSON.stringify(r.doc))}`);
   }
   seen.push(where);
  }
 }
}

test('every adapter: every shipped example, every row, every form submitted unchanged leaves the document byte-identical',()=>{
 const seen=[],found=[];
 const adapters=P.adapters();
 assert.ok(adapters.length>=4,`the adapters are registered (${adapters.map(a=>a.id)})`);
 for(const a of adapters)for(const ex of examplesOf(a))submitAll(a,ex.name,ex.document,seen,found);
 assert.deepEqual(found,[],found.join('\n'));
 assert.ok(seen.length>=20,`forms submitted: ${seen.length}`);
});

const PROFILES=[
 [{profile:'fully_developed',mean_velocity:['1 mm/s','0 mm/s']},'(fully developed, mean (1 mm/s, 0 mm/s))'],
 [{profile:'fully_developed',mean_velocity:{unit:'mm/s',values:[1,0]}},'(fully developed, mean (1, 0 mm/s))'],
 [{profile:'table',position:[['0 mm','0 mm'],['0 mm','1 mm']],values:[['0 m/s','0 m/s'],['1 m/s','0 m/s']]},'(a table of 2 points)']];
test('a velocity profile is shown in words, survives an unchanged form and is replaced by a velocity entered there',()=>{
 for(const [id,row,flow] of [['flow2d','boundaries.left',e=>e],['conjugate2d','flow.left',e=>e.flow]]){
  const a=P.adapters().find(x=>x.id===id),ex=examplesOf(a).find(x=>Array.isArray(flow(Object.values(x.document.physics)[0]).prescribed_velocity.left));
  for(const [value,words] of PROFILES){
   const doc=JSON.parse(JSON.stringify(ex.document)),found=[],seen=[];
   flow(Object.values(doc.physics)[0]).prescribed_velocity.left=value;
   submitAll(a,ex.name,doc,seen,found);
   assert.deepEqual(found,[]);
   const text=a.treeRows(doc,null,null).find(r=>r[0]===row)[2];
   assert.ok(text.endsWith(words)&&!text.includes('undefined'),text);
   const html=a.settingsOf(doc,row,V.settingsHelpers(),null),h=host(html);
   assert.ok(html.includes('A velocity profile.')&&!html.includes('undefined'),html);
   for(const c of h.forms[0].children)if(c.attrs.name==='c0')c.value='2 m/s';else if(c.attrs.name==='c1')c.value='0 m/s';
   let out=null;
   a.bindSettingsOf(h,fn=>{out=fn(doc);});
   h.forms[0].onsubmit({preventDefault(){}});
   assert.deepEqual(flow(Object.values(out.physics)[0]).prescribed_velocity.left,['2 m/s','0 m/s']);
  }
 }
});
