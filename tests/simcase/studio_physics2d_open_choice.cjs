// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page: the Problem types and Open example lists only choose, and each one's Open button opens
// the choice (WCAG 3.2.2: a change of a list's value, as the arrow keys make on a closed list, opens nothing).
//  O1 a change on either list opens nothing, and the choice is kept through a redraw;
//  O2 Open beside the example list opens the chosen example, and the list then shows it;
//  O3 Open beside the type list opens that type's first shipped example (another adapter's type);
//  O4 Open with "—" chosen opens nothing and says to choose an example; Open buttons are named for their list.
// The view runs on a stubbed server over a small fake page (the toolbar's controls parsed from its HTML).
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const STATIC=path.resolve(__dirname,'../../packages/simcase/src/simcase/studio/static');
const root='../../packages/simcase/src/simcase/studio/static/';
let V,P;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});
const tick=()=>new Promise(r=>setTimeout(r,0));
const unescape=s=>s.replace(/&quot;/g,'"').replace(/&#39;/g,"'").replace(/&lt;/g,'<').replace(/&gt;/g,'>').replace(/&amp;/g,'&');

/** An element of the fake page: its attributes, value, listeners; a list keeps its options. */
function element(tag,attrs){
 const listeners={};
 return {tagName:tag.toUpperCase(),attrs,listeners,options:[],value:attrs.value??'',textContent:'',
  getAttribute:k=>attrs[k]??null,hasAttribute:k=>k in attrs,setAttribute(k,v){attrs[k]=String(v);},
  addEventListener(type,fn){(listeners[type]??=[]).push(fn);},
  fire(type){for(const fn of listeners[type]??[])fn({target:this,preventDefault(){}});},
  querySelector:()=>null,querySelectorAll:()=>[]};
}
/** A host whose innerHTML is parsed into its selects, options and buttons; querySelector by one attribute. */
function host(id){
 let list=[];
 const h={id,attrs:{},children:list,
  set innerHTML(html){list=[];let sel=null;
   for(const m of html.matchAll(/<(\/?)(select|option|button|input)\b([^>]*)>([^<]*)/g)){
    const [,close,tag,rest,text]=m;if(close){if(tag==='select')sel=null;continue;}
    const attrs={};for(const a of rest.matchAll(/([\w-]+)(?:="([^"]*)")?/g))attrs[a[1]]=a[2]===undefined?'':unescape(a[2]);
    const e=element(tag,attrs);e.textContent=unescape(text);
    if(tag==='option'){sel?.options.push(e);if('selected' in attrs)sel.value=attrs.value??'';continue;}
    if(tag==='select'){sel=e;}
    list.push(e);
   }
   for(const e of list)if(e.tagName==='SELECT'&&!e.options.some(o=>'selected' in o.attrs))e.value=e.options[0]?.attrs.value??'';},
  get innerHTML(){return '';},
  querySelector(sel){return h.querySelectorAll(sel)[0]??null;},
  querySelectorAll(sel){const m=/^\[([\w-]+)\]$/.exec(sel);return m?list.filter(e=>m[1] in e.attrs):[];},
  insertAdjacentHTML(){},closest:()=>null};
 return h;
}
function page(){
 const ids=['canvas','inspector','tree','view-title','view-detail','breadcrumb'],els=Object.fromEntries(ids.map(i=>[i,host(i)]));
 const main={dataset:{},classList:{toggle(){}}};
 globalThis.document={activeElement:null,body:{},querySelector:s=>s==='main'?main:null,querySelectorAll:()=>[],getElementById:i=>els[i]??null};
 globalThis.requestAnimationFrame=fn=>fn();
 globalThis.fetch=async url=>{const file=path.join(STATIC,url.replace(/^\/static\//,''));
  return fs.existsSync(file)?{ok:true,json:async()=>JSON.parse(fs.readFileSync(file,'utf8'))}:{ok:false,json:async()=>({})};};
 let view;
 const ctx={ui:{page:'Model'},notice(){},$:i=>els[i]??null,render(){view?.renderPage();},
  async request(url){if(url==='/api/physics2d/check')return {ok:true};return {};},async get(){return {};}};
 view=V.createPhysics2dView(ctx);
 const $=sel=>els.canvas.querySelector(sel);
 return {view,els,$};
}

test('O1, O2: a list change opens nothing and is kept through a redraw; Open opens the choice and the list shows it',async()=>{
 const {view,$}=page();
 await view.openExample(0);await tick();
 const first=view.document(),list=$('[data-p2d-example]');
 assert.equal(list.value,'0');   // the open example is the one shown
 const target=list.options.find(o=>/porous electrode/.test(o.textContent));assert.ok(target,'the electrochemistry example is listed');
 list.value=target.attrs.value;list.fire('change');await tick();
 assert.equal(view.document(),first);   // nothing opened
 view.renderPage();assert.equal($('[data-p2d-example]').value,target.attrs.value);   // the choice survives a redraw
 $('[data-p2d-example-open]').fire('click');await tick();
 assert.notEqual(view.document(),first);
 assert.equal(P.entryOf(view.document()).e.type,'electrochemistry.tertiary2d');
 assert.equal($('[data-p2d-example]').value,target.attrs.value);
});

test('O3: Open beside the type list opens that type\'s first shipped example; a type change alone opens nothing',async()=>{
 const {view,$}=page();
 await view.openExample(0);await tick();
 const first=view.document(),types=$('[data-p2d-type]');
 types.value='mechanics.contact2d';types.fire('change');await tick();
 assert.equal(view.document(),first);
 assert.equal($('[data-p2d-type]').value,'mechanics.contact2d');
 $('[data-p2d-type-open]').fire('click');await tick();
 assert.equal(P.entryOf(view.document()).e.type,'mechanics.contact2d');
 assert.equal($('[data-p2d-type]').value,'mechanics.contact2d');
});

test('O4: Open with no example chosen opens nothing and says so; each Open is named for its list, in both languages',async()=>{
 const {view,$}=page();
 await view.openExample(0);await tick();
 const first=view.document(),list=$('[data-p2d-example]');
 list.value='';list.fire('change');$('[data-p2d-example-open]').fire('click');await tick();
 assert.equal(view.document(),first);assert.equal(view.status(),P.W.choose_example);
 assert.equal($('[data-p2d-example-open]').getAttribute('aria-label'),P.W.open_chosen_example);
 assert.equal($('[data-p2d-type-open]').getAttribute('aria-label'),P.W.open_chosen_type);
 assert.equal($('[data-p2d-type-open]').textContent,P.W.open_chosen);
 for(const k of ['open_chosen','open_chosen_type','open_chosen_example','choose_example']){
  assert.match(P.STRINGS.ko[k],/[\uac00-\ud7a3]/,k);assert.ok(P.STRINGS.en[k]);}
 // the visible word is part of each button's name (WCAG 2.5.3)
 for(const lang of ['en','ko'])for(const k of ['open_chosen_type','open_chosen_example'])assert.ok(P.STRINGS[lang][k].includes(P.STRINGS[lang].open_chosen),`${lang} ${k}`);
});
