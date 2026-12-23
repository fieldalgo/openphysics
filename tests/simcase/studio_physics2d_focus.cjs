// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page: every change redraws the page, and keyboard focus comes back to the control that had it
// (focusKey before the redraw, restoreFocus after). Run and Cancel stand in for each other while a run starts or ends.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let V;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');});

// a small fake DOM: elements with attributes, a parent chain, selectors of the forms focusKey writes
function el(tag,attrs={},parent=null){
 const e={tagName:tag.toUpperCase(),attributes:Object.entries(attrs).map(([name,value])=>({name,value})),parent,children:[],
  isConnected:true,disabled:'disabled' in attrs,hidden:'hidden' in attrs,type:attrs.type??'',value:attrs.value??'',name:attrs.name??'',
  id:attrs.id??'',focused:false};
 e.get=k=>attrs[k];
 e.closest=sel=>{for(let x=e;x;x=x.parent)if(sel.split(',').some(s=>matches(x,s.trim())))return x;return null;};
 e.focus=()=>{doc.activeElement=e;};
 e.querySelector=sel=>all(e).find(x=>x!==e&&matches(x,sel,e))??null;
 if(parent)parent.children.push(e);
 return e;
}
const all=e=>[e,...e.children.flatMap(all)];
function simple(x,s){   // tag#id[a="v"][b]
 const m=/^([a-z]*)(#[\w-]+)?((?:\[[^\]]+\])*)$/.exec(s);if(!m)throw new Error(`selector ${s}`);
 if(m[1]&&x.tagName.toLowerCase()!==m[1])return false;if(m[2]&&x.id!==m[2].slice(1))return false;
 for(const a of m[3].matchAll(/\[([\w-]+)(?:=("[^"]*"))?\]/g)){if(x.get(a[1])===undefined)return false;if(a[2]!==undefined&&x.get(a[1])!==JSON.parse(a[2]))return false;}
 return true;
}
function matches(x,sel,within=null){   // "a b": b inside a (inside within)
 const parts=sel.split(' ');if(!simple(x,parts.at(-1)))return false;
 if(parts.length===1)return true;
 for(let p=x.parent;p&&p!==within?.parent;p=p.parent)if(matches(p,parts.slice(0,-1).join(' '),within))return true;
 return false;
}
const doc={body:{},activeElement:null,getElementById:id=>pages.find(p=>p.id===id)??null};
let pages=[];
function page(){   // the canvas host with Run/Cancel, a field menu, radios; the inspector with a form
 const canvas=el('div',{id:'canvas'}),inspector=el('div',{id:'inspector'});
 const out={canvas,inspector,
  run:el('button',{'data-p2d-run':'',type:'button'},canvas),cancel:el('button',{'data-p2d-cancel':'',type:'button',hidden:''},canvas),
  field:el('select',{'data-p2d-field':''},canvas),
  probe:el('input',{type:'radio',name:'p2d-click',value:'probe','data-p2d-click':''},canvas),
  seed:el('input',{type:'radio',name:'p2d-click',value:'seed','data-p2d-click':''},canvas)};
 const form=el('form',{'data-pf-ramp':''},inspector);
 out.end=el('input',{name:'end'},form);out.apply=el('button',{type:'submit'},form);
 pages=[canvas,inspector];return out;
}

test('a control is found again by its own data attribute; a radio by its value; a form control by its form and name',()=>{
 const p=page();
 assert.deepEqual(V.focusKey(p.field),{root:'canvas',selector:'select[data-p2d-field]'});
 assert.deepEqual(V.focusKey(p.seed),{root:'canvas',selector:'input[data-p2d-click][value="seed"]'});
 assert.deepEqual(V.focusKey(p.end),{root:'inspector',selector:'form[data-pf-ramp] [name="end"]'});
 assert.deepEqual(V.focusKey(p.apply),{root:'inspector',selector:'form[data-pf-ramp] button[type="submit"]'});
 assert.equal(V.focusKey(el('button',{type:'button'})),null);   // outside the page's panels: left alone
});

test('after a redraw focus returns to the same control, or to Cancel/Run while a run starts or ends',()=>{
 let p=page();const keyField=V.focusKey(p.field),keyApply=V.focusKey(p.apply),keyRun=V.focusKey(p.run);
 p=page();doc.activeElement=doc.body;V.restoreFocus(keyField,doc);assert.equal(doc.activeElement,p.field);
 p=page();doc.activeElement=doc.body;V.restoreFocus(keyApply,doc);assert.equal(doc.activeElement,p.apply);
 // the run started: Run is disabled, Cancel shown
 p=page();p.run.disabled=true;p.cancel.hidden=false;doc.activeElement=doc.body;V.restoreFocus(keyRun,doc);assert.equal(doc.activeElement,p.cancel);
 const keyCancel=V.focusKey(p.cancel);
 // the run ended: Cancel hidden again
 p=page();doc.activeElement=doc.body;V.restoreFocus(keyCancel,doc);assert.equal(doc.activeElement,p.run);
 // focus already somewhere the reader chose: not moved
 p=page();doc.activeElement=p.seed;V.restoreFocus(keyField,doc);assert.equal(doc.activeElement,p.seed);
});
