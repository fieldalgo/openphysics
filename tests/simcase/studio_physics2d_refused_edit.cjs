// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page: a refused edit of a settings form (refusedEditOf when the setter throws, showRefusedEdit
// after the redraw). The form comes back as the reader left it: the typed text kept, aria-invalid on the refused
// fields, the refusal's words just after the field, named by its aria-describedby, and role=alert on the first
// drawing only. A form that is no longer drawn shows nothing.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let V;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');});

// a small fake DOM: elements with attributes, a parent chain, children in order, the selectors the two functions use
function el(tag,attrs={},parent=null){
 const e={tagName:tag.toUpperCase(),attrs:{...attrs},parent,children:[],type:attrs.type??'',name:attrs.name??'',
  value:attrs.value??'',checked:'checked' in attrs,id:attrs.id??'',className:'',textContent:''};
 Object.defineProperty(e,'attributes',{get:()=>Object.entries(e.attrs).map(([name,value])=>({name,value}))});
 e.getAttribute=k=>e.attrs[k]??null;e.setAttribute=(k,v)=>{e.attrs[k]=String(v);};
 e.closest=sel=>{for(let x=e;x;x=x.parent)if(sel.split(',').some(s=>matches(x,s.trim())))return x;return null;};
 e.querySelectorAll=sel=>all(e).filter(x=>x!==e&&sel.split(',').some(s=>matches(x,s.trim(),e)));
 e.querySelector=sel=>e.querySelectorAll(sel)[0]??null;
 e.after=n=>{const list=e.parent.children;n.parent=e.parent;list.splice(list.indexOf(e)+1,0,n);};
 if(parent)parent.children.push(e);
 return e;
}
const all=e=>[e,...e.children.flatMap(all)];
function simple(x,s){   // tag#id[a="v"][b]
 const m=/^([a-z]*)(#[\w-]+)?((?:\[[^\]]+\])*)$/.exec(s);if(!m)throw new Error(`selector ${s}`);
 if(m[1]&&x.tagName.toLowerCase()!==m[1])return false;if(m[2]&&x.id!==m[2].slice(1))return false;
 for(const a of m[3].matchAll(/\[([\w-]+)(?:=("[^"]*"))?\]/g)){const v=x.attrs[a[1]]??(a[1]==='name'?x.name||undefined:undefined);
  if(v===undefined)return false;if(a[2]!==undefined&&v!==JSON.parse(a[2]))return false;}
 return true;
}
function matches(x,sel,within=null){   // "a b": b inside a (inside within)
 const parts=sel.split(' ');if(!simple(x,parts.at(-1)))return false;
 if(parts.length===1)return true;
 for(let p=x.parent;p&&p!==within?.parent;p=p.parent)if(matches(p,parts.slice(0,-1).join(' '),within))return true;
 return false;
}
const doc={createElement:tag=>el(tag)};
/** The inspector with one form: a condition select and a value field, as the electrochemistry boundary row has. */
function inspector(value='-50 mV',condition='potential'){
 const host=el('div',{id:'inspector'}),form=el('form',{'data-ec-row':'electrodes.right'},host),set=el('fieldset',{},form);
 const l1=el('label',{},set),select=el('select',{name:'condition',value:condition},l1);
 const l2=el('label',{},set),input=el('input',{name:'value',value,'aria-describedby':'hint-1'},l2);
 const apply=el('button',{type:'submit'},set);
 return {host,form,select,input,apply,l2};
}

test('the typed text comes back, the refused field is invalid and described by the words beside it',()=>{
 const before=inspector();before.input.value='abc';
 const refused=V.refusedEditOf(before.form,'Enter the value as a number and a unit such as 1 mV.',before.input);
 assert.deepEqual(refused.key,{root:'inspector',selector:'form[data-ec-row="electrodes.right"]'});
 const after=inspector();   // the redraw: the form from the document again
 const shown=V.showRefusedEdit(after.host,refused,doc);
 assert.equal(after.input.value,'abc');
 assert.equal(after.input.getAttribute('aria-invalid'),'true');
 assert.equal(after.select.getAttribute('aria-invalid'),null);   // unchanged: not marked
 assert.equal(after.input.getAttribute('aria-describedby'),`hint-1 ${V.EDIT_REFUSAL_ID}`);
 assert.equal(shown.message.id,V.EDIT_REFUSAL_ID);
 assert.equal(shown.message.textContent,'Enter the value as a number and a unit such as 1 mV.');
 assert.equal(shown.message.getAttribute('role'),'alert');
 assert.equal(shown.message.getAttribute('data-p2d-status'),'');
 const list=after.l2.parent.children;assert.equal(list[list.indexOf(after.l2)+1],shown.message);   // just after the field's label
});

test('a redraw while the refusal stands keeps the text and the words, and does not announce them again',()=>{
 const before=inspector();before.input.value='abc';
 const refused=V.refusedEditOf(before.form,'refused',before.input);
 V.showRefusedEdit(inspector().host,refused,doc);
 const again=inspector(),shown=V.showRefusedEdit(again.host,refused,doc);
 assert.equal(again.input.value,'abc');assert.equal(again.input.getAttribute('aria-invalid'),'true');
 assert.equal(shown.message.getAttribute('role'),null);
 assert.equal(again.input.getAttribute('aria-describedby'),`hint-1 ${V.EDIT_REFUSAL_ID}`);   // named once
});

test('every changed field is marked; nothing changed marks the field that had focus; another form shows nothing',()=>{
 const before=inspector();before.input.value='5 V';before.select.value='current';
 const both=V.showRefusedEdit(inspector().host,V.refusedEditOf(before.form,'refused',before.apply),doc);
 assert.deepEqual(both.invalid.map(c=>c.name),['condition','value']);
 const same=inspector();
 const one=V.showRefusedEdit(inspector().host,V.refusedEditOf(same.form,'refused',same.input),doc);
 assert.deepEqual(one.invalid.map(c=>c.name),['value']);
 const fromApply=V.showRefusedEdit(inspector().host,V.refusedEditOf(same.form,'refused',same.apply),doc);
 assert.deepEqual(fromApply.invalid.map(c=>c.name),['value']);   // Apply had focus: the first text field
 const other=el('div',{id:'inspector'});el('form',{'data-ec-times':''},other);
 assert.equal(V.showRefusedEdit(other,V.refusedEditOf(same.form,'refused',same.input),doc),null);
 assert.equal(V.showRefusedEdit(inspector().host,null,doc),null);
});
