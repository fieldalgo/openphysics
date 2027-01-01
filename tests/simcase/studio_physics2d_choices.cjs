// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Fields that belong to a choice on the 2D physics page (the `when` groups), together with the text the page keeps over a
// redraw: a choice put back shows and enables its own fields again, or the form would be applied without them.
const test=require('node:test'),assert=require('node:assert/strict'),{join}=require('node:path');
const folder=join(__dirname,'../../packages/simcase/src/simcase/studio/static');
let V,P;
test.before(async()=>{V=await import(join(folder,'workspace-physics2d-view.mjs'));P=await import(join(folder,'workspace-pending-edits.mjs'));});

const select=(name,value,values)=>{const options=values.map(v=>({value:v,selected:v===value,defaultSelected:v===value}));
 return {name,tagName:'SELECT',type:'select-one',options,get value(){return options.find(o=>o.selected)?.value??'';}};};
const input=(name,value)=>({name,value,defaultValue:value,type:'text',tagName:'INPUT'});
/** The frequency row's form as far as the two modules read it: a list of frequencies, or bands. */
function form(attributes={'data-ac-frequency':''}){
 const by=select('by','list',['list','bands']),n=input('frequencies_per_band','');
 const group=(needs)=>({dataset:{p2dWhen:JSON.stringify(needs)},hidden:false,disabled:false}),groups=[group({by:['list']}),group({by:['bands']})],heard={};
 return {tagName:'FORM',id:'',isConnected:true,elements:[by,n],groups,by,n,attributes:Object.entries(attributes).map(([name,value])=>({name,value})),
  hasAttribute:k=>k in attributes,getAttribute:k=>attributes[k]??null,matches:()=>true,
  querySelector:()=>null,querySelectorAll:s=>s==='select'?[by]:s==='[data-p2d-when]'?groups:[],
  addEventListener(kind,f){(heard[kind]??=[]).push(f);},dispatchEvent(e){(heard[e.type]??[]).forEach(f=>f(e));return true;}};
}
const host=()=>({forms:[],querySelectorAll(s){return s==='form'?this.forms:[];},contains:()=>false});
const off=f=>f.groups.map(g=>g.disabled||g.hidden);
const draw=(h,attributes)=>()=>{h.forms=[form(attributes)];V.bindChoices(h);};

test('a choice made on a row that was left is back with its fields when the row is shown again',()=>{
 const h=host(),rows=P.rowsTyped();P.keepTyped(h,draw(h),rows,'frequency');
 const first=h.forms[0];assert.deepEqual(off(first),[false,true]);
 for(const o of first.by.options)o.selected=o.value==='bands';first.dispatchEvent(new Event('change'));assert.deepEqual(off(first),[true,false]);
 first.n.value='4';P.keepTyped(h,()=>{h.forms=[];},rows,'mesh');assert.equal(rows.typed.size,1);
 P.keepTyped(h,draw(h),rows,'frequency');const again=h.forms[0];
 assert.equal(again.by.value,'bands');assert.equal(again.n.value,'4');assert.deepEqual(off(again),[true,false]);
});

test('the same over a redraw of the row that is shown (a check answering)',()=>{
 const h=host(),rows=P.rowsTyped();P.keepTyped(h,draw(h),rows,'frequency');
 for(const o of h.forms[0].by.options)o.selected=o.value==='bands';h.forms[0].n.value='4';
 P.keepTyped(h,draw(h),rows,'frequency');assert.equal(h.forms[0].n.value,'4');assert.deepEqual(off(h.forms[0]),[true,false]);
});

test('a form without typed text hears nothing',()=>{
 const h=host(),rows=P.rowsTyped();let heard=0;
 P.keepTyped(h,()=>{h.forms=[form()];h.forms[0].addEventListener(P.RESTORED,()=>heard++);},rows,'frequency');assert.equal(heard,0);
});
