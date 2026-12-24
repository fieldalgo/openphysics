// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// workspace-unsaved.mjs and the kept texts of workspace-keep-field.mjs: when a page asks before its document is
// replaced, and what Save says of a refusal. The pages themselves are checked in a browser (unsaved_browser.mjs).
const {test,before,afterEach}=require('node:test');const assert=require('node:assert/strict');
const path=require('node:path');const {pathToFileURL}=require('node:url');
const STATIC=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let U,K;before(async()=>{const load=f=>import(pathToFileURL(path.join(STATIC,f)).href);U=await load('workspace-unsaved.mjs');K=await load('workspace-keep-field.mjs');});
afterEach(()=>{delete globalThis.confirm;delete globalThis.document;});

function page(){
 const p={doc:'a',runs:[],typed:false,asked:[],said:[],answer:false};
 globalThis.confirm=words=>{p.asked.push(words);return p.answer;};
 p.work=U.unsavedWork({text:()=>p.doc,records:()=>p.runs,typed:()=>p.typed,title:()=>'Plate',say:w=>p.said.push(w)});
 return p;
}

test('a page without a document, and one as its file has it, is replaced unasked',()=>{
 const p=page();p.doc=null;assert.equal(p.work.any(),false);assert.equal(p.work.mayReplace(),true);
 p.doc='a';p.runs=[{}];p.work.opened();assert.equal(p.work.any(),false);assert.equal(p.work.mayReplace(),true);assert.deepEqual(p.asked,[]);
});
test('a change, a typed value and a run each ask, until a file holds them',()=>{
 const p=page();p.work.opened();
 p.doc='b';assert.equal(p.work.mayReplace(),false);assert.match(p.asked.at(-1),/^Plate has changes that/);assert.deepEqual(p.said,['Plate is kept as it is.']);
 p.doc='a';assert.equal(p.work.any(),false);                                     // set back
 p.typed=true;assert.equal(p.work.mayReplace(),false);p.typed=false;
 p.runs=[{}];p.work.mayReplace();assert.match(p.asked.at(-1),/^Plate has a run that/);
 p.doc='b';p.runs=[{},{}];p.work.mayReplace();assert.match(p.asked.at(-1),/^Plate has 2 runs and changes that/);
 p.work.saved({runs:false});p.work.mayReplace();assert.match(p.asked.at(-1),/^Plate has 2 runs that/);     // the document alone was written
 p.work.saved();const n=p.asked.length;assert.equal(p.work.mayReplace(),true);assert.equal(p.asked.length,n);
 p.doc='c';p.answer=true;assert.equal(p.work.mayReplace(),true);assert.equal(p.asked.length,n+1);
 globalThis.document={documentElement:{lang:'ko'}};p.work.mayReplace();assert.match(p.asked.at(-1),/다른 문서를 열면 없어집니다/);
});
test('Save speaks of a refusal of the document, not of its size or of a server that does not answer',()=>{
 const why={detail:'Not a length.',path:'geometry.x',code:'E-VALUE-FORM'};
 assert.equal(U.savedRefused('a.json',why),'Saved a.json. The model in it does not run as it is: Not a length.');
 assert.equal(U.savedRefused('a.json',why,'길이가 아닙니다.'),'Saved a.json. The model in it does not run as it is: 길이가 아닙니다.');
 for(const none of [null,{...why,soft:true},{detail:'Failed to fetch'}])assert.equal(U.savedRefused('a.json',none),null);
});
test('kept texts: a form that adds a new thing is no value of the model; another document has none of them',()=>{
 const over=[],kept=K.keptTexts({row:()=>'a',show(){},over:t=>over.push(t)}),text=adds=>({was:'1',now:'2',adds,plies:null});
 assert.equal(kept.any(),false);
 kept.rows.set('a',new Map([['name',text(true)]]));assert.equal(kept.any(),false);
 kept.rows.set('b',new Map([['width',text(false)]]));assert.equal(kept.any(),true);
 kept.told={text:'Nothing was saved',row:'a',keys:[]};kept.clear();
 assert.equal(kept.any(),false);assert.deepEqual(over,['Nothing was saved']);kept.quiet();assert.equal(over.length,1);
});
