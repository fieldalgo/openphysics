// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D frames page in Korean: every word of the page has its Korean, with the same fields to fill in, and a
// refused edit is told in the page's language.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const path=require('node:path');const {pathToFileURL}=require('node:url');
const STATIC=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let F;before(async()=>{F=await import(pathToFileURL(path.join(STATIC,'workspace-frame.mjs')).href);});
const holes=text=>[...new Set(text.match(/\{\w+\}/g)??[])].sort();

test('every word has its Korean, with the same fields',()=>{
 for(const [key,text] of Object.entries(F.STRINGS.en)){
  assert.ok(key in F.STRINGS.ko,`no Korean for ${key}`);
  assert.deepEqual(holes(F.STRINGS.ko[key]),holes(text),key);
 }
});

test('a refused edit is told in the page\'s language',()=>{
 const doc={physics:{frame:{type:F.STATIC}},geometry:{frame:{nodes:{A:[0,0,0]}}}};
 const said=op=>{try{F.edit(doc,op);}catch(e){return e.message;}return null;};
 const taken={op:'add_node',name:'A',at:[0,0,0]},empty={op:'add_member',name:'m',start:'A'};
 assert.equal(said(taken),'There is already a node named A.');assert.equal(said(empty),'Fill in the end node.');
 F.setLanguage('ko');
 try{assert.equal(said(taken),'같은 이름이 이미 있습니다: 절점 A.');assert.equal(said(empty),'빈칸을 채우세요: 끝 절점.');}
 finally{F.setLanguage('en');}
});
