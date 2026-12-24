// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// workspace-keep-field.mjs: which elements of a panel stay when it is drawn again. The panel itself, with a field typed
// in while an answer arrives, is checked in a browser (studio_multiphysics_browser.mjs, MB7b).
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const path=require('node:path');const {pathToFileURL}=require('node:url');
const STATIC=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let K;before(async()=>{K=await import(pathToFileURL(path.join(STATIC,'workspace-keep-field.mjs')).href);});

test('the elements that stay are a longest common run, in order',()=>{
 const pairs=(a,b)=>K.commonPairs([...a],[...b]);
 assert.deepEqual(pairs('abc','abc'),[[0,0],[1,1],[2,2]]);
 assert.deepEqual(pairs('abc','abxc'),[[0,0],[1,1],[2,3]]);     // a message drawn between two fields
 assert.deepEqual(pairs('abxc','abc'),[[0,0],[1,1],[3,2]]);
 assert.deepEqual(pairs('abc',''),[]);assert.deepEqual(pairs('','abc'),[]);
 const kept=pairs('abcde','xbdey');
 assert.deepEqual(kept,[[1,1],[3,2],[4,3]]);
});
