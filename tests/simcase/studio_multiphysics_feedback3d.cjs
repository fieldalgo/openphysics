// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The Study sequence of a model with a loop: which row says it is being stopped, and where its warnings are; and how
// close a recomputed change of an iteration has to be (test_studio_multiphysics_feedback3d.py runs the chain itself).
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';

test('only the solving row of the job that was stopped says it is stopping',async()=>{
 const {endingWords}=await import(STATIC+'workspace-multiphysics-view.mjs');
 const loop={group:['dc','heat'],state:'solving'},one={group:['structure'],state:'solving'};
 assert.equal(endingWords(loop,{id:'a',stopping:true}),' · stopping after this iteration');
 assert.equal(endingWords(one,{id:'a',stopping:true}),' · stopping after this physics');
 assert.equal(endingWords(loop,{id:'a'}),'');assert.equal(endingWords(one,null),'');
 assert.equal(endingWords({...one,state:'waiting'},{id:'a',stopping:true}),'');
 // a without-heater solve started after a stopped run is a job of its own
 assert.equal(endingWords({group:['modes1'],state:'solving'},{id:'b',alone:'modes1'}),'');
});

test('the warnings of a loop are on its row and go to the member that has them',async()=>{
 const {loopRowWarnings}=await import(STATIC+'workspace-multiphysics-chain3d.mjs');
 const row={group:['dc','heat'],state:'done'};
 assert.deepEqual(loopRowWarnings(row,new Map([['heat',2]]),false),{warnings:2,warned:'heat',stopped:false});
 assert.deepEqual(loopRowWarnings(row,new Map([['heat',2],['dc',1],['structure',4]]),true),{warnings:3,warned:'dc',stopped:true});
 for(const [r,counts] of [[row,new Map([['structure',1]])],[{...row,state:'solving'},new Map([['heat',1]])],[{group:['heat'],state:'done'},new Map([['heat',1]])]])assert.deepEqual(loopRowWarnings(r,counts,false),{});
});

test('the changes of a 2D loop are compared as before, without the rounding of a temperature',async()=>{
 const S=await import(STATIC+'workspace-multiphysics-session.mjs');
 const result=value=>({solve_order:[['heat1','modes1']],couplings:{},physics:{},mesh:{node_coordinates:[[0,0],[1,0],[0,1]],triangles:[[0,1,2]]},loops:[{physics:['heat1','modes1'],iterations:2,residuals:[{value,unit:'K'}]}]});
 const run={doc:{},result:result(2e-4),maps:'not kept',counts:{nodes:3,triangles:1}};
 assert.equal(S.recomputeMapsMismatch(run,result(2e-4)),null);
 assert.match(S.recomputeMapsMismatch(run,result(2e-4+1e-10)),/residual 1 came out/);
});
