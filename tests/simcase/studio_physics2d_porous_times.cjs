// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The porous page's even study times (after a user's review, 2026-12-25): the grid the page writes is one BDF2
// takes (simcase.porous2d refuses a step spread above 1e-12 of the largest step), and a number of steps whose own
// rounding spreads the steps by more is refused at Apply with words, not after the run starts.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'workspace-physics2d-porous.mjs');});
const drained=()=>JSON.parse(fs.readFileSync(path.join(__dirname,root,'physics2d-porous-examples.json'),'utf8')).find(x=>x.name==='porous_drained_layer').document;
const spread=v=>{const d=v.slice(1).map((x,i)=>x-v[i]);return (Math.max(...d)-Math.min(...d))/Math.max(...d);};

test('440 and 700 steps to 40 s give a grid BDF2 takes, and evenTimes reads it back', ()=>{
 for(const k of [440,700,3,4000]){
  const out=M.setStudyTimes(drained(),'40 s',k),v=out.study.time.values;
  assert.equal(v.length,k+1);assert.equal(v[0],0);assert.equal(v.at(-1),40);
  assert.ok(spread(v)<=1e-12,`${k} steps: spread ${spread(v)}`);
  assert.equal(M.evenTimes(out).steps,k);
 }
});
test('a number of steps whose rounding spreads the steps beyond 1e-12 is refused with words under BDF2', ()=>{
 assert.throws(()=>M.setStudyTimes(drained(),'40 s',20000),/BDF2.*1e-12.*fewer steps.*Backward Euler/s);
});
