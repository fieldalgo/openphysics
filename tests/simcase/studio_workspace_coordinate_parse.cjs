// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A probe or profile coordinate typed with its own exponent ("1.5e2" nm) was read as
// Number("1.5e2e-3"), which is NaN; the form's validity check accepts the text, so NaN was stored
// and every later render, Save and recovery failed with "Invalid saved probe position."
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';

test('a coordinate in nm is read as µm, with or without its own exponent',async()=>{
 const {nmInputMicrometres}=await import(STATIC+'workspace-probe.mjs');
 assert.equal(nmInputMicrometres('1.5e2'),0.15);
 assert.equal(nmInputMicrometres('150'),0.15);
 assert.equal(nmInputMicrometres('-1.5E+2'),-0.15);
 assert.equal(nmInputMicrometres('0.3'),0.0003);
 assert.equal(nmInputMicrometres('12.5'),Number('12.5e-3'));
 for(const bad of ['','abc','1e','Infinity','NaN','1e999','1.5e2e-3'])assert.equal(nmInputMicrometres(bad),null,bad);
});

test('no static module parses a number by appending an exponent to its text',()=>{
 const dir=path.join(__dirname,STATIC);
 for(const name of fs.readdirSync(dir).filter(n=>n.endsWith('.mjs')||n.endsWith('.html'))){
  fs.readFileSync(path.join(dir,name),'utf8').split('\n').forEach((line,i)=>{
   for(const quote of ["'","\"","`"])assert.ok(!line.includes("+"+quote+"e-"),`${name}:${i+1} appends an exponent to text`);
  });
 }
});
