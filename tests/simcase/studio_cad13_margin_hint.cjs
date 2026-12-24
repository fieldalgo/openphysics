// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// An enclosure's margin starts empty with a hint from the parts' size (the walk of batch 13: the empty field gave only
// "Each margin must be a number of 0 or more." on Preview): a quarter of the chosen bodies' largest side, to two
// significant digits, in the model's unit, shown in the field and on a line, and never filled in.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-cad-prep.mjs');});
const reply={bodies:[{body:'body3',measure:{bbox:{min:[0,0,0],max:[311.6,135.9,222.7]}}},{body:'body7',measure:{bbox:{min:[400,0,0],max:[410,10,10]}}}]};

test('a quarter of the chosen bodies\' largest side, two digits, in the model\'s unit',()=>{
 assert.equal(P.marginHint(reply,['body3'],'mm'),78);                    // 311.6 / 4
 assert.equal(P.marginHint(reply,'all','mm'),100);                       // the box around both: 410 / 4 = 102.5
 assert.equal(P.marginHint(reply,['body3'],'in'),3.1);                   // 311.6 mm / 25.4 / 4
 assert.equal(P.marginHint(reply,['body3'],'cm'),7.8);
 // no measured body, or none chosen: no hint
 assert.equal(P.marginHint({},'all'),null);assert.equal(P.marginHint(reply,[],'mm'),null);
 assert.equal(P.marginHint({bodies:[{body:'body3',measure:{}}]},'all'),null);
});

test('the form shows it in the empty field and on a line, and does not fill it in',()=>{
 const src=fs.readFileSync(path.join(__dirname,root,'workspace-cad-prep.mjs'),'utf8');
 assert.ok(src.includes("if(marginAt!==null){one.placeholder=word(`e.g. ${marginAt}`,`예: ${marginAt}`);}"));
 assert.ok(src.includes("A quarter of the parts' largest side, about ${marginAt} ${u}, is a common start; type the margin you want."));
 assert.doesNotMatch(src,/one\.value=String\(marginAt\)/);
});
