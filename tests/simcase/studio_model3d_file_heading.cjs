// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The heading of a 3D model opened from a session file: its card's title, its own name, else the file's name.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let W;
test.before(async()=>{W=await import(STATIC+'workspace-model3d.mjs');});

test('a document opened from a file is headed by its card, its name, else the file name',()=>{
 const card1=JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
 assert.equal(W.fileHeading(card1,'mine.json'),W.CARD3D.title,'a card keeps its title');
 assert.equal(W.fileHeading({...card1,name:'My stack'},'mine.json'),'My stack','a document with its own name');
 const unnamed={...card1};delete unnamed.name;
 assert.equal(W.fileHeading(unnamed,'stem.json'),'stem.json','no card and no name: the file name, not card 1');
});
