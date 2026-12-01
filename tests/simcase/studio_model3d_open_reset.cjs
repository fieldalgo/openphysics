// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D: Open (also New, a card, a session) leaves nothing of the previous model on the page, and no line of the
// 3D page's modules hides code inside a comment. The page's view module draws into a DOM, which the node suite does
// not have, so its open() is read as source here; the browser row open-resets checks the page itself.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const MODULES=fs.readdirSync(STATIC).filter(f=>/^workspace-model3d.*\.mjs$/.test(f));
// a line comment ("// …") that holds a statement after a semicolon: code written after the comment began
const codeInComment=line=>{const m=/(^|\s)\/\/\s(.*)$/.exec(line);return !!m&&/;\s*[A-Za-z_$][\w$.]*\s*(=[^=>]|\.\w+\()/.test(m[2]);};

test('no line of the 3D page modules holds code inside a line comment',()=>{
 assert.ok(MODULES.length>=6,MODULES.join(', '));
 const found=MODULES.flatMap(f=>fs.readFileSync(path.join(STATIC,f),'utf8').split('\n').map((l,i)=>codeInComment(l)?`${f}:${i+1}`:null).filter(Boolean));
 assert.deepEqual(found,[]);
 assert.equal(codeInComment("  x=1;      // a note"),false);
 assert.equal(codeInComment("  x=1;      // a note y=2;face=null;"),true,'the slip it finds');
});
test('open() resets every piece of the previous model the page holds',()=>{
 const src=fs.readFileSync(path.join(STATIC,'workspace-model3d-view.mjs'),'utf8');
 const start=src.indexOf(' function open(document,');assert.ok(start>0);
 const body=src.slice(start,src.indexOf('\n }\n',start)).split('\n').map(l=>l.replace(/(^|\s)\/\/\s.*$/,'')).join('\n');
 for(const reset of ['check=null','refused=null','lastGood=null','routeMemo=null','face=null','hidden=new Set()','drafts.clear()','lastNotice=null',
  'mesh.view=null','heat.cut=null','heat.probe=null','section=null','selection=\'geometry\''])
  assert.ok(body.includes(reset),`open() runs ${reset}`);
});
