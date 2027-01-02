// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The redraw after a mesh size or curve tolerance is set waits for a press under way to end, so that the click that
// left the field still reaches what it pressed; a press ends with pointerup, or with pointercancel when the browser
// takes it over (a touch that scrolls the page), and either lets the waiting redraw run, once.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'workspace-cad-mesh.mjs');});
const page=()=>{const doc=new EventTarget();doc.activeElement=null;doc.getElementById=()=>null;M.watchPresses(doc);return doc;};
const fire=(doc,type)=>doc.dispatchEvent(new Event(type));
const tick=()=>new Promise(res=>setTimeout(res,5));

for(const end of ['pointerup','pointercancel'])
 test(`a redraw asked during a press waits for its ${end}, and runs once`,async()=>{
  const doc=page();let drawn=0;
  fire(doc,'pointerdown');
  M.redrawWhenSettled(()=>{drawn++;},doc);
  await tick();assert.equal(drawn,0,'not while the press lasts');
  fire(doc,end);await tick();assert.equal(drawn,1);
  fire(doc,end==='pointerup'?'pointercancel':'pointerup');await tick();assert.equal(drawn,1,'the other end does not draw it again');
 });

test('after a press that ended with pointercancel, the next redraw does not wait',async()=>{
 const doc=page();let drawn=0;
 fire(doc,'pointerdown');fire(doc,'pointercancel');
 M.redrawWhenSettled(()=>{drawn++;},doc);
 await tick();assert.equal(drawn,1);
});

test('a redraw with no press under way runs after the event',async()=>{
 const doc=page();let drawn=0;
 M.redrawWhenSettled(()=>{drawn++;},doc);
 assert.equal(drawn,0,'not inside the event that asked for it');
 await tick();assert.equal(drawn,1);
});
