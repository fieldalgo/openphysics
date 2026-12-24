// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A structural map's canvas fits the room left below its header in the pane that scrolls it (batch 13, the five-part
// walk's finding 8: the deformed shape ran off the bottom of the view), never under a least height; and a deformed
// surface widens the camera to the larger of its own and the given extents.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let S;
test.before(async()=>{S=await import(root+'workspace-cad-structure-results.mjs');});

function world({paneBottom=760,canvasTop=460,windowHeight=900}={}){
 const body={},pane={parentElement:body,getBoundingClientRect:()=>({bottom:paneBottom}),overflow:'auto',scrollTop:0};
 const mid={parentElement:pane,overflow:'visible'};
 const canvas={isConnected:true,parentElement:mid,style:{},getBoundingClientRect:()=>({top:canvasTop})};
 globalThis.document={body};globalThis.window={innerHeight:windowHeight};
 globalThis.getComputedStyle=e=>({overflowY:e.overflow??'visible'});
 return canvas;
}

test('the canvas fits the pane\'s room below it, at least the least height',()=>{
 const c=world();
 assert.equal(S.fitMapCanvas(c),292);assert.equal(c.style.maxHeight,'292px');
 // little room left: the least height, the pane scrolls
 const d=world({canvasTop:700});
 assert.equal(S.fitMapCanvas(d),260);assert.equal(d.style.maxHeight,'260px');
 // a pane taller than the window: the window's bottom
 const e=world({paneBottom:2000,windowHeight:900});
 assert.equal(S.fitMapCanvas(e),432);
 // a canvas not in the page: nothing
 assert.equal(S.fitMapCanvas({isConnected:false,style:{}}),null);
});

test('the source widens the camera of a deformed surface to its own extents',()=>{
 const src=require('node:fs').readFileSync(require('node:path').join(__dirname,root,'workspace-model3d-results.mjs'),'utf8');
 assert.ok(src.includes('this.rest?given.map((g,a)=>Math.max(g,half[a])):given'));
 assert.ok(src.includes('if(r>this.cam.r)this.cam={...this.cam,r}'));
});

test('with less room than the least height, the pane scrolls to show the canvas\'s bottom',()=>{
 // the walk of batch 13: a canvas starting at 585 px in a pane ending at 762 px has 169 px; it gets 260 px, and the pane
 // scrolls by the 91 px missing
 const c=world({paneBottom:762,canvasTop:585});
 assert.equal(S.fitMapCanvas(c),260);
 assert.equal(c.parentElement.parentElement.scrollTop,91);
 // with room enough, nothing scrolls
 const d=world();S.fitMapCanvas(d);assert.equal(d.parentElement.parentElement.scrollTop,0);
});
