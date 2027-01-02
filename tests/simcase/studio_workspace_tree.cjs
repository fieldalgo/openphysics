// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The model builder as an ARIA tree (workspace-tree.mjs): the markup helpers the optical, heat,
// Joule heating and multiphysics trees are drawn with. The keys and the drawn trees are checked
// in a real browser (tools/studio_browser), by role and accessible name.
const test=require('node:test');const assert=require('node:assert/strict');
const tree=import('../../packages/simcase/src/simcase/studio/static/workspace-tree.mjs');

test('round 10: one tree named "Model tree"; nodes are tree items with a level and a selection (the tab stop and the keys are checked in the browser)',async()=>{
 const t=await tree;
 assert.equal(t.treeOpen(),'<div role="tree" aria-label="Model tree" class="model-tree">');
 assert.equal(t.itemAttributes(2,true),'role="treeitem" aria-level="2" aria-selected="true" tabindex="-1"');
 assert.equal(t.itemAttributes(3,false),'role="treeitem" aria-level="3" aria-selected="false" tabindex="-1"');
});
test('round 10: a group heading is a tree item at level 1 that opens and closes, not selectable; its name is escaped',async()=>{
 const t=await tree;
 const open=t.groupHeading('Component 1');
 assert.match(open,/^<button type="button" role="treeitem" class="tree-heading" aria-level="1" aria-expanded="true" data-tree-group="Component 1" tabindex="-1">/);
 assert.doesNotMatch(open,/aria-selected/);
 assert.match(t.groupHeading('Physics',false),/aria-expanded="false"/);
 // a heading whose words change ("Results · run 2") keeps its open state under a fixed key
 assert.match(t.groupHeading('Results',true,'Results · run 2'),/data-tree-group="Results"[^>]*><span aria-hidden="true">▾<\/span>Results · run 2<\/button>$/);
 assert.match(t.groupHeading('A & <B>'),/data-tree-group="A &amp; &lt;B&gt;"[^>]*><span aria-hidden="true">▾<\/span>A &amp; &lt;B&gt;<\/button>$/);
 const state=t.treeState();assert.ok(state.collapsed instanceof Set);assert.equal(state.collapsed.size,0);
});
test('a redraw puts the keyboard focus back on the same item in each tree; an item that is gone takes none',async()=>{
 const t=await tree;
 const was=globalThis.document;
 // a tree of the given items, each a stand-in for its <button role="treeitem">
 const host=items=>({contains:el=>items.includes(el),querySelectorAll:()=>items,items});
 const item=dataset=>({dataset,hidden:false,getAttribute:name=>name==='role'?'treeitem':null,focus(){globalThis.document.activeElement=this;}});
 try{
  for(const key of ['node','mpNode','m3Node','treeGroup']){
   const draw=()=>host([item({treeGroup:'Component 1'}),item({[key]:'parameters'}),item({[key]:'mesh'}),item({[key]:'results'})]);
   const state=t.treeState(),before=draw(),after=draw();
   globalThis.document={activeElement:before.items[3]};
   const had=t.treeFocus(before,state);globalThis.document.activeElement=null;
   t.restoreTreeFocus(after,state,had);
   assert.equal(globalThis.document.activeElement,after.items[3],key);
   globalThis.document.activeElement=null;
   t.restoreTreeFocus(host(after.items.slice(0,3)),state,had);
   assert.equal(globalThis.document.activeElement,null,key);
  }
 }finally{globalThis.document=was;}
});
