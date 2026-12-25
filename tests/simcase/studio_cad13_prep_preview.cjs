// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The third customer walk's clean-up edit: a defeature edit previewed again with the groups the kernel cannot remove kept
// keeps its edited sizes (it fell back to the recorded ones and said "nothing is removed" of them); the kept groups' words
// add no Apply clause when nothing changes; the tree's fields show the sizes previewed.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const src=name=>fs.readFileSync(path.join(__dirname,root,name),'utf8');

test('an edit previewed again with groups kept passes its edited fields with keep',()=>{
 const p=src('workspace-cad-panel.mjs');
 assert.ok(p.includes("const edited=Object.fromEntries(Object.entries(c).filter(([k,v])=>k!=='keep'&&JSON.stringify(v)!==JSON.stringify(was[k])));"));
 assert.ok(p.includes('return ops.editFeature(base,c.id,{...edited,keep});'));
 assert.ok(!p.includes('ops.editFeature(base,c.id,{keep})'),'never keep alone on an edit');
});

test('with nothing removed, the kept groups say only what the kernel could not do',()=>{
 const p=src('workspace-cad-prep.mjs');
 assert.ok(p.includes("export function keptGroupsNote(preview,word,{unchanged=false}={}){"));
 assert.ok(p.includes("word(`The CAD kernel cannot remove ${n===1?'the group':`the ${n} groups`} of these sizes, so nothing changes:`"));
 assert.ok(src('workspace-cad-panel.mjs').includes('keptGroupsNote(preview,word,{unchanged:prep.unchanged===true})'));
});

test('the tree shows the sizes previewed while an edit is previewed',()=>{
 const t=src('workspace-cad-tree.mjs');
 assert.ok(t.includes('const shown=previewed?.commands?.find?.(x=>x.id===c.id)??c;'));
 assert.ok(t.includes('const optional=(key,caption)=>{const i=numberInput(shown[key]);'));
 assert.ok(src('workspace-cad-panel.mjs').includes('previewed:shapeState.preview?.doc??null'));
});
