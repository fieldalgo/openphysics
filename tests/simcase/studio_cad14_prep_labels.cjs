'use strict';
// The history label of a clean-up edit names its sizes in words, not by their document keys.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
test('a defeature edit is labelled by its sizes; other edits keep their labels',async()=>{
 const {treeLabels}=await import(root+'workspace-cad-tree.mjs');
 assert.deepEqual({...treeLabels.edit('defeature4',['fillets_mm'])},{en:'Edit defeature4 fillet size',ko:'defeature4 필렛 크기 변경'});
 assert.deepEqual({...treeLabels.edit('defeature4',['holes_mm','chamfers_mm','keep'])},{en:'Edit defeature4 hole size, chamfer size, kept groups',ko:'defeature4 구멍 크기, 모따기 크기, 남길 묶음 변경'});
 assert.deepEqual({...treeLabels.edit('extrude2',['depth'])},{en:'Edit extrude2 depth',ko:'extrude2 깊이 변경'});
});
