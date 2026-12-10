// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5a editing in Studio (cad_document_v7.md sections 6 and 7): the feature a picked set of
// edges or faces makes, which drags make an offset_faces, where an offset drag starts, a display
// face's outward normal, and the tree's one-line text of the new features.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let E,D,T;
test.before(async()=>{E=await import(base+'workspace-cad-edges.mjs');D=await import(base+'workspace-cad-drag.mjs');T=await import(base+'workspace-cad-tree.mjs');});

const doc={format:'openphysics-cad',version:7,name:'Bracket',unit:'mm',next_id:20,
 files:[{id:'file1',name:'bracket.step',sha256:'0'.repeat(64),bytes:1,text:'x'}],workplanes:[],
 commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:187,occurrence:[0,1]},
  {op:'sketch',id:'sketch8',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude9',sketch:'sketch8',body:'body10',operation:'new',depth:5,flip:false},
  {op:'fillet',id:'fillet4',body:'body3',radius:2,edges:[{id:'e5',faces:['body3/import2/face/31','body3/import2/face/58']}]},
  {op:'offset_faces',id:'offset6',body:'body10',distance:1.5,faces:['body10/extrude9/sketch8/end']}],
 materials:[],bodies:[],interfaces:[],conditions:[]};

test('the feature a set of picks makes; picks on two bodies or none are Studio\'s own refusals',()=>{
 const pairs=[['body3/import2/face/31','body3/import2/face/58'],['body3/import2/face/58','body3/import2/face/102']];
 assert.deepEqual(E.edgeFeatureSpec('fillet',{size:2,pairs}),{op:'fillet',body:'body3',radius:2,edges:pairs.map(p=>({faces:p}))});
 assert.deepEqual(E.edgeFeatureSpec('chamfer',{size:0.5,pairs:[pairs[0]]}),{op:'chamfer',body:'body3',distance:0.5,edges:[{faces:pairs[0]}]});
 assert.deepEqual(E.edgeFeatureSpec('offset_faces',{size:-1,faces:['body3/import2/face/102']}),{op:'offset_faces',body:'body3',distance:-1,faces:['body3/import2/face/102']});
 assert.deepEqual(E.edgeFeatureSpec('delete_faces',{faces:['body3/import2/face/7','body3/import2/face/8']}),{op:'delete_faces',body:'body3',faces:['body3/import2/face/7','body3/import2/face/8']});
 assert.throws(()=>E.edgeFeatureSpec('fillet',{size:2,pairs:[]}),e=>e.studio==='no_edges');
 assert.throws(()=>E.edgeFeatureSpec('delete_faces',{faces:[]}),e=>e.studio==='no_faces');
 assert.throws(()=>E.edgeFeatureSpec('offset_faces',{size:1,faces:['body3/import2/face/7','body10/extrude9/sketch8/end']}),e=>e.studio==='bodies'&&e.bodies.join()==='body3,body10');
});

test('which drags make an offset_faces: imported faces, rounds, faces an offset moved, any face with Alt',()=>{
 assert.equal(D.offsetDrag(doc,'body3/import2/face/31'),true,'a face of an imported body');
 assert.equal(D.offsetDrag(doc,'body3/fillet4/round/e5'),true,'a round');
 assert.equal(D.offsetDrag(doc,'body10/extrude9/sketch8/end'),true,'a face an offset_faces moved');
 assert.equal(D.offsetDrag(doc,'body10/extrude9/sketch8/start'),false,'a built face keeps its version 5 drag');
 assert.equal(D.offsetDrag(doc,'body10/extrude9/sketch8/start',true),true,'with Alt');
 const deleted={...doc,commands:[...doc.commands,{op:'delete_faces',id:'delete13',body:'body10',faces:['body10/extrude9/sketch8/side/a2']}]};
 assert.equal(D.offsetDrag(deleted,'body10/extrude9/sketch8/side/a2'),false,'a face a delete names is gone: its own feature decides');
 assert.equal(D.offsetDrag(doc,'?body3/4',true),false,'a face without a reference is never named');
 assert.equal(D.offsetDrag({...doc,version:6},'body3/import2/face/31',true),false,'not before version 7');
});

test('an offset drag starts from the last offset of that face alone, in mm',()=>{
 assert.equal(D.offsetStart(doc,'body10/extrude9/sketch8/end'),1.5);
 assert.equal(D.offsetStart({...doc,unit:'cm'},'body10/extrude9/sketch8/end'),15);
 assert.equal(D.offsetStart(doc,'body3/import2/face/31'),0,'another face: a new offset');
 const two={...doc,commands:[...doc.commands.slice(0,-1),{...doc.commands.at(-1),faces:['body10/extrude9/sketch8/end','body10/extrude9/sketch8/start']}]};
 assert.equal(D.offsetStart(two,'body10/extrude9/sketch8/end'),0,'an offset of two faces is not edited by a drag');
});

test('a display face\'s outward normal from its triangles; a closed face gives none',()=>{
 // a unit square in z = 0 wound counterclockwise seen from +z
 const viewer={positions:Float32Array.from([0,0,0, 1,0,0, 1,1,0, 0,1,0]),indices:Uint32Array.from([0,1,2, 0,2,3])};
 assert.deepEqual(D.displayNormal(viewer,{first_triangle:0,triangle_count:2}),[0,0,1]);
 const both={positions:viewer.positions,indices:Uint32Array.from([0,1,2, 0,2,1])};
 assert.equal(D.displayNormal(both,{first_triangle:0,triangle_count:2}),null);
});

test('the tree names the new features in one line',()=>{
 assert.equal(T.featureText(doc,doc.commands[0]),'import2 · body3 from bracket.step · #187 [0.1]');
 assert.equal(T.featureText(doc,doc.commands[3]),'fillet4 · round body3 · r 2 mm · 1 edge');
 assert.equal(T.featureText(doc,doc.commands[4]),'offset6 · body10 · 1 face by 1.5 mm');
 assert.equal(T.featureText(doc,{op:'chamfer',id:'chamfer11',body:'body3',distance:0.5,edges:[{},{}]}),'chamfer11 · bevel body3 · 0.5 mm · 2 edges');
 assert.equal(T.featureText(doc,{op:'delete_faces',id:'delete12',body:'body3',faces:['a','b']}),'delete12 · body3 · delete 2 faces');
 assert.deepEqual(T.treeLabels.addFeature('offset_faces'),T.treeLabels.addFeature('offset_faces'));
 assert.equal(T.treeLabels.addFeature('fillet').ko,'필렛 추가');
});
