// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5b drags in Studio (cad_document_v8.md section 5, "Dragging faces"): a pattern copy's face
// and a shell's inner wall are not dragged, and their drag names the dimension to edit; a drafted face
// keeps the drag of its source.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let D;
test.before(async()=>{D=await import(base+'workspace-cad-drag.mjs');});

const doc={format:'openphysics-cad',version:8,name:'Heat sink',unit:'mm',next_id:17,files:[],
 workplanes:[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:0}],
 commands:[{op:'sketch',id:'sketch1',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:4,flip:false},
  {op:'sketch',id:'sketch5',plane:'wp4',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude10',sketch:'sketch5',body:'body3',operation:'join',depth:20,flip:false},
  {op:'pattern',id:'pattern11',body:'body3',features:['extrude10'],kind:'linear',direction:{plane:'XY',axis:'x',flip:false},spacing:8,count:4},
  {op:'draft',id:'draft12',body:'body3',angle:2,neutral:'wp4',flip:false,faces:['body3/extrude10/sketch5/side/pin','body3/pattern11/1/extrude10/sketch5/side/pin']},
  {op:'sketch',id:'sketch13',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude14',sketch:'sketch13',body:'body15',operation:'new',depth:15,flip:false},
  {op:'shell',id:'shell16',body:'body15',thickness:1.5,open:['body15/extrude14/sketch13/end']}],
 materials:[],bodies:[],interfaces:[],conditions:[]};

test('a copy\'s face and an inner wall name their dimension instead of dragging; a drafted face keeps its drag',()=>{
 const word=(en)=>en,ctx={document:doc,reply:null,word,ops:{}};
 const tryDrag=ref=>{try{D.cadPull5(ctx,{names:[ref]});return null;}catch(e){return e.message;}};
 assert.match(tryDrag('body3/pattern11/2/extrude10/sketch5/end'),/copy 2 of extrude10, made by pattern11; its place follows the spacing \(8 mm\)/);
 assert.match(tryDrag('body15/shell16/inner/extrude14/sketch13/side/l2'),/inner wall of shell16; it follows the wall thickness \(1\.5 mm\)/);
 const mirror={...doc,commands:doc.commands.map(c=>c.id==='pattern11'?{op:'pattern',id:'pattern11',body:'body3',features:['extrude10'],kind:'mirror',plane:'YZ'}:c)};
 assert.match((()=>{try{D.cadPull5({...ctx,document:mirror},{names:['body3/pattern11/1/extrude10/sketch5/end']});}catch(e){return e.message;}})(),/the mirror plane \(YZ\)/);
 // with Alt held a copy is still not offset
 assert.match((()=>{try{D.cadPull5(ctx,{names:['body3/pattern11/2/extrude10/sketch5/end']},{altKey:true});}catch(e){return e.message;}})(),/copy 2/);
 // a drafted face is read as its source: no copy words
 assert.doesNotMatch(tryDrag('body3/extrude10/sketch5/side/pin')??'',/copy|inner wall/);
});
