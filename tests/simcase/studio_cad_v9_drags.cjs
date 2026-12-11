// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5c drags in Studio (cad_document_v9.md section 5, "Planes, directions and drags"): a sweep's
// or loft's face is not dragged; its drag names where to edit it (the profile and path sketches, a
// helix's pitch and turns, a loft's sections in order, a cap's one section).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let W,D;
test.before(async()=>{W=await import(base+'workspace-cad-sweeps.mjs');D=await import(base+'workspace-cad-drag.mjs');});

const rect=(id,plane='XY')=>({op:'sketch',id,plane,points:[{id:'a'},{id:'b'},{id:'c'},{id:'d'}],
 lines:[{id:'l1',start:'a',end:'b'},{id:'l2',start:'b',end:'c'},{id:'l3',start:'c',end:'d'},{id:'l4',start:'d',end:'a'}],arcs:[],circles:[],constraints:[]});
const chain={op:'sketch',id:'sketch1',plane:'ZX',points:[{id:'a'},{id:'b'},{id:'c'},{id:'o'}],lines:[{id:'straight',start:'a',end:'b'}],
 arcs:[{id:'bend',center:'o',start:'b',end:'c'}],circles:[],constraints:[]};
const ring={op:'sketch',id:'sketch2',plane:'YZ',points:[{id:'p'}],lines:[],arcs:[],circles:[{id:'outer',center:'p',r:3}],constraints:[]};
const doc={format:'openphysics-cad',version:9,name:'Tube and fin',unit:'mm',next_id:20,files:[],workplanes:[],
 commands:[chain,ring,{op:'sweep',id:'sweep3',sketch:'sketch2',body:'body4',operation:'new',path:{sketch:'sketch1'}},
  rect('sketch5'),rect('sketch7'),rect('sketch8'),
  {op:'loft',id:'loft9',body:'body10',operation:'new',sections:[{sketch:'sketch5'},{sketch:'sketch7'},{sketch:'sketch8'}]},
  rect('sketch11','YZ'),
  {op:'sweep',id:'sweep12',sketch:'sketch11',body:'body13',operation:'new',path:{axis:{plane:'XY',axis:'normal',flip:false},pitch:4,turns:3,hand:'left'}},
  rect('sketch14'),{...chain,id:'sketch15'},rect('sketch16','YZ')],
 materials:[],bodies:[],interfaces:[],conditions:[]};

test('a sweep\'s or loft\'s face is not dragged; its drag names where to edit it',()=>{
 const drag=ref=>{try{D.cadPull5({document:doc,reply:null,word:e=>e,ops:{}},{names:[ref]});return null;}catch(e){return e.message;}};
 assert.match(drag('body4/sweep3/sketch2/side/outer'),/face of sweep sweep3, which is not dragged: edit its profile in sketch sketch2 and its path in sketch sketch1/);
 assert.match(drag('body13/sweep12/sketch11/end'),/its helix's pitch and turns in the row of sweep12/);
 assert.match(drag('body10/loft9/sketch5/start'),/first section of loft loft9, which is not dragged: edit sketch sketch5/);
 assert.match(drag('body10/loft9/sketch5/end'),/last section of loft loft9, which is not dragged: edit sketch sketch8/);
 assert.match(drag('body10/loft9/sketch5/side/l2'),/wall of loft loft9, which is not dragged: edit its sections, sketches sketch5, sketch7, sketch8 in order/);
 const ko=W.sweepDragText(doc,'body10/loft9/sketch5/side/l2');assert.match(ko.ko,/로프트 loft9의 벽/);
 assert.equal(W.sweepDragText(doc,'body3/extrude2/sketch1/end'),null);
});

