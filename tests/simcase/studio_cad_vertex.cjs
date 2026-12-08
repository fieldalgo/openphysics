// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Inserting and removing sketch vertices of a version 4 CAD document: IDs from next_id, the
// constraints each operation writes, the shape it keeps, and the conditions it transfers through
// the change record of the edit in the same step (cad_document_v4.md sections 2, 6 and 7).
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const root='../../packages/simcase/src/simcase/studio/static/';
const WORKER=process.env.OPENPHYSICS_CAD_WORKER;
let D,V,C,S,H;
test.before(async()=>{
 D=await import(root+'workspace-cad-document.mjs');V=await import(root+'workspace-cad-selection.mjs');
 C=await import(root+'workspace-cad-changes.mjs');S=await import(root+'workspace-cad-schema.mjs');
 H=await import(root+'workspace-model3d.mjs');
});
const side=id=>'body1/extrude1/sketch1/side/'+id;
/** The solved corners of the card rectangle (20 x 10 mm, a at the origin), as a replay gives them. */
const corners=()=>new Map([['a',[0,0]],['b',[20,0]],['c',[20,10]],['d',[0,10]]]);
const plate=()=>V.applyTemperature(V.applyTemperature(D.rectangleDocument(),[side('bottom')],300),[side('right')],320);

test('inserting a vertex keeps the line ID on the start segment and constrains the new one',()=>{
 const doc=plate(),next=D.insertVertex(doc,'bottom',corners(),0.25);
 const sketch=next.commands[0],[p,l,k1,k2]=['p4','l5','k6','k7'];
 assert.equal(doc.next_id,4);assert.equal(next.next_id,8);
 assert.deepEqual(sketch.points.at(-1),{id:p,xy:[5,0]});
 assert.deepEqual(sketch.lines.slice(0,2),[{id:'bottom',start:'a',end:p},{id:l,start:p,end:'b'}]);
 assert.equal(sketch.constraints.find(r=>r.id==='width').value,5,'the line keeps its length constraint for the remaining segment');
 assert.deepEqual(sketch.constraints.slice(-2),[{id:k1,kind:'horizontal',line:l},{id:k2,kind:'length',line:l,value:15}]);
 S.validateCadDocument(next);
 // one change record: the side splits into the kept line and the new one; its 300 K asks (rule 5)
 assert.deepEqual(C.changeRecord(doc,next),[{from:[side('bottom')],to:[side('bottom'),side(l)]}]);
 assert.deepEqual(next.conditions,[
  {id:'bc2',kind:'fixed_temperature',kelvin:300,faces:[],unresolved:[{face:side('bottom'),reason:'split',candidates:[side('bottom'),side(l)]}]},
  doc.conditions[1]]);
 assert.deepEqual(D.insertVertex(doc,'bottom',corners()).commands[0].points.at(-1).xy,[10,0],'the default is the midpoint');
});

test('a line without a direction constraint gets a fixed vertex at its solved position',()=>{
 const doc=S.readCadDocument({format:'openphysics-cad',version:1,name:'Trapezoid',unit:'mm',commands:[
  {op:'sketch',id:'s',plane:'XY',points:[['a',0,0],['b',8,0],['c',6,4],['d',0,4]].map(([id,x,y])=>({id,xy:[x,y]})),
   lines:[['ab','a','b'],['bc','b','c'],['cd','c','d'],['da','d','a']].map(([id,start,end])=>({id,start,end})),
   constraints:['a','b','c','d'].map(point=>({id:'fix-'+point,kind:'fixed',point}))},
  {op:'extrude',id:'e',sketch:'s',body:'B',depth:2}]});
 const solved=new Map(doc.commands[0].points.map(p=>[p.id,p.xy]));
 const next=D.insertVertex(doc,'bc',solved);
 assert.deepEqual(next.commands[0].constraints.at(-1),{id:'k3',kind:'fixed',point:'p1'});
 assert.deepEqual(next.commands[0].points.at(-1),{id:'p1',xy:[7,2]});
});

test('removing a vertex joins its lines; the line ending there survives with rebuilt constraints',()=>{
 const doc=plate(),next=D.removeVertex(doc,'c',corners()),sketch=next.commands[0];
 assert.deepEqual(sketch.points.map(p=>p.id),['a','b','d']);
 assert.deepEqual(sketch.lines,[{id:'bottom',start:'a',end:'b'},{id:'right',start:'b',end:'d'},{id:'left',start:'d',end:'a'}]);
 assert.deepEqual(sketch.constraints,[{id:'origin',kind:'origin',point:'a'},{id:'align-bottom',kind:'horizontal',line:'bottom'},
  {id:'align-left',kind:'vertical',line:'left'},{id:'width',kind:'length',line:'bottom',value:20},
  {id:'height',kind:'length',line:'right',value:Math.hypot(20,10)}]);
 assert.equal(next.next_id,doc.next_id,'no new ID is needed');
 // T11: the right side's 320 K asks with the survivor as its only candidate; it is not moved there
 assert.deepEqual(C.changeRecord(doc,next),[{from:[side('right'),side('top')],to:[side('right')]}]);
 assert.deepEqual(next.conditions,[doc.conditions[0],
  {id:'bc3',kind:'fixed_temperature',kelvin:320,faces:[],unresolved:[{face:side('right'),reason:'merge',candidates:[side('right')]}]}]);
 // a vertex between two lines that both start there: the first in authored order survives
 const reversed=structuredClone(doc);const s=reversed.commands[0];
 s.lines[1]={id:'right',start:'c',end:'b'};
 assert.deepEqual(D.removeVertex(reversed,'c',corners()).commands[0].lines.map(l=>l.id),['bottom','right','left']);
});

test('vertex edits refuse without changing the document',()=>{
 const doc=plate(),before=JSON.stringify(doc),split=V.applyTemperature(D.rectangleDocument(),[side('top')],300);
 const refuse=(f,code)=>{assert.throws(f,e=>e.code===code);assert.equal(JSON.stringify(doc),before);};
 refuse(()=>D.insertVertex(doc,'nope',corners()),'CAD_ID_UNKNOWN');
 refuse(()=>D.insertVertex(doc,'bottom',corners(),1),'CAD_RANGE');
 refuse(()=>D.insertVertex(doc,'bottom',new Map()),'CAD_ID_UNKNOWN');
 refuse(()=>D.removeVertex(doc,'zz',corners()),'CAD_ID_UNKNOWN');
 const triangle=D.removeVertex(doc,'c',corners());
 assert.throws(()=>D.removeVertex(triangle,'d',corners()),e=>e.code==='CAD_SKETCH_PROFILE');
 return import(root+'workspace-cad-topology.mjs').then(({partitionSide})=>{
  const halves=partitionSide(split,side('bottom'));
  assert.throws(()=>D.insertVertex(halves,'bottom',corners()),e=>e.code==='CAD_SKETCH_PROFILE');
  assert.throws(()=>D.removeVertex(halves,'b',corners()),e=>e.code==='CAD_SKETCH_PROFILE');
 });
});

test('each vertex edit is one history entry whose undo is byte-identical',()=>{
 const doc=plate(),history=new H.Model3dHistory(doc),text=JSON.stringify(doc);
 const inserted=D.insertVertex(doc,'top',corners());assert.ok(history.record(inserted));
 const removed=D.removeVertex(inserted,'a',new Map([...corners(),['p4',[10,10]]]));assert.ok(history.record(removed));
 assert.equal(JSON.stringify(history.undo()),JSON.stringify(inserted));
 assert.equal(JSON.stringify(history.undo()),text);
});

function replay(doc){
 const job=spawnSync(WORKER,[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}

test('the worker replays vertex edits fully constrained with the expected shape',{skip:!WORKER},()=>{
 const doc=plate(),r=replay(doc);
 assert.deepEqual(r.points_mm,{a:[0,0],b:[20,0],c:[20,10],d:[0,10]});
 const solved=D.solvedPoints(doc,r);
 // insert: same solid, the bottom side now two faces of 50 and 50 mm²
 const inserted=D.insertVertex(doc,'bottom',solved),ri=replay(inserted);
 assert.ok(ri.ok,ri.refused);assert.equal(Object.values(ri.sketches)[0].degrees_of_freedom,0);assert.equal(ri.bodies[0].measure.volume,1000);assert.equal(ri.bodies[0].measure.faces,7);
 const area=ref=>ri.bodies[0].face_table.find(f=>f.reference===ref).area_mm2;
 assert.equal(area(side('bottom')),50);assert.equal(area(side(inserted.commands[0].lines[1].id)),50);
 assert.deepEqual(ri.points_mm[inserted.commands[0].points.at(-1).id],[10,0]);
 // remove c: the triangle a, b, d of 100 mm² and 500 mm³; its unresolved condition blocks meshing
 const removed=D.removeVertex(doc,'c',solved),rr=replay(removed);
 assert.ok(rr.ok,rr.refused);assert.equal(rr.bodies[0].measure.faces,5);
 assert.ok(Math.abs(rr.bodies[0].measure.volume-500)<=1e-9*500);
 const hyp=rr.bodies[0].face_table.find(f=>f.reference===side('right'));
 assert.ok(Math.abs(hyp.area_mm2-5*Math.hypot(20,10))<=1e-9*hyp.area_mm2);
 const mesh=JSON.parse(spawnSync(WORKER,['--plc'],{input:JSON.stringify(removed),encoding:'utf8'}).stdout);
 assert.equal(mesh.code,'CAD_UNRESOLVED');
 // insert then remove the new vertex: the rectangle again
 const back=D.removeVertex(inserted,inserted.commands[0].points.at(-1).id,D.solvedPoints(inserted,ri)),rb=replay(back);
 assert.ok(rb.ok,rb.refused);assert.equal(rb.bodies[0].measure.volume,1000);assert.equal(rb.bodies[0].measure.faces,6);
 assert.deepEqual(rb.points_mm,r.points_mm);
 // a trapezoid side without a direction: the fixed vertex keeps the shape
 const trap=S.readCadDocument({format:'openphysics-cad',version:1,name:'T',unit:'mm',commands:[
  {op:'sketch',id:'s',plane:'XY',points:[['a',0,0],['b',8,0],['c',6,4],['d',0,4]].map(([id,x,y])=>({id,xy:[x,y]})),
   lines:[['ab','a','b'],['bc','b','c'],['cd','c','d'],['da','d','a']].map(([id,start,end])=>({id,start,end})),
   constraints:['a','b','c','d'].map(point=>({id:'fix-'+point,kind:'fixed',point}))},
  {op:'extrude',id:'e',sketch:'s',body:'B',depth:2}]});
 const rt=replay(trap),rt2=replay(D.insertVertex(trap,'bc',D.solvedPoints(trap,rt)));
 assert.ok(rt2.ok,rt2.refused);assert.equal(Object.values(rt2.sketches)[0].degrees_of_freedom,0);assert.ok(Math.abs(rt2.bodies[0].measure.volume-rt.bodies[0].measure.volume)<=1e-12*rt.bodies[0].measure.volume);
});
