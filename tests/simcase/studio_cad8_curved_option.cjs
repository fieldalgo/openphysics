// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The study option for curved edges (cad_document_v16.md section 17.1, draft): what the editor says of a second-order
// study with "element_shape": "curved" and the offer beside curved faces with conditions when the study has straight
// edges, and the study edits Studio makes with the key (set, cleared with the order, refused beside order 1, kept across a
// structural kind change, dropped by another kind).
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const fixture=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v16_element_order.json'),'utf8'),current);
let O,P;
test.before(async()=>{O=await import(root+'workspace-cad-element-order.mjs');P=await import(root+'workspace-cad-physics.mjs');});

const reply={bodies:[{id:'body3',face_table:[{reference:'body3/e2/s1/end',surface:'plane'},{reference:'body3/h4/s3/wall/p1',surface:'cylinder'}]}]};
const loaded={conditions:[{id:'bc1',kind:'fixed',faces:['body3/e2/s1/end']},{id:'bc2',kind:'pressure',pascal:1e6,faces:['body3/h4/s3/wall/p1']}]};

test('a curved study: where curved edges help, the curve tolerance, the measured cost, the faces that stay straight',()=>{
 const notes=O.orderNotes(loaded,{kind:'structural',element_order:2,element_shape:'curved'},reply,null,true);
 assert.deepEqual(notes.map(n=>n.key),['cost-mesh','shape'],'the note on flat element faces is not given');
 const shape=notes[1];
 assert.equal(shape.en,'The middle node of each edge of a round face goes on the CAD surface, so that a circle is no longer a polygon. This helps where a round face carries the load, the heat or the support, where the part itself is round and bends, or for the stress at a hole or a fillet; on flat stacks with small round joints the mesh size is the larger error. Give the mesh a curve tolerance that cuts a circle into 12 pieces: with the default, often 8, the stress at a hole stays about 8 % low, curved or not. On the parts measured in the guide a solve took 0.8 to 1.6 times as long as with straight edges. Where the mesh is too coarse for a face to bend, that face keeps straight edges and the results list it.');
 assert.match(shape.ko,/^둥근 면의 모든 모서리 가운데 절점을 CAD 곡면 위에 놓아/);
 assert.match(shape.ko,/원이 12조각이 되게/);
 assert.match(shape.ko,/0\.8~1\.6배/);
 assert.deepEqual(O.orderNotes({conditions:[]},{kind:'structural',element_order:2,element_shape:'curved'},null,null,true).map(n=>n.key),['cost-mesh','shape']);
});

test('straight edges with curved faces carrying conditions: the option is offered where the document takes it',()=>{
 const study={kind:'structural',element_order:2};
 assert.deepEqual(O.orderNotes(loaded,study,reply,null,true).map(n=>n.key),['cost-mesh','curved','shape-offer']);
 assert.equal(O.SHAPE_OFFER.en,'Or choose Curve the edges along round faces, which puts the middle nodes of their edges on the surface.');
 assert.deepEqual(O.orderNotes(loaded,study,reply,null).map(n=>n.key),['cost-mesh','curved'],'not without the key');
 assert.deepEqual(O.orderNotes({conditions:[loaded.conditions[0]]},study,reply,null,true).map(n=>n.key),['cost-mesh'],'nor without a curved face');
 assert.deepEqual(O.SHAPE_WORDS,['Curve the edges along round faces','둥근 면을 따라 모서리 휘기']);
});

test('editStudy sets and clears element_shape, keeps it across a structural kind change and drops it with another kind',()=>{
 const doc={...fixture.base,studies:[{id:'study15',name:'Plate',kind:'structural',element_order:2}]};
 assert.equal(doc.version,17);
 const curved=P.editStudy(doc,'study15',{element_shape:'curved'});
 assert.deepEqual(curved.studies[0],{id:'study15',name:'Plate',kind:'structural',element_order:2,element_shape:'curved'});
 assert.deepEqual(P.editStudy(curved,'study15',{mesh:{h_mm:2}}).studies[0],
  {id:'study15',name:'Plate',kind:'structural',element_order:2,element_shape:'curved',mesh:{h_mm:2}},'the key sits between the order and the mesh');
 assert.deepEqual(P.editStudy(curved,'study15',{kind:'thermo_structural',reference_kelvin:293.15}).studies[0],
  {id:'study15',name:'Plate',kind:'thermo_structural',reference_kelvin:293.15,element_order:2,element_shape:'curved'});
 assert.deepEqual(P.editStudy(curved,'study15',{element_order:1,element_shape:null}).studies[0],{id:'study15',name:'Plate',kind:'structural'});
 assert.deepEqual(P.editStudy(curved,'study15',{element_order:1}).studies[0],{id:'study15',name:'Plate',kind:'structural'},
  'the order alone clears the key (version 16 section 15.1)');
 assert.throws(()=>P.editStudy(curved,'study15',{element_order:1,element_shape:'curved'}),e=>e.code==='CAD_SCHEMA'&&e.path==='/studies/0/element_shape',
  'the key given beside an order other than 2 is refused');
 assert.deepEqual(P.editStudy(curved,'study15',{kind:'electric'}).studies[0],{id:'study15',name:'Plate',kind:'electric'});
 assert.deepEqual(P.editStudy(curved,'study15',{element_shape:null}).studies[0],{id:'study15',name:'Plate',kind:'structural',element_order:2});
});
