// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Structure and Natural frequencies on hexahedra: Mesh 1's choice (workspace-model3d-cells.mjs), the records and their words.
// Registered before the implementation: S9 (hexahedra and back is the same text), S10 (the record is read back; one of an
// unknown format is refused by name), S11's words (no page of a hexahedral run says tetrahedra), S16 (three values a triangle).
// The records here are made by hand; test_studio_hexahedra3d.py checks the route's own.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let H,E,N,S,C,R,M,F;
before(async()=>{
 H=await import(STATIC+'workspace-model3d-cells.mjs');E=await import(STATIC+'workspace-model3d-structure.mjs');N=await import(STATIC+'workspace-model3d-modes.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');C=await import(STATIC+'workspace-model3d-compare.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');F=await import(STATIC+'workspace-model3d-fields.mjs');
});
const fixture=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const b64=a=>Buffer.from(a.buffer).toString('base64'),f32=t=>new Float32Array(Uint8Array.from(Buffer.from(t,'base64')).buffer);
/** The tetrahedral fixture as a record on hexahedra of 27 nodes: its format, its counts, a von Mises stress at every corner. */
function hexRecord(modes=false){
 const r=fixture(`model3d-${modes?'modes':'elasticity'}-run-record.json`),n=Buffer.from(r.surface.indices,'base64').length/12;
 r.result=modes?H.HEX_MODES_RECORD:H.HEX_ELASTIC_RECORD;
 r.document=H.setElementChoice(r.document,'hexahedron:2');
 for(const m of [r.mesh,r.values.mesh]){delete m.tetrahedra;m.hexahedra=200;m.nodes_per_cell=27;m.route='hexahedra';if(m.digest)m.digest='of hexahedra';}
 if(!modes){
  r.surface.von_mises_stress=b64(Float32Array.from({length:3*n},(_,i)=>i));
  r.values.maximum_cell_mean_von_mises_stress_by_region={Si:{value:1234.5678,unit:'Pa'}};
 }
 return r;
}

test('S9: choosing hexahedra writes both keys, and going back gives the same text',()=>{
 for(const name of ['model3d-elasticity-run-record.json','model3d-modes-run-record.json']){
  const doc=fixture(name).document,text=JSON.stringify(doc);
  assert.equal(H.elementChoice(doc),'tetrahedron');
  for(const order of [1,2]){
   const hex=H.setElementChoice(doc,`hexahedron:${order}`);
   assert.equal(hex.mesh.element_type,'hexahedron');assert.equal(Object.values(hex.physics)[0].element_order,order);
   assert.equal(H.elementChoice(hex),`hexahedron:${order}`);
   assert.equal(JSON.stringify(H.setElementChoice(hex,'tetrahedron')),text);
  }
  assert.equal(JSON.stringify(doc),text);                                         // the given document is not changed
 }
 assert.throws(()=>H.setElementChoice({mesh:{}},'hexahedron:2'),/Structure and Natural frequencies/);
 assert.throws(()=>H.setElementChoice({mesh:{}},'hexahedron:3'),/8 or 27/);
});

test('the choice is offered where it is taken, and wherever a document must go back from it',()=>{
 const doc=fixture('model3d-elasticity-run-record.json').document,esc=s=>s;
 assert.match(H.elementsHtml(doc,esc),/value="tetrahedron" selected/);
 const heat={physics:{heat:{type:'thermal.steady3d'}},mesh:{element_size:'1 mm'}};
 assert.equal(H.elementsHtml(heat,esc),'');
 heat.mesh.element_type='hexahedron';
 assert.match(H.elementsHtml(heat,esc),/value="hexahedron:" selected disabled/);
 assert.equal(H.setElementChoice(heat,'tetrahedron').mesh.element_type,undefined);
 assert.deepEqual(Object.keys(H.STRINGS.en),Object.keys(H.STRINGS.ko));
});

test('the element order goes along between the two kinds, and nowhere else',()=>{
 const doc=H.setElementChoice(fixture('model3d-elasticity-run-record.json').document,'hexahedron:2');
 const modes=N.addModes(doc).doc;
 assert.equal(H.elementChoice(modes),'hexahedron:2');
 assert.equal(H.elementChoice(E.addStructure(modes).doc),'hexahedron:2');
 assert.equal(Object.values(N.addModes(fixture('model3d-elasticity-run-record.json').document).doc.physics)[0].element_order,undefined);
});

test('a model of layers and boxes starts Structure on hexahedra, and any other shape or kind does not',async()=>{
 const V=await import(STATIC+'workspace-model3d-moisture-edit.mjs');
 const card=()=>JSON.parse(fs.readFileSync(path.join(__dirname,STATIC,'model3d-layer-stack-3d.json'),'utf8')),to=(doc,edit)=>V.changedPhysics(doc,edit);
 const start=to(card(),E.addStructure(card()));
 assert.equal(H.elementChoice(start.doc),'hexahedron:1');assert.equal(start.notice,E.addStructure(card()).notice);        // a text of the language table, unchanged
 // a choice made is kept, and going to frequencies and back as well
 const tets=H.setElementChoice(start.doc,'tetrahedron');
 for(const doc of [tets,start.doc])assert.equal(H.elementChoice(to(N.addModes(doc).doc,E.addStructure(N.addModes(doc).doc)).doc),H.elementChoice(doc));
 // leaving the two kinds gives the mesh back
 const left=to(start.doc,E.removeSolid(start.doc));
 assert.deepEqual(left.doc.mesh,card().mesh);assert.equal(H.followElements(start.doc,left.doc,true).said,'left');
 // a round, a local size, an orthotropic material: tetrahedra, as before
 for(const change of [d=>d.geometry.components.stack3d.features.push({name:'c',type:'cylinder'}),d=>{d.geometry.components.stack3d.features[1].element_size=2;},
  d=>{d.mesh.controls=[{}];},d=>{d.materials.Cu.orthotropic={};}]){
  const doc=card();change(doc);assert.equal(H.elementChoice(E.addStructure(doc).doc),'tetrahedron');assert.equal(H.elementChoice(to(doc,E.addStructure(doc)).doc),'tetrahedron');
 }
});

test('the colour bar names the quantity and its unit on hexahedra as on tetrahedra',async()=>{
 const L=await import(STATIC+'workspace-model3d-legend.mjs');
 for(const modes of [false,true]){
  const tets=fixture(`model3d-${modes?'modes':'elasticity'}-run-record.json`),field=modes?'mode_shape_magnitude':'displacement_magnitude';
  assert.deepEqual(L.legendOf(hexRecord(modes),field),L.legendOf(tets,field));assert.notEqual(L.legendOf(hexRecord(modes),field).unit,L.NO_UNIT);
 }
});

test('a refusal of hexahedra says in both languages where to choose tetrahedra',async()=>{
 const K=await import(STATIC+'workspace-model3d-ko.mjs'),doc=H.setElementChoice(fixture('model3d-elasticity-run-record.json').document,'hexahedron:2');
 // the engine's sentences (mesh3d_hexahedra.py)
 for(const text of ['mesh.element_type "hexahedron" takes boxes, slab layers and rectangular extrudes, whose faces are all normal to x, y or z; cylinder \'pin\' is not one of them. Remove mesh.element_type to mesh this component with tetrahedra',
  'mesh.controls: mesh.element_type "hexahedron" takes one mesh.element_size for the whole grid','materials.Cu.orthotropic: hexahedra take isotropic materials only; remove mesh.element_type to solve this document on tetrahedra',
  'mesh.element_size: 23,328 nodes x 3 = 69,984 displacement unknowns are solved by iteration alone, and the iteration did not solve this model. Use a larger mesh.element_size'])
  assert.ok(H.refusesHexahedra(doc,null,text));
 assert.ok(!H.refusesHexahedra(doc,undefined,'Supports leave the body free'));
 assert.ok(!H.refusesHexahedra(H.setElementChoice(doc,'tetrahedron'),'hexahedra'));
 // both sentences name the control and the choice by the words on the screen
 assert.ok(H.STRINGS.en.use_tetrahedra.includes(H.STRINGS.en.label)&&H.STRINGS.en.tetrahedron.startsWith('Tetrahedra'));
 assert.ok(H.STRINGS.ko.use_tetrahedra.includes(K.model3dKorean('Element type'))&&K.model3dKorean('Tetrahedra, 4 nodes').startsWith('사면체'));
});

test('hexahedra that Studio chose go when a shape no longer fits; those that the user chose stay',async()=>{
 const {Model3dHistory}=await import(STATIC+'workspace-model3d-history.mjs'),V=await import(STATIC+'workspace-model3d-moisture-edit.mjs');
 const card=JSON.parse(fs.readFileSync(path.join(__dirname,STATIC,'model3d-layer-stack-3d.json'),'utf8'));
 let doc=card,said;const history=new Model3dHistory(card);
 // the page's commit: the edit, then whose choice it was, kept with the entry
 const commit=next=>{const e=H.followElements(doc,next,!!history.state?.studio_elements);said=e.said;doc=e.doc;if(history.record(doc)&&e.mine)history.setState({studio_elements:true});};
 const round=d=>{const out=structuredClone(d);out.geometry.components.stack3d.features.push({name:'pin',type:'cylinder',axis:'z',cx:50,cy:50,r:10,zmin:0,zmax:100,material:'Cu'});return out;};
 const start=()=>commit(V.changedPhysics(doc,E.addStructure(doc)).doc);
 start();assert.equal(said,'started');commit(E.setSolidSupport(doc,'z0','fixed'));assert.equal(H.elementChoice(doc),'hexahedron:1');assert.equal(said,null);
 const boxes=JSON.stringify(doc);
 commit(round(doc));
 assert.equal(H.elementChoice(doc),'tetrahedron');assert.equal(said,'unfit');assert.equal(doc.physics.solid.element_order,undefined);
 assert.equal(doc.geometry.components.stack3d.features.length,3);                       // the shape is there
 // Undo gives the boxes and the choice back, still Studio's
 doc=history.undo();assert.equal(JSON.stringify(doc),boxes);
 commit(round(doc));assert.equal(H.elementChoice(doc),'tetrahedron');
 // chosen in Mesh 1: the user's, so the engine's refusal stays
 doc=history.undo();commit(H.setElementChoice(doc,'hexahedron:2'));commit(round(doc));
 assert.equal(H.elementChoice(doc),'hexahedron:2');assert.equal(said,null);
 // a rectangular extrude fits the grid, a local element size does not
 doc=history.undo();doc=history.undo();
 const block=structuredClone(doc);block.geometry.components.stack3d.features.push({name:'e',type:'extrude',profile:{type:'rect'}});
 commit(block);assert.equal(H.elementChoice(doc),'hexahedron:1');
 const local=structuredClone(doc);local.mesh.controls=[{}];commit(local);assert.equal(H.elementChoice(doc),'tetrahedron');
});

test('Studio takes its own hexahedra back when the check counts too many; Undo takes back the edit',async()=>{
 const {Model3dHistory}=await import(STATIC+'workspace-model3d-history.mjs');
 for(const [mesh,many] of [[{ok:true,estimate:{hexahedra:6000,nodes:7000}},false],[{ok:true,estimate:{hexahedra:6001,nodes:7001}},true],[{ok:true,estimate:{tetrahedra:90000}},false],
  [{ok:false,code:'E-MESH-ESTIMATE'},true],[{ok:false,code:'E-MESH-COUNT'},true],[{ok:false,code:'E-3D-COMBINATION'},false],[null,false]])assert.equal(H.tooManyHexahedra(mesh),many);
 const before={a:1},history=new Model3dHistory(before);history.record({a:2});history.setState({studio_elements:true});const at=history.revision;
 history.amend({a:3});assert.deepEqual(history.doc,{a:3});assert.equal(history.state,null);assert.ok(history.revision>at);assert.equal(history.length,2);
 assert.deepEqual(history.undo(),before);assert.deepEqual(history.redo(),{a:3});
 assert.ok(H.STRINGS.en.many&&H.STRINGS.ko.many&&H.STRINGS.en.failed&&H.STRINGS.ko.failed);
 for(const [reply,none] of [[{ok:true,mesh:{ok:true}},false],[{ok:true,mesh:null},false],[{ok:true,mesh:{ok:false,path:'mesh.element_type'}},true],[{ok:true,mesh:{ok:false,code:'E-KEY-MISSING',path:'physics.solid.supports'}},false],[{ok:false,refused:'500'},true],[null,true]])assert.equal(H.hexahedraMayFail(reply),none);
});

test('S10: a session holds the records, reads them back, and recovery keeps their values',()=>{
 for(const modes of [false,true]){
  const r=hexRecord(modes),text=S.writeModel3dSession(r.document,null,[r]),read=S.readModel3dSession(JSON.parse(text));
  assert.equal(read.version,2);assert.deepEqual(read.runs[0],r);
  assert.equal(S.writeModel3dSession(read.document,read.view,read.runs),text);
  const kept=R.valuesOnlyRecord(r);assert.equal(kept.maps,'not kept');assert.ok(S.isRecord(kept,2));
  // a format that this Studio does not know is refused, never read as tetrahedra
  const file=JSON.parse(text);file.runs[0].result=r.result.replace('-v1','-v2');
  assert.throws(()=>S.readModel3dSession(file),/^Error: Run 1 of the model3d session is not a .*hexahedra-run-v1/);
  // the counts belong to the format
  for(const change of [m=>{m.tetrahedra=m.hexahedra;delete m.hexahedra;},m=>{m.nodes_per_cell=20;}]){
   const bad=structuredClone(r);change(bad.mesh);assert.ok(!S.isRecord(bad,2));
  }
  const old=fixture(`model3d-${modes?'modes':'elasticity'}-run-record.json`);old.mesh.hexahedra=1;assert.ok(!S.isRecord(old,2));
 }
});

test('S15: the stored tetrahedral records open as before',()=>{
 for(const name of ['model3d-elasticity-run-record.json','model3d-modes-run-record.json']){
  const r=fixture(name),read=S.readModel3dSession(JSON.parse(S.writeModel3dSession(r.document,null,[r])));
  assert.deepEqual(read.runs[0],r);assert.equal(H.recordKind(r.result),r.result);assert.equal(H.stressNote(r),'');
 }
});

test('S16: a stress on hexahedra is drawn with its own value at each corner of a triangle, in the surface and the cut',()=>{
 const r=hexRecord(),drawn=E.structureSurface(r,'von_mises_stress'),values=f32(r.surface.von_mises_stress);
 assert.deepEqual([...f32(drawn.temperature)],[...values]);
 assert.equal(drawn.temperature_max.value,values.length-1);
 const answer={field:'stress_xx',location:'triangle_corners',positions:b64(Float32Array.from([0,0,0,1,0,0,0,1,0,1,1,0])),
  indices:b64(Uint32Array.from([0,1,2,1,3,2])),values:b64(Float32Array.from([1,2,3,4,5,6])),counts:{points:4,triangles:2}};
 const cut=E.structureCut(answer);
 assert.deepEqual([...f32(cut.temperature)],[1,2,3,4,5,6]);assert.equal(f32(cut.positions).length,18);
 assert.deepEqual([...f32(E.structureCut({...answer,location:'triangles',values:b64(Float32Array.from([7,8]))}).temperature)],[7,7,7,8,8,8]);
});

test('S11: the words of a hexahedral run count hexahedra',()=>{
 const r=hexRecord(),old=fixture('model3d-elasticity-run-record.json');
 const said=[H.meshText(r.mesh),M.studioEstimateText({hexahedra:200,nodes_per_cell:27,seconds:1}),
  M.meshDoneText({stats:{nodes:5,hexahedra:200,nodes_per_cell:27,regions:1}},{elapsed_s:1}),
  JSON.stringify(H.cellRows({nodes:5,hexahedra:200,nodes_per_cell:27,regions:1,longest_over_shortest:2,surface_triangles:8})),
  M.otherMeshText([r,{...r,values:{...r.values,mesh:{...r.values.mesh,digest:'x',hexahedra:300}}}],0)];
 for(const text of said){assert.match(text,/hexahedra/i);assert.doesNotMatch(text,/tetrahedra/i);}
 assert.equal(said[1],'200 hexahedra of 27 nodes · about 1 s');
 assert.match(H.meshText(old.mesh),/tetrahedra/);
 assert.equal(M.meshRelation(r.values,old.values),'different');
 assert.deepEqual(H.meanStressRows(r.values),[['Largest cell mean of the von Mises stress, Si','1235 Pa']]);
 assert.match(H.stressNote(r),/not averaged/);
 assert.equal(C.pairProblem([r,old],0,1),null);                                   // one kind: Compare takes the pair
 assert.deepEqual(F.quantitiesOf(r),F.quantitiesOf(old));
 assert.equal(M.keptRunFor(r.document,[r]),0);
});

test('a cut names its values in their own unit; a heat cut stays in kelvin',()=>{
 const cut=unit=>({axis:'y',at:5,temperature_min:{value:1,unit},temperature_max:{value:3,unit}});
 assert.equal(M.cutLegend(cut('Pa'),'mm'),'Cut y = 5 mm: 1–3 Pa');assert.match(M.cutSpanText(cut('Pa')),/1–3 Pa \(2 Pa\)/);
 assert.equal(M.cutLegend(cut('K'),'mm'),'Cut y = 5 mm: 1–3 K');assert.equal(M.cutLegend(cut('1'),'mm'),'Cut y = 5 mm: 1–3');
});
