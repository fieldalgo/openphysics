// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Open of a bare document, for every shipped example: each has a page, or a refusal that names its type. Before
// this, all of them went to the multiphysics page, which could not draw 47 of the 89: a shape or background without a
// material ended in "Cannot read properties of undefined". tools/studio_browser/
// open_documents_browser.mjs opens the same files in a browser.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const EXAMPLES=path.join(__dirname,'../../examples/simcase');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const names=fs.readdirSync(EXAMPLES).filter(n=>n.endsWith('.json')).sort();
const read=name=>JSON.parse(fs.readFileSync(path.join(EXAMPLES,name),'utf8'));
const typeOf=doc=>Object.values(doc.physics)[0].type;

test('a shape or background without a material has a label',async()=>{
 const {materialLabel}=await import(STATIC+'workspace-multiphysics.mjs');
 for(const none of [undefined,null,''])assert.equal(materialLabel(none),'no material');
 assert.equal(materialLabel('oxide'),'Oxide');
});

test('every shipped example opens on a page that takes it, or is refused by its type',async()=>{
 const {pageOfDocument}=await import(STATIC+'workspace-open-document.mjs');
 const {materialUses,materialLabel,geometryOf}=await import(STATIC+'workspace-multiphysics.mjs');
 const {writeModel3dSession,readModel3dSession,MODEL3D_KINDS}=await import(STATIC+'workspace-model3d-session.mjs');
 const shell=await import(STATIC+'workspace-shell.mjs'),magnetics=await import(STATIC+'workspace-magnetics2d.mjs');
 const flow=await import(STATIC+'workspace-physics2d.mjs');
 flow.registerAdapter((await import(STATIC+'workspace-physics2d-flow.mjs')).FLOW_ADAPTER);     // as the page does
 const entries={shell:shell.entryOf,magnetics2d:magnetics.entryOf,physics2d:flow.entryOf},count={};
 assert.ok(names.length>=89);
 for(const name of names){
  const doc=read(name),target=pageOfDocument(doc);
  count[target.page??'refused']=(count[target.page??'refused']??0)+1;
  if(target.refusal){assert.ok(target.refusal.includes(typeOf(doc))&&target.refusal.includes('simcase run'),name);continue;}
  if(target.page==='model3d'){
   assert.ok(MODEL3D_KINDS.includes(typeOf(doc)),name);
   assert.deepEqual(readModel3dSession(JSON.parse(writeModel3dSession(doc))).document,doc,name);
  }else if(target.page==='multiphysics'){
   const block=geometryOf(doc);
   for(const use of materialUses(doc))assert.ok(use.label,name);
   for(const ref of [block?.background?.material,...(block?.features??[]).map(f=>f.material)])assert.ok(materialLabel(ref),name);
  }else assert.ok(entries[target.page](doc),name);
 }
 for(const page of ['model3d','shell','magnetics2d','physics2d','multiphysics','refused'])assert.ok(count[page]>0,page);
});

test('the page follows the type and the geometry, not the file name',async()=>{
 const {pageOfDocument,typesOfDocument}=await import(STATIC+'workspace-open-document.mjs');
 const solid={version:1,components:{part:{dimension:'3d'}}},flat={version:1,components:{part:{dimension:'2d'}}};
 assert.deepEqual(pageOfDocument({geometry:solid,physics:{a:{type:'acoustics.pressure3d'}}}),{page:'model3d'});
 assert.deepEqual(pageOfDocument({geometry:solid}),{page:'model3d'});                          // a mesh-only document
 assert.match(pageOfDocument({geometry:solid,physics:{a:{type:'some.new3d'}}}).refusal,/no page for some\.new3d documents/);
 assert.deepEqual(pageOfDocument({geometry:flat,physics:{a:{type:'some.new2d'}}}),{page:'multiphysics'});
 // two physics are a coupled model, whatever their types
 assert.deepEqual(pageOfDocument({geometry:flat,physics:{a:{type:'flow.stokes2d'},b:{type:'thermal.steady2d'}}}),{page:'multiphysics'});
 assert.deepEqual(typesOfDocument({physics:{a:{type:'x'},b:{type:'x'},c:{},d:null}}),['x']);
 for(const broken of [{},{physics:[]},{physics:null,geometry:null}])assert.deepEqual(pageOfDocument(broken),{page:'multiphysics'});
});

test('the refusal and the opening message have Korean words',async()=>{
 const {korean}=await import(STATIC+'workspace-cad-ko.mjs');
 assert.equal(korean('Session open failed: Studio has no page for mechanics.buckling3d documents; run the file with simcase run. Current inputs and results kept.'),
  '세션을 열지 못했습니다: Studio에는 mechanics.buckling3d 문서를 보여 주는 화면이 없습니다. simcase run으로 실행하십시오. 현재 입력값과 결과를 유지합니다.');
 assert.equal(korean('Opened flow_lid_cavity.json: the document; nothing was run.'),'flow_lid_cavity.json 문서를 열었습니다. 아무것도 실행하지 않았습니다.');
});
