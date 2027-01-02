// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A moving conductor (em.moving_conductor3d) names its body by region, and the 3D page edits no key of that kind:
//  a  renaming the moving feature renames the motion's region with it (the server accepts the sphere renamed orb; the
//     rename alone it refused: "no region of that name; the regions are background, orb");
//  b  deleting the moving feature (or removing the plate's layer), making it void, or giving it (or the plate's layer) a material that does not
//     conduct is refused before the document changes, in words that name the motion, the material and the property,
//     in English and Korean (the server refused each: E-SELECTION-UNKNOWN, or "region ball does not conduct");
//  c  the same edits that leave a model the server accepts stay allowed: another conductor for the ball, a layer
//     renamed beside the plate's material region, a model without moving conductors;
//  d  the page routes a feature's deletion, a layer's removal and a field edit through the guard before it commits.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M,G,L;
before(async()=>{
 M=await import(STATIC+'workspace-model3d.mjs');G=await import(STATIC+'workspace-model3d-switches.mjs');
 L=await import(STATIC+'workspace-cad-language.mjs');
});
const read=file=>JSON.parse(fs.readFileSync(path.join(__dirname,file),'utf8'));
const sphere=()=>read('moving_sphere_40mm.json');
const plate=()=>read('studio_session_fixtures/model3d-moving-plate-run-record.json').document;
const field=(doc,i,test)=>M.fieldsOf(doc,`feature:${i}`).find(test);
const HANGUL=/[\uac00-\ud7a3]/;

test('a: renaming the moving feature renames the motion region with it',()=>{
 const doc=sphere(),name=field(doc,0,f=>f.kind==='name'),renamed=M.editField(doc,name,'orb').doc;
 const out=G.movingEdit(doc,renamed);
 assert.equal(out.problem,undefined);
 assert.equal(out.doc.physics.spin.motion.ball.region,'orb');
 assert.equal(out.doc.geometry.components.box.features[0].name,'orb');
 assert.equal(doc.physics.spin.motion.ball.region,'ball');                              // the input is not changed
 const rest=JSON.parse(JSON.stringify(out.doc));rest.physics.spin.motion.ball.region='ball';rest.geometry.components.box.features[0].name='ball';
 assert.deepEqual(rest,doc);                                                            // nothing else changes
});

test('b: deleting the body, making it void or giving it a material that does not conduct is refused, in both languages',()=>{
 const doc=sphere(),kept=JSON.stringify(doc),mat=field(doc,0,f=>f.kind==='material');
 const gone=G.movingEdit(doc,M.deleteFeature(doc,0));
 assert.equal(gone.problem,"ball is the moving conductor of motion ball (Moving conductors (3D)), and this page does not edit the motion: change motion ball's region in the file first.");
 assert.equal(gone.doc,undefined);
 assert.equal(G.movingEdit(doc,M.editField(doc,mat,'').doc).problem,gone.problem);       // void: no region of that name
 const air=G.movingEdit(doc,M.editField(doc,mat,'air').doc);
 assert.equal(air.problem,"ball is the moving conductor of motion ball (Moving conductors (3D)): air has no electrical_conductivity above 0, and only conductors move. Give ball a material with electrical_conductivity above 0, or change motion ball's region in the file, first.");
 assert.equal(JSON.stringify(doc),kept);
 const p=plate(),layer=field(p,0,f=>f.key==='features[0].layers[1].material');
 assert.match(G.movingEdit(p,M.editField(p,layer,'air').doc).problem,/^aluminium is the moving conductor of motion plate \(Moving conductors \(3D\)\)/);
 const removed=G.movingEdit(p,M.removeLayer(p,0,1));                                   // the plate's layer: its body goes
 assert.equal(removed.problem,"aluminium is the moving conductor of motion plate (Moving conductors (3D)), and this page does not edit the motion: change motion plate's region in the file first.");
 assert.equal(removed.doc,undefined);
 const below=M.removeLayer(p,0,0);assert.equal(G.movingEdit(p,below).doc,below);          // an air layer goes as before
 for(const text of [gone.problem,air.problem]){
  const ko=L.koreanOf(text);assert.notEqual(ko,text);assert.match(ko,HANGUL);assert.match(ko,/motion ball/);
 }
 assert.match(L.koreanOf(air.problem),/air의 electrical_conductivity/);
});

test('c: the same edits that leave an accepted model stay allowed',()=>{
 const doc=sphere();doc.materials.aluminium={electrical_conductivity:'3.5e7 S/m'};
 const other=G.movingEdit(doc,M.editField(doc,field(doc,0,f=>f.kind==='material'),'aluminium').doc);
 assert.equal(other.problem,undefined);assert.equal(other.doc.geometry.components.box.features[0].material,'aluminium');
 const p=plate(),renamed=M.editField(p,field(p,0,f=>f.key==='features[0].layers[1].name'),'slab').doc;
 assert.equal(G.movingEdit(p,renamed).doc,renamed);                                    // the motion names the material region
 const heat=JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8')),cut=M.deleteFeature(heat,1);
 assert.equal(G.movingEdit(heat,cut).doc,cut);
});

test('d: the page routes a deletion and a field edit through the guard before it commits',()=>{
 const view=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8');
 assert.match(view,/const moved=movingEdit\(doc,deleteFeature\(doc,i\)\);[^\n]*\n\s*if\(moved\.problem\)\{lastNotice=\{text:moved\.problem,undo:false,refusal:true\};renderDock\(\);return;\}\n[^\n]*commit\(moved\.doc\)/);
 assert.match(view,/try\{const j=\+b\.dataset\.m3Unlayer,moved=movingEdit\(doc,removeLayer\(doc,i,j\)\);[^\n]*\n\s*if\(moved\.problem\)\{lastNotice=\{text:moved\.problem,undo:false,refusal:true\};renderDock\(\);return;\}\n[^\n]*commit\(moved\.doc\);/);
 assert.match(view,/const out=editField\(doc,field,input\.value,[^\n]*\n[^\n]*\n\s*const moved=movingEdit\(doc,out\.doc\);[^\n]*\n\s*if\(moved\.problem\)[^\n]*\n\s*drafts\.delete\(field\.key\);commit\(moved\.doc\);/);
});
