// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A feature takes no name the engine gives to something else (workspace-model3d.mjs editField): a face tag of the
// domain (x0 to z1, left, right, bottom, top), void, domain, and, for a feature that is not a layers feature, the name of
// a named selection or a boundary tag of the component. Each such rename was accepted by the page and then refused by
// the server (counted over the accepted 3D documents: 1,087 of 1,091 refused); the four it took rename a layers
// feature to a selection's name, which stays allowed. The refusal comes before the document changes.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card=()=>{const d=JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
 const c=d.geometry.components.stack3d;c.selections={cu:{region:'via'}};c.boundary_tags=[{tag:'hot',select:{boundary:'via.z1'}}];return d;};
const at=(d,name)=>d.geometry.components.stack3d.features.findIndex(f=>f.name===name);
const rename=(d,name,to)=>M.editField(d,{key:`features[${at(d,name)}].name`,kind:'name'},to);

test('a face tag, void and domain are refused as a feature name, with the reason',()=>{
 for(const to of ['x0','x1','y0','y1','z0','z1','left','right','bottom','top']){
  const d=card(),kept=JSON.stringify(d);
  assert.deepEqual(rename(d,'via',to),{problem:`${to} is the name of a face of the domain; a feature takes another name.`},to);
  assert.equal(JSON.stringify(d),kept);
  assert.ok(rename(card(),'stack',to).problem,`stack -> ${to}`);
 }
 assert.equal(rename(card(),'via','void').problem,'void is the name of the empty space the features leave; a feature takes another name.');
 assert.equal(rename(card(),'via','domain').problem,"domain is the name of the component's domain; a feature takes another name.");
});

test("a selection's or a boundary tag's name is refused for a box, taken for a layers feature",()=>{
 assert.equal(rename(card(),'via','cu').problem,'cu is already the name of a selection; a feature takes another name.');
 assert.equal(rename(card(),'via','hot').problem,'hot is already the name of a boundary tag; a feature takes another name.');
 assert.ok(rename(card(),'stack','cu').doc);                                   // the server takes this one
 assert.ok(rename(card(),'via','post').doc);                                   // an ordinary new name as before
});
