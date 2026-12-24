// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A vector written {"unit", "values"} reads on the pages as the list of its components: the trees of the explicit dynamics,
// porous-media and conjugate heat documents are those of the documents as shipped.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const STATIC=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const example=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'..','..','examples','simcase',`${name}.json`),'utf8'));
let X,P,C;before(async()=>{[X,P,C]=await Promise.all(['workspace-model3d-explicit.mjs','workspace-physics2d-porous.mjs','workspace-physics2d-conjugate.mjs'].map(n=>import(pathToFileURL(path.join(STATIC,n)).href)));});

const QUANTITY=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s+(\S.*)$/;
/** The document with every list of two or three quantities of one unit written {unit, values}; `count` of them. */
function tagged(doc){
 let count=0;
 const write=v=>{
  if(Array.isArray(v)){
   const parts=v.map(x=>typeof x==='string'?QUANTITY.exec(x):null);
   if((v.length===2||v.length===3)&&parts.every(p=>p&&p[2]===parts[0][2])){count++;return {unit:parts[0][2],values:parts.map(p=>Number(p[1]))};}
   return v.map(write);}
  return v!==null&&typeof v==='object'?Object.fromEntries(Object.entries(v).map(([k,x])=>[k,write(x)])):v;};
 const out={...doc,physics:write(doc.physics)};assert.ok(count>0);return out;
}
test('explicit dynamics: the tree, the texts of its pages and whether anything moves',()=>{
 for(const name of ['explicit_bar_impact','explicit_sphere_indentation']){
  const plain=example(name),other=tagged(plain);
  assert.deepEqual(X.explicitRows(other),X.explicitRows(plain),name);
  assert.equal(X.somethingMoves(X.explicitOf(other)),true);
  for(const [k,c] of Object.entries(X.explicitOf(plain).contact||{}))assert.equal(X.contactText(X.explicitOf(other).contact[k]),X.contactText(c));
 }
 assert.equal(X.vectorText({unit:'m/s',values:[-1,0,0]}),'-1 m/s, 0 m/s, 0 m/s');
 assert.equal(X.vectorText({value:{unit:'Pa',values:[1,0,0]},factor:{waveform:'sine',amplitude:2,frequency:'1 kHz'}}),'1 Pa, 0 Pa, 0 Pa × sine 2, 1 kHz');
 assert.equal(X.somethingMoves({initial_velocity:{a:{unit:'m/s',values:[0,0,0]}}}),false);
});
test('porous media: gravity in the tree',()=>{
 const plain=example('porous_sheet_pile_seepage');
 const entry=Object.keys(plain.physics)[0];plain.physics[entry].gravitational_acceleration??=['0 m/s^2','-9.81 m/s^2'];
 assert.deepEqual(P.POROUS_ADAPTER.treeRows(tagged(plain),null,null),P.POROUS_ADAPTER.treeRows(plain,null,null));
});
test('conjugate heat: the flow of the boundaries, and a form left as it is keeps the notation',()=>{
 const plain=example('conjugate_chip_channel'),other=tagged(plain);
 assert.deepEqual(C.CONJUGATE_ADAPTER.treeRows(other,null,null),C.CONJUGATE_ADAPTER.treeRows(plain,null,null));
 const name=C.boundaryNames(plain).find(n=>C.flowConditionOf(plain,n).condition!=='free'&&Array.isArray(C.flowConditionOf(plain,n).value)),{condition,value}=C.flowConditionOf(other,name);
 assert.deepEqual(C.setFlowBoundary(other,name,{condition,value}),other);
 assert.notDeepEqual(C.setFlowBoundary(other,name,{condition,value:[value[0],value[1].replace(/^\S+/,'7')]}),other);
});
