// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Values with an accepted warning on the 3D page (workspace-model3d-accepted.mjs): shown and edited as the value alone, and
// written back with the reason while the value is the accepted one.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const load=name=>import(pathToFileURL(path.join(DIR,name)).href);
let A,T;before(async()=>{A=await load('workspace-model3d-accepted.mjs');T=await load('workspace-model3d-thermoelectric.mjs');});
const why={'W-MAGNITUDE':'measured'},as=value=>({value,accept:why});
const DOC={openphysics:'0.3',geometry:{components:{c:{accept:{'I-X':'kept'}}}},
 materials:{leg:{seebeck_coefficient:'200 uV/K',electrical_conductivity:as('1e9 S/m'),thermal_conductivity:as('2 W/(m K)')}},
 physics:{te:{type:'thermoelectric.steady3d',inward_current:{z0:as('5 A')},prescribed_electric_potential:{z1:'0 V'},
  external_resistor:{boundaries:['a','b'],resistance:as('1 Ohm')}}}};
const text=JSON.stringify;

test('out and back: the same text, and an unannotated document is itself',()=>{
 const {doc,accepted}=A.withoutAcceptances(DOC);
 assert.equal(accepted.length,4);assert.equal(doc.physics.te.inward_current.z0,'5 A');assert.equal(doc.materials.leg.electrical_conductivity,'1e9 S/m');
 assert.deepEqual(doc.geometry,DOC.geometry);                                     // an entry's own `accept` is no annotated value
 assert.equal(text(A.withAcceptances(doc,accepted)),text(DOC));
 const plain=A.withoutAcceptances(doc);assert.equal(plain.doc,doc);assert.deepEqual(plain.accepted,[]);assert.equal(A.withAcceptances(doc,[]),doc);
});

test('an acceptance follows its value: not to another value or a deleted entry, back with the old value',()=>{
 const {doc,accepted}=A.withoutAcceptances(DOC),edited=T.setThermoValue(doc,'inward_current','z0','6 A');
 const out=A.withAcceptances(edited,accepted);
 assert.equal(out.physics.te.inward_current.z0,'6 A');assert.deepEqual(out.materials,DOC.materials);
 assert.equal(edited.materials.leg.electrical_conductivity,'1e9 S/m');            // the page's document is not written to
 assert.equal(text(A.withAcceptances(T.setThermoValue(edited,'inward_current','z0','5 A'),accepted)),text(DOC));
 const gone=JSON.parse(text(doc));delete gone.materials.leg;delete gone.physics.te.external_resistor;
 assert.equal(A.withAcceptances(gone,accepted).materials.leg,undefined);
});

test('of two reasons for one value the first of the list holds',()=>{
 const newer={path:['physics','te','inward_current','z0'],entry:{value:'5 A',accept:{'W-MAGNITUDE':'newer'}}};
 const {doc,accepted}=A.withoutAcceptances(DOC);
 assert.equal(A.withAcceptances(doc,[newer,...accepted]).physics.te.inward_current.z0.accept['W-MAGNITUDE'],'newer');
});

// every 3D document of the shipped examples and of the stored run records, each unit text annotated
const documents=()=>{
 const from=(dir,pick)=>fs.readdirSync(dir).filter(f=>f.endsWith('.json')).map(f=>[f,pick(JSON.parse(fs.readFileSync(path.join(dir,f),'utf8')))]);
 return [...from(path.join(__dirname,'..','..','examples','simcase'),d=>d),...from(path.join(__dirname,'studio_session_fixtures'),d=>d.document)]
  .filter(([,d])=>d?.physics&&Object.values(d.geometry?.components??{}).some(c=>c.dimension==='3d'));};
const annotated=node=>Array.isArray(node)?node:typeof node==='string'&&/^[-+]?[\d.]+(e[-+]?\d+)? \S/i.test(node)?as(node):
 node!==null&&typeof node==='object'?Object.fromEntries(Object.entries(node).map(([k,v])=>[k,annotated(v)])):node;
test('the tree of every 3D kind the page runs reads the same with every quantity annotated, its element size included',async()=>{
 const M=await load('workspace-model3d.mjs'),{MODEL3D_KINDS}=await load('workspace-model3d-session.mjs'),seen=new Set();
 for(const [name,plain] of documents()){
  const kind=Object.values(plain.physics)[0].type;if(!MODEL3D_KINDS.includes(kind))continue;
  const written={...plain,...Object.fromEntries(['materials','physics','mesh'].filter(k=>plain[k]).map(k=>[k,annotated(plain[k])]))};
  const {doc,accepted}=A.withoutAcceptances(written);if(accepted.length)seen.add(kind);
  assert.equal(text(doc),text(plain),name);assert.equal(text(A.withAcceptances(doc,accepted)),text(written),name);
  const rows=M.treeRows(doc,null,null,{});assert.ok(rows.length>4&&!/\[object|undefined/.test(rows.map(r=>`${r.label} ${r.note}`).join('\n')),name);
 }
 console.log([...seen].sort().join(' '));assert.ok(seen.size>=20,[...seen].join(' '));
});
test('the page sends and compares the written document, never the plain one',()=>{
 const view=fs.readFileSync(path.join(DIR,'workspace-model3d-view.mjs'),'utf8');
 for(const plain of ['keptRunFor(doc','{doc,component','{doc:next','writeModel3dSession(doc','documentDigest(doc','model3dSequenceHeading(doc'])assert.ok(!view.includes(plain),`${plain} in workspace-model3d-view.mjs: use written()`);
});
