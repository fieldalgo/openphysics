// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Values with an accepted warning on the 3D page (workspace-accepted.mjs): shown and edited as the value alone, and
// written back with the reason while the value is the accepted one.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const load=name=>import(pathToFileURL(path.join(DIR,name)).href);
let A,T;before(async()=>{A=await load('workspace-accepted.mjs');T=await load('workspace-model3d-thermoelectric.mjs');});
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
 for(const [name,shipped] of documents()){
  const plain=A.withoutAcceptances(shipped).doc;                              // one example accepts two warnings itself
  const kind=Object.values(plain.physics)[0].type;if(!MODEL3D_KINDS.includes(kind))continue;
  const written={...plain,...Object.fromEntries(['materials','physics','mesh'].filter(k=>plain[k]).map(k=>[k,annotated(plain[k])]))};
  const {doc,accepted}=A.withoutAcceptances(written);if(accepted.length)seen.add(kind);
  assert.equal(text(doc),text(plain),name);assert.equal(text(A.withAcceptances(doc,accepted)),text(written),name);
  const rows=M.treeRows(doc,null,null,{});assert.ok(rows.length>4&&!/\[object|undefined/.test(rows.map(r=>`${r.label} ${r.note}`).join('\n')),name);
 }
 console.log([...seen].sort().join(' '));assert.ok(seen.size>=20,[...seen].join(' '));
});
test('the pages send and compare the written document, never the plain one',()=>{
 const PLAIN={model3d:['keptRunFor(doc','{doc,component','{doc:next','writeModel3dSession(doc','documentDigest(doc','model3dSequenceHeading(doc'],
  physics2d:['{doc:asked}','{doc:job.doc}','matches(rec,doc','Session(doc'],magnetics2d:['{doc}','{doc:asked}','canonicalJson(doc)','Session(doc'],
  shell:['{doc}','{doc:asked}','{doc:mine.doc}','canonicalJson(doc)','Session(doc','documentText(doc'],
  multiphysics:['JSON.stringify(doc','clone(doc),sentSignature','Freshness(lastRun,doc','({document:doc']};
 for(const [name,calls] of Object.entries(PLAIN)){const page=fs.readFileSync(path.join(DIR,`workspace-${name}-view.mjs`),'utf8');
  for(const plain of calls)assert.ok(!page.includes(plain),`${plain} in workspace-${name}-view.mjs: use written()`);}
});
test('2D flow: a vector written {unit, values} is shown, stays when unchanged and is replaced when typed over',async()=>{
 const L=await load('workspace-physics2d-flow.mjs'),geometry={version:1,components:{c:{dimension:'2d'}}},v={unit:'mm/s',values:[0,1]};
 const doc={geometry,materials:{},physics:{flow:{type:'flow.stokes2d',prescribed_velocity:{left:v},traction:{right:{unit:'Pa',values:[2,0]}},body_force_density:{unit:'N/m^3',values:[0,5]}}}};
 const rows=L.treeRows(doc).map(r=>r[2]).join('\n');assert.match(rows,/x 0 mm\/s, y 1 mm\/s/);assert.match(rows,/x 2 Pa, y 0 Pa/);assert.match(rows,/0 N\/m\^3, 5 N\/m\^3/);
 const same=L.setBodyForce(L.setBoundary(doc,'left',{condition:'velocity',value:['0 mm/s','1 mm/s']}),['0 N/m^3','5 N/m^3']);assert.deepEqual(same,doc);
 assert.deepEqual(L.setBoundary(doc,'left',{condition:'velocity',value:['0 mm/s','2 mm/s']}).physics.flow.prescribed_velocity.left,['0 mm/s','2 mm/s']);
});
