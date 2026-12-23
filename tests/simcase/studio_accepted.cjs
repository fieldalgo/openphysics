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

test('a reason goes with its item when a list is rearranged',async()=>{
 const S=await load('workspace-shell.mjs'),ply=(material,thickness,rotation='0 deg')=>({material,thickness,rotation});
 const stack=layers=>{const d=JSON.parse(fs.readFileSync(path.join(__dirname,'..','..','examples','simcase','plate_angle_ply_clamped.json'),'utf8')),e=Object.values(d.physics)[0];
  const m=e.layers[0].material;e.layers=layers.map(l=>({...l,material:m}));return {d,m};};
 const layersOf=d=>Object.values(d.physics)[0].layers;
 const opened=layers=>{const k=A.acceptanceKeeper(),{d}=stack(layers);return {k,doc:k.open(d),written:x=>layersOf(k.written(x)).map(l=>[l.thickness?.accept?'why':l.thickness,l.rotation?.accept?'why':l.rotation])};};
 // two equal plies, the first with a reason: moved up or down, and either one removed
 const two=()=>opened([ply('m',as('0.25 mm')),ply('m','0.25 mm')]);
 let t=two();assert.deepEqual(t.written(t.k.edited(x=>S.moveLayer(x,0,1),t.doc)),[['0.25 mm','0 deg'],['why','0 deg']]);
 t=two();assert.deepEqual(t.written(t.k.edited(x=>S.removeLayer(x,0),t.doc)),[['0.25 mm','0 deg']]);
 t=two();assert.deepEqual(t.written(t.k.edited(x=>S.removeLayer(x,1),t.doc)),[['why','0 deg']]);
 // the reason of the angle goes too, and later edits and the way back keep to the items
 t=opened([ply('m','0.25 mm',as('45 deg')),ply('m','0.25 mm','-45 deg'),ply('m',as('0.3 mm'),'90 deg')]);
 const moved=t.k.edited(x=>S.moveLayer(x,0,2),t.doc);
 assert.deepEqual(t.written(moved),[['0.25 mm','-45 deg'],['why','90 deg'],['0.25 mm','why']]);
 assert.deepEqual(t.written(t.k.edited(x=>S.setLayer(x,2,{thickness:'0.4 mm',rotation:'45 deg'}),moved)),[['0.25 mm','-45 deg'],['why','90 deg'],['0.4 mm','why']]);
 assert.deepEqual(t.written(t.doc),[['0.25 mm','why'],['0.25 mm','-45 deg'],['why','90 deg']]);      // Undo
 assert.equal(t.k.dropped('en'),'');
});

test('without the edit itself the items are told apart by what they hold; a reason whose item cannot be told is dropped and said',()=>{
 const open=list=>{const k=A.acceptanceKeeper();return {k,doc:k.open({list})};},of=(k,d)=>k.written(d).list.map(v=>v.w?.accept?`${v.n}!`:v.n);
 const a=()=>({n:'a',w:as('1 mm')}),b={n:'b',w:'1 mm'},c={n:'c',w:'1 mm'},plain=n=>({n,w:'1 mm'});
 for(const [next,want] of [[['b','a','c'],['b','a!','c']],[['b','c'],['b','c']],[['a','a','b','c'],['a!','a','b','c']],[['x','a','b','c'],['x','a!','b','c']],[['c','b','a'],['c','b','a!']]]){
  const {k,doc}=open([a(),b,c]);assert.deepEqual(of(k,k.taken({list:next.map(plain)},doc)),want);assert.equal(k.dropped('en'),'');}
 // an edit at its place is no rearrangement: the value keeps its reason, and gets it back with the old value
 {const {k,doc}=open([a(),b]),other=k.taken({list:[{n:'a',w:'2 mm'},b]},doc);assert.deepEqual(of(k,other),['a','b']);assert.deepEqual(of(k,k.taken({list:[plain('a'),b]},other)),['a!','b']);}
 // of two equal items one is gone: which one?
 {const {k,doc}=open([a(),plain('a'),b]);assert.deepEqual(of(k,k.taken({list:[plain('a'),b]},doc)),['a','b']);assert.equal(k.dropped('en'),A.REASON_DROPPED.en);assert.equal(k.dropped('en'),'');}
 {const {k,doc}=open([a(),plain('a'),b]);k.taken({list:[plain('a'),b]},doc);assert.match(k.dropped('ko'),/이유를 뗐습니다/);}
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
