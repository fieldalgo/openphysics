// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A physics switch of the 3D page on a model whose regions name a physmat library material (layered_column.json:
// layer plane is "physmat:copper_vs_temperature"): the readers of every kind the page switches to but
// thermal.steady3d take no library property (em.driven3d only "physmat:vacuum"), and the server refused each switch
// with E-CONTRACT "library properties for this physics are not supported".
//  a  the library policy the page holds is the readers' own (slot_table.json) for every kind it switches to;
//  b  each switch to a kind that takes no library property is refused before the document changes, in words that name
//     the kind, the material to replace and where the geometry uses it, that the kind takes only local properties,
//     in English and Korean;
//  c  switches that leave an accepted model stay allowed: to Steady on the column (steady heat reads the library; the
//     server accepts the result), to Time dependent on a model of local materials (accepted), and every switch once
//     the layer has a local material;
//  d  the page shows the refusal of Structure, Natural frequencies, Contact and Explicit dynamics as a notice.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let G,T,J,S,E,Mo,P,N,X,W,Q,L;
before(async()=>{
 const imp=n=>import(STATIC+n);
 G=await imp('workspace-model3d-switches.mjs');T=await imp('workspace-model3d-transient.mjs');J=await imp('workspace-model3d-joule.mjs');
 S=await imp('workspace-model3d-stress.mjs');E=await imp('workspace-model3d-structure.mjs');Mo=await imp('workspace-model3d-modes.mjs');
 P=await imp('workspace-model3d-prestressed.mjs');N=await imp('workspace-model3d-nonlinear.mjs');X=await imp('workspace-model3d-explicit.mjs');
 W=await imp('workspace-model3d-wave.mjs');Q=await imp('workspace-model3d-moisture.mjs');L=await imp('workspace-cad-language.mjs');
});
const column=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'data','layered_column.json'),'utf8'));
const HANGUL=/[\uac00-\ud7a3]/;
// [kind, the page's switch]
const switches=()=>[
 ['thermal.transient3d',d=>T.switchStudy(d,'transient')],['joule.steady3d',J.addElectricCurrents],['mechanics.thermoelastic3d',S.addSolidMechanics],
 [E.ELASTIC,E.addStructure],[Mo.MODES,Mo.addModes],[P.PRESTRESSED,P.addPrestressed],[N.CONTACT,N.addContact],[N.PLASTIC,N.addPlasticity],
 [N.HYPER,N.addLargeDeformation],[N.FINITE,N.addFinitePlasticity],[X.EXPLICIT,d=>X.addExplicit(d,['memory'])],
 ...[W.DRIVEN,W.INDUCTION,W.PRESSURE,W.AMODES,W.MAGNETOSTATICS,W.EDDY,W.PIEZO_MODES,W.PIEZO_HARMONIC,W.TOPOLOGY,W.STOKES3D,W.NAVIER_STOKES3D,
  Q.MOISTURE,Q.HYGROTHERMAL].map(k=>[k,d=>W.addWave(d,k)])];

test('a: the library policy is the readers\' own for every kind the page switches to',()=>{
 const table=JSON.parse(fs.readFileSync(path.join(__dirname,'..','..','packages','simcase','src','simcase','slot_table.json'),'utf8'));
 const policy=new Map(table.slots.filter(e=>e.pattern==='materials.*'&&e.kind==='override').map(e=>[e.physics_kind,e.library??'none']));
 const module=new Map(Object.entries(table.kinds).flatMap(([m,types])=>types.map(t=>[t,m])));
 for(const [kind] of [['thermal.steady3d'],...switches()]){
  const expected=policy.get(kind)??policy.get(module.get(kind));
  assert.ok(expected,`${kind}: no policy in slot_table.json`);
  assert.equal(G.libraryPolicy(kind),expected,kind);
 }
});

test('b: each switch to a kind without library properties is refused, naming the material, in both languages',()=>{
 for(const [kind,change] of switches()){
  const doc=column(),kept=JSON.stringify(doc);
  let message=null;try{change(doc);}catch(e){message=e.message;}
  assert.ok(message,`${kind}: not refused`);
  const vacuum=kind===W.DRIVEN;
  assert.match(message,vacuum?/ takes only local material properties and, of the library, "physmat:vacuum": /:/ takes only local material properties, not library ones: /,kind);
  assert.match(message,/replace "physmat:copper_vs_temperature" \(layer plane of stack\) with a material of this model first\.$/,kind);
  assert.equal(JSON.stringify(doc),kept,`${kind}: the document changed`);
  const ko=L.koreanOf(message);
  assert.notEqual(ko,message,kind);assert.match(ko,HANGUL);assert.match(ko,/"physmat:copper_vs_temperature"\(stack의 층 plane\)/);
  assert.match(ko,vacuum?/로컬 재료 물성과 라이브러리의 "physmat:vacuum"만 받습니다/:/로컬 재료 물성만 받고 라이브러리 물성은 받지 않습니다/);
 }
 let message;try{T.switchStudy(column(),'transient');}catch(e){message=e.message;}
 assert.equal(message,'Time-dependent heat transfer (3D) takes only local material properties, not library ones: replace "physmat:copper_vs_temperature" (layer plane of stack) with a material of this model first.');
 assert.equal(L.koreanOf(message),'시간 의존 열전달 (3D)은(는) 로컬 재료 물성만 받고 라이브러리 물성은 받지 않습니다. 먼저 "physmat:copper_vs_temperature"(stack의 층 plane)을(를) 이 모델의 재료로 바꾸세요.');
});

test('c: switches that leave an accepted model stay allowed',()=>{
 // the column made time dependent in the file, with a fixed temperature: Steady reads the library (the server accepts it)
 const transient=column();Object.assign(transient.physics.heat,{type:'thermal.transient3d',initial_temperature:'300 K',prescribed_temperature:{z0:'300 K'}});
 transient.study={type:'transient',time:{unit:'s',values:[0,0.5,1]}};
 const steady=T.switchStudy(transient,'steady').doc;
 assert.equal(steady.physics.heat.type,'thermal.steady3d');assert.equal(steady.geometry.components.column.features[0].layers[1].material,'physmat:copper_vs_temperature');
 // local materials only: the transient record's model, made steady and then time dependent again (the server accepts both)
 const record=JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures','model3d-transient-run-record.json'),'utf8')).document;
 const back=T.switchStudy(T.switchStudy(record,'steady').doc,'transient').doc;assert.equal(back.physics.heat.type,'thermal.transient3d');
 // the refusal's own fix: the layer given a local material, every switch goes through
 for(const [kind,change] of switches()){
  const doc=column();doc.geometry.components.column.features[0].layers[1].material='substrate';
  assert.doesNotThrow(()=>change(doc),kind);
 }
});

test('d: the page shows a refused switch of Structure, Contact and Explicit dynamics as a notice',()=>{
 const view=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8');
 const caught=view.split('catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();return;}      // a switch the model\'s materials refuse').length-1;
 assert.equal(caught,3);
 assert.match(view,/try\{out=changedPhysics\(doc,what==='structure'\?addStructure\(doc\)/);
 assert.match(view,/try\{out=b\.dataset\.m3Ex==='add'\?addExplicit\(doc,editableRegions\(check\)\):removeExplicit\(doc\);\}/);
 assert.match(view,/try\{out=changedPhysics\(doc,what==='contact'\?addContact\(doc\)/);
});
