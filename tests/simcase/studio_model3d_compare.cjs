// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D Compare (C3): two runs of the same 3D model side by side. Pure helpers: the values
// table with B − A, the inputs that differ, whether the two runs share a mesh, and the surface ΔT.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let C;
test.before(async()=>{C=await import(STATIC+'workspace-model3d-compare.mjs');});
const card1=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const card2=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-via-slab-3d.json'),'utf8'));
const values=(o={})=>({run:'h3d-a',component:'stack3d',document_sha256:'x',
 heat_rate_by_selection:{z0:{value:-1.25,unit:'W'},z1:{value:1.0,unit:'W'}},heat_rate_rule:'boundary-flux',
 total_source:{value:0.25,unit:'W'},balance_residual:{value:1e-12,unit:'W'},relative_balance_residual:{value:4e-13,unit:''},
 temperature_min:{value:300,unit:'K',node:3,position_m:[0,0,0],region:'Si'},
 temperature_max:{value:336.05,unit:'K',node:7,position_m:[3.85e-5,1.63e-4,5.1e-4],region:'SiO2'},
 mesh:{key:'k1',nodes:1551,tetrahedra:6774,route:'extrude',reused:false},...o});
const rec=(doc,v)=>({run:v.run,document:doc,values:v,surface:{unit:'um'}});

test('C3-1: values side by side with B − A, from the two records',()=>{
 const a=rec(card1(),values()),b=rec(card1(),values({run:'h3d-b',
  temperature_max:{...values().temperature_max,value:340.55},heat_rate_by_selection:{z0:{value:-1.5,unit:'W'},z1:{value:1.25,unit:'W'}},
  mesh:{key:'k2',nodes:1600,tetrahedra:7000,route:'extrude',reused:false}}));
 const rows=C.compareRows(a,b,'um');
 const by=Object.fromEntries(rows.map(r=>[r[0],r.slice(1)]));
 assert.deepEqual(rows.map(r=>r[0]),['Temperature, max (whole model)','Temperature, min (whole model)','Heat rate through z0','Heat rate through z1',
  'Total heat source','Energy balance residual','Mesh nodes','Mesh tetrahedra','Mesh route','Mesh element size']);
 assert.deepEqual(by['Temperature, max (whole model)'],['336.05 K in SiO2 at (38.5, 163, 510) µm','340.55 K in SiO2 at (38.5, 163, 510) µm','+4.5 K']);
 assert.deepEqual(by['Temperature, min (whole model)'][2],'0 K');
 assert.deepEqual(by['Heat rate through z0'],['-1.25 W','-1.5 W','−0.25 W']);
 assert.deepEqual(by['Heat rate through z1'][2],'+0.25 W');
 assert.deepEqual(by['Mesh nodes'],['1,551','1,600','+49']);
 assert.deepEqual(by['Mesh tetrahedra'],['6,774','7,000','+226']);
 assert.deepEqual(by['Mesh route'],['extrude','extrude','']);
 assert.deepEqual(by['Mesh element size'],['40 µm','40 µm','']);
 // Δ is B − A computed directly
 assert.equal(C.delta(340.55,336.05),340.55-336.05);
 // a selection only one run has: the other cell is "—" and Δ is empty
 const c=rec(card1(),values({heat_rate_by_selection:{z0:{value:-1.25,unit:'W'}}}));
 assert.deepEqual(Object.fromEntries(C.compareRows(c,a,'um').map(r=>[r[0],r.slice(1)]))['Heat rate through z1'],['—','1 W','']);
});

test('C3-2: the inputs that differ, in the tree\'s words; none: an empty list',()=>{
 const a=card1();
 const t=card1();t.geometry.parameters.t_ox.value='5 um';
 assert.deepEqual(C.inputChanges(a,t),['Parameter t_ox: 10 µm → 5 µm']);
 const z=card1();z.physics.heat.prescribed_temperature.z1='330 K';
 assert.deepEqual(C.inputChanges(a,z),['Fixed temperature z1: none → 330 K']);
 const m=card1();m.mesh.element_size='30 um';
 assert.deepEqual(C.inputChanges(a,m),['Mesh element size: 40 µm → 30 µm']);
 assert.deepEqual(C.inputChanges(a,card1()),[]);
 // a feature's field, a material's property and a removed fixed temperature
 const f=card1();f.geometry.components.stack3d.features[1].xmax=120;f.materials.Cu.thermal_conductivity='390 W/(m K)';delete f.physics.heat.prescribed_temperature.z0;
 const before=a.geometry.components.stack3d.features[1].xmax;
 assert.deepEqual(C.inputChanges(a,f),[`via xmax: ${before} → 120`,'Cu thermal conductivity: 400 W/(m K) → 390 W/(m K)','Fixed temperature z0: 300 K → none']);
});

test('C3-3: the same mesh: equal mesh digests, or for a run kept without one an equal key; a boundary change keeps it',()=>{
 const v=values();
 assert.equal(C.sameMesh(v,values({run:'h3d-b'})),true,'a boundary-only change: same key, same counts');
 assert.equal(C.sameMesh(v,values({mesh:{...v.mesh,key:'k2'}})),false,'a t_ox or element-size change: another digest');
 assert.equal(C.sameMesh(v,values({mesh:{...v.mesh,nodes:1552}})),false);
 assert.equal(C.sameMesh(v,values({mesh:{...v.mesh,tetrahedra:6775}})),false);
 const a=rec(card1(),v),b=rec(card1(),values({mesh:{key:'k2',nodes:1600,tetrahedra:7000,route:'extrude'}}));
 b.document.mesh.element_size='30 um';
 assert.equal(C.meshNotice(a,a),null);
 assert.equal(C.meshNotice(a,b),'The runs have different meshes (A: 1,551 nodes, size 40 µm; B: 1,600 nodes, size 30 µm). Values are compared; the surface temperature is not compared point by point.');
 // Q11r-2: with mesh digests, a selection added (another key) is the same mesh; equal counts with other digests are not
 const withDigest=(key,digest)=>values({mesh:{...v.mesh,key,digest}});
 assert.equal(C.sameMesh(withDigest('k1','d1'),withDigest('k2','d1')),true,'another key, the same mesh: ΔT is drawn');
 assert.equal(C.sameMesh(withDigest('k1','d1'),withDigest('k1','d2')),false);
 assert.equal(C.meshNotice(rec(card1(),withDigest('k1','d1')),rec(card1(),withDigest('k2','d1'))),null);
 assert.ok(C.meshNotice(rec(card1(),withDigest('k1','d1')),rec(card1(),withDigest('k1','d2'))).startsWith('The runs have different meshes'));
 // unknown (a run kept without a digest, another key, equal counts): no ΔT and no claim of a difference
 const old=rec(card1(),values({mesh:{...v.mesh,key:'k1'}})),now=rec(card1(),withDigest('k2','d1'));
 assert.equal(C.meshNotice(old,now),null);
 assert.equal(C.MESH_UNKNOWN_TEXT,'The older run has no mesh digest, so Studio cannot tell whether the two meshes are the same; Recompute it to settle this.');
 assert.deepEqual(C.surfaceComparison(old,now,()=>Float32Array.from([1])),{notice:null,d:null,why:C.MESH_UNKNOWN_TEXT});
});

test('C3-4: the surface ΔT on a shared mesh, its range and largest magnitude; its legend',()=>{
 const ta=Float32Array.from([300,310,320]),tb=Float32Array.from([301,309,325]);
 const d=C.surfaceDelta(ta,tb);
 assert.deepEqual([...d.delta],[1,-1,5]);
 assert.deepEqual([d.min,d.max,d.maxAbs],[-1,5,5]);
 assert.equal(C.deltaLegend(d),'ΔT (B − A): −1–5 K · largest |ΔT| 5 K');
 assert.equal(C.surfaceDelta(ta,Float32Array.from([1,2])),null,'different lengths: not compared');
 // the encoded map round-trips (the result view decodes base64 float32)
 const text=C.encodeF32(Float32Array.from([1.5,-2]));
 assert.deepEqual([...new Float32Array(Uint8Array.from(Buffer.from(text,'base64')).buffer)],[1.5,-2]);
});

test('C3-6: the pickers default to the two newest runs; fewer than two runs says so',()=>{
 assert.deepEqual(C.defaultPair(5),[3,4]);
 assert.deepEqual(C.defaultPair(2),[0,1]);
 assert.equal(C.defaultPair(1),null);
 assert.equal(C.NEEDS_TWO,'Compare needs two runs of this 3D model.');
 assert.equal(C.inputsText([]),'Same inputs.');
});

test('V6: one line under B − A reads the heat-rate sign, with an example when the pair makes one apt',()=>{
 const v=q=>({heat_rate_by_selection:Object.fromEntries(Object.entries(q).map(([k,x])=>[k,{value:x,unit:'W'}]))});
 const head='Heat rates keep the run table\'s sign: positive into the model, negative out of it. B − A is run B minus run A';
 assert.equal(C.heatRateNote(v({z0:-1.25}),v({z0:-1.5})),`${head}, so −0.25 W through z0 means more heat leaves through z0 in run B.`);
 assert.equal(C.heatRateNote(v({z0:-1.5}),v({z0:-1.25})),`${head}, so +0.25 W through z0 means less heat leaves through z0 in run B.`);
 assert.equal(C.heatRateNote(v({z1:1}),v({z1:1.25})),`${head}, so +0.25 W through z1 means more heat enters through z1 in run B.`);
 assert.equal(C.heatRateNote(v({z0:-1}),v({z0:1})),`${head}.`,'a sign change: no example');
 assert.equal(C.heatRateNote(v({z0:-1}),v({z0:-1})),`${head}.`,'no change: no example');
 assert.equal(C.heatRateNote(v({}),v({})),null,'no heat rates: no line');
});

test('Symmetric ΔT: the colour range is [−m, +m] with m the largest |ΔT|, so ΔT = 0 is the neutral middle',async()=>{
 const M=await import(STATIC+'workspace-model3d.mjs'),MIDDLE=[0.865,0.865,0.865];
 assert.deepEqual(C.deltaRange({min:-1,max:5}),[-5,5]);
 assert.deepEqual(C.deltaRange({min:10,max:10}),[-10,10]);
 assert.deepEqual(C.deltaRange({min:0,max:0}),[0,0]);
 for(const d of [{min:-1,max:5},{min:10,max:10},{min:0,max:0}])assert.deepEqual(M.deltaColor(0,...C.deltaRange(d)),MIDDLE,JSON.stringify(d));
});

// ---- rows are matched and named by the key; a selection key defined differently in B says so ----
const withFixed=(order,entry)=>{const d=card1();const c=d.geometry.components.stack3d;
 c.selections={...(c.selections||{}),fixed_temperature_2:{boundary:{any:entry}}};
 d.physics.heat.prescribed_temperature=Object.fromEntries(order.map(k=>[k,'300 K']));return d;};
test('Compare: the same key at another position in run B is one row, named by the key',()=>{
 const v=values({heat_rate_by_selection:{z0:{value:-1.25,unit:'W'},fixed_temperature_2:{value:1.0,unit:'W'}}});
 const a=rec(withFixed(['z0','fixed_temperature_2'],['z1','stack.top.domain.x1']),v);
 const b=rec(withFixed(['fixed_temperature_2'],['z1','stack.top.domain.x1']),values({run:'h3d-b',heat_rate_by_selection:{fixed_temperature_2:{value:1.5,unit:'W'},z0:{value:-1.5,unit:'W'}}}));
 const rows=C.compareRows(a,b,'um').filter(r=>r[0].startsWith('Heat rate through'));
 assert.deepEqual(rows.map(r=>r[0]),['Heat rate through z0','Heat rate through fixed_temperature_2'],'one row per key, labelled by the key');
 assert.deepEqual(rows[1].slice(1),['1 W','1.5 W','+0.5 W']);
 assert.deepEqual(C.keyNotes(a,b),{},'the same entry in both runs: no note');
});
test('Compare: a selection key whose entry differs between A and B gets the note; a tag key never does',()=>{
 const v=values({heat_rate_by_selection:{z0:{value:-1.25,unit:'W'},fixed_temperature_2:{value:1.0,unit:'W'}}});
 const a=rec(withFixed(['z0','fixed_temperature_2'],['z1','stack.top.domain.x1']),v);
 const b=rec(withFixed(['z0','fixed_temperature_2'],['z0','stack.sub.domain.x0']),{...v,run:'h3d-b'});
 assert.deepEqual(C.keyNotes(a,b),{'Heat rate through fixed_temperature_2':'fixed_temperature_2 is defined differently in run B (see Inputs that differ)'});
 // the row itself keeps A, B and B − A
 assert.deepEqual(C.compareRows(a,b,'um').find(r=>r[0]==='Heat rate through fixed_temperature_2').slice(1),['1 W','1 W','0 W']);
 // z0 is a tag: a geometry change is already in the inputs list, so no note
 const g=card1();g.geometry.parameters.t_ox.value=5;
 assert.deepEqual(C.keyNotes(rec(card1(),values()),rec(g,values({run:'h3d-b'}))),{});
});

// ---- the "defined differently" note compares definitions: a name that is a selection of the record's own document
// stands for its definition, entry order does not count, and a one-entry list is its entry ----
test('Compare\'s key note compares normalised definitions',()=>{
 const v=values({heat_rate_by_selection:{fixed_temperature_2:{value:1.0,unit:'W'}}});
 const run=(sels,id='h3d-a')=>{const d=card1(),c=d.geometry.components.stack3d;c.selections={...(c.selections||{}),...sels};
  d.physics.heat.prescribed_temperature={fixed_temperature_2:'300 K'};return rec(d,{...v,run:id});};
 const note={'Heat rate through fixed_temperature_2':'fixed_temperature_2 is defined differently in run B (see Inputs that differ)'};
 const ft=b=>({fixed_temperature_2:{boundary:b}});
 // entry order
 assert.deepEqual(C.keyNotes(run(ft({any:['z1','stack.top.domain.x1']})),run(ft({any:['stack.top.domain.x1','z1']}),'h3d-b')),{});
 // a name that is a selection of the record's own document is expanded
 assert.deepEqual(C.keyNotes(run({...ft({any:['lid','z1']}),lid:{boundary:'stack.top.domain.x1'}}),run(ft({any:['z1','stack.top.domain.x1']}),'h3d-b')),{});
 // a plain name is the one-entry list
 assert.deepEqual(C.keyNotes(run(ft('stack.top.domain.x1')),run(ft({any:['stack.top.domain.x1']}),'h3d-b')),{});
 // another selector is compared by its definition (names in it expanded the same way)
 assert.deepEqual(C.keyNotes(run({...ft({of:'top'}),top:{region:{material:'Cu'}}}),run(ft({of:{material:'Cu'}}),'h3d-b')),{});
 assert.deepEqual(C.keyNotes(run(ft({of:{material:'Cu'}})),run(ft({of:{material:'Si'}}),'h3d-b')),note);
 // a real difference still gets the note; a name that is not a selection stays a name
 assert.deepEqual(C.keyNotes(run(ft({any:['z1','stack.top.domain.x1']})),run(ft({any:['z1','stack.sub.domain.x0']}),'h3d-b')),note);
 assert.deepEqual(C.keyNotes(run({...ft({any:['lid']}),lid:{boundary:'z1'}}),run({...ft({any:['lid']}),lid:{boundary:'z0'}},'h3d-b')),note,
  'the same name standing for other faces');
});

test('A difference within rounding (|B − A| ≤ 1e-12 × max(|A|, |B|)) is shown as 0 in the row\'s unit; larger ones keep their sign',()=>{
 // the measured pair: card 1, face 5 (z1) at 330 K, t_ox 10 µm (A) and 5 µm (B); both sources are 4 W
 const A=3.9999999999999982,B=3.9999999999999973;
 assert.equal(B-A,-8.881784197001252e-16,'the per-mesh sums differ by one ulp');
 const by=(va,vb)=>Object.fromEntries(C.compareRows(rec(card1(),values(va)),rec(card1(),values(vb)),'um').map(r=>[r[0],r.slice(1)]));
 const src=v=>({total_source:{value:v,unit:'W'}});
 assert.deepEqual(by(src(A),src(B))['Total heat source'],['4 W','4 W','0 W']);
 assert.equal(by(src(4),src(4*(1+1e-9)))['Total heat source'][2],'+4e-9 W','1e-9 relative is a change');
 assert.equal(by(src(0),src(0))['Total heat source'][2],'0 W','both 0: an exact 0');
 const tmax=v=>({temperature_max:{...values().temperature_max,value:v}});
 assert.equal(by(tmax(300),tmax(300+1e-13))['Temperature, max (whole model)'][2],'0 K');
 const rate=v=>({heat_rate_by_selection:{z0:{value:v,unit:'W'},z1:{value:1.0,unit:'W'}}});
 assert.equal(by(rate(-4),rate(-4+8.9e-16))['Heat rate through z0'][2],'0 W');
 // rows the rule does not touch: the residual keeps its digits (no B − A cell); counts are exact
 const res=by({balance_residual:{value:1e-12,unit:'W'}},{balance_residual:{value:2e-12,unit:'W'}})['Energy balance residual'];
 assert.equal(res[2],'');assert.notEqual(res[0],res[1]);
 assert.equal(C.shownDelta(B,A),0);assert.equal(C.shownDelta(4.5,4),0.5);assert.equal(C.delta(B,A),B-A,'delta() is unchanged');
});
