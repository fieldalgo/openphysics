// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The phase-change adapter's page module (workspace-physics2d-phase-change.mjs), checks registered before the code
// (2026-12-23): K, its words, a session that an older Studio refuses in its own words, the setters' refusals before the
// document changes, the confirmation's threshold, and PC8 (a record where nothing melts draws no front and says so).
// The records of real runs are checked in test_studio_physics2d_phase_change_page.py.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const STATIC=path.join(__dirname,root);
let P,C,S;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');S=await import(root+'workspace-physics2d-session.mjs');
 C=await import(root+'workspace-physics2d-phase-change.mjs');});
const examples=()=>JSON.parse(fs.readFileSync(path.join(STATIC,'physics2d-phase-change-examples.json'),'utf8'));
const square=()=>examples()[1].document;
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');

// K: a Studio from before this change (the shell without the phase-change adapter) refuses the session in its own words
test('K: a session of phase change is refused by a Studio that does not run the kind, in its own words',()=>{
 assert.ok(!P.typesOf().includes(C.PHASE_CHANGE),'this test runs before the adapter is registered');
 const text=JSON.stringify({format:'openphysics-studio-session',version:1,application:'physics2d',document:square()});
 assert.throws(()=>S.readPhysics2dSession(JSON.parse(text)),
  e=>e.message===P.W.older_session.replace('{kind}',C.PHASE_CHANGE).replace('{kinds}',P.typesOf().join(', ')));
 P.registerAdapter(C.PHASE_CHANGE_ADAPTER);
 const read=S.readPhysics2dSession(JSON.parse(text));
 assert.deepEqual(read.document,square());
 assert.equal(S.writePhysics2dSession(read.document,read.runs),S.writePhysics2dSession(square(),[]));
});

test('K: the English and Korean words have the same keys, the Korean in Hangul',()=>{
 const en=C.STRINGS.en,ko=C.STRINGS.ko;
 assert.deepEqual(Object.keys(ko).sort(),Object.keys(en).sort());
 for(const [k,v] of Object.entries(ko))if(!/^[a-zA-Zρck ()·LT∞,0-9]*$/.test(en[k]))assert.match(v,/[가-힣]/,k);
 assert.equal(C.W,en);
});

test('K: the setters rebuild the shipped square from its geometry, byte for byte',()=>{
 const shipped=square();
 let d=C.newDocument({name:shipped.name,geometry:shipped.geometry,material:'wax',source:shipped.materials.wax.source});
 d=C.setPhase(d,'solid',{thermal_conductivity:'0.24 W/(m K)',volumetric_heat_capacity:'1.8e6 J/(m^3 K)'});
 d=C.setPhase(d,'liquid',{thermal_conductivity:'0.15 W/(m K)',volumetric_heat_capacity:'1.9e6 J/(m^3 K)'});
 d=C.setLatentHeat(d,'1.9e8 J/m^3');d=C.setMelting(d,{mode:'isothermal',melting_temperature:'300 K'});
 d=C.setInitialTemperature(d,'295 K');
 d=C.setSide(d,'left',{condition:'convection',h:'200 W/(m^2 K)',ambient:'350 K'});d=C.setSide(d,'top',{condition:'temperature',value:'295 K'});
 d=C.setSubdivisions(d,20,20);d=C.setStudyTimes(d,'1800 s',100);
 assert.equal(JSON.stringify(d),JSON.stringify(shipped));
});

test('K: every setter refuses in named words before the document changes',()=>{
 const doc=square(),before=JSON.stringify(doc);
 const cases=[
  [()=>C.setPhase(doc,'solid',{thermal_conductivity:'-1 W/(m K)',volumetric_heat_capacity:'1 J/(m^3 K)'}),'The solid thermal conductivity must be above 0.'],
  [()=>C.setPhase(doc,'liquid',{thermal_conductivity:'1 W/(m K)',volumetric_heat_capacity:'0 J/(m^3 K)'}),'The liquid volumetric heat capacity must be above 0.'],
  [()=>C.setPhase(doc,'gas',{}),'A phase is solid or liquid.'],
  [()=>C.setLatentHeat(doc,'-5 J/m^3'),'The volumetric latent heat must not be negative (0 for none).'],
  [()=>C.setMelting(doc,{mode:'mushy',solidus:'301 K',liquidus:'300 K'}),'The solidus temperature must be below the liquidus temperature (for one temperature, melt at one temperature).'],
  [()=>C.setMelting(doc,{mode:'mushy',solidus:'27 degC',liquidus:'300 K'}),'The solidus temperature must be below the liquidus temperature (for one temperature, melt at one temperature).'],
  [()=>C.setSubdivisions(doc,20,0),'The subdivision counts are whole numbers of at least 1.'],
  [()=>C.setStudyTimes(doc,'10 s',0),'The time steps are a whole number from 1 to 20000.'],
  [()=>C.setStudyTimes(doc,'0 s',10),'The end time must be above 0.'],
  [()=>C.setSide(doc,'front',{condition:'insulated'}),'A rectangle has the sides left, right, bottom, top.'],
  [()=>C.setSide(doc,'left',{condition:'convection',h:'-1 W/(m^2 K)',ambient:'300 K'}),'The heat transfer coefficient must not be negative (0 for none).'],
  [()=>C.setInitialTemperature(doc,'-300 degC'),'The initial temperature must be above absolute zero.'],
  [()=>C.setMass(doc,'diagonal'),'The mass is lumped or consistent.'],
 ];
 for(const [fn,words] of cases){assert.throws(fn,e=>e.message===words,words);assert.equal(JSON.stringify(doc),before);}
 const strip=examples()[0].document;
 assert.throws(()=>C.setStudyTimes(strip,'0.25 s',100),/left: its temperature table has 801 values, one per study time; 101 study times would break it/);
 assert.throws(()=>C.setSide(strip,'left',{condition:'temperature',value:'283.15 K'}),e=>e.message===`left: ${C.W.table}.`);
 assert.throws(()=>C.setSide(strip,'left',{condition:'insulated'}),e=>e.message===`left: ${C.W.table}.`);
 // its form applied as shown (the table's words, read only) keeps the document as written
 assert.equal(JSON.stringify(C.setSide(strip,'left',{condition:'temperature',value:'a table of 801 values, one per study time'})),JSON.stringify(strip));
 // the same number of steps keeps the table
 assert.deepEqual(C.setStudyTimes(strip,'0.25 s',800).physics,strip.physics);
});

test('K: the tree shows a table, uneven times and the source as written, and each path names its row',()=>{
 const strip=examples()[0].document,rows=Object.fromEntries(C.treeRows(strip).map(([k,,t])=>[k,t]));
 assert.equal(rows['side.left'],'Temperature a table of 801 values, one per study time');
 assert.match(rows.material,/the two-phase Neumann problem's nondimensional values/);
 const uneven=square();uneven.study.time.values=[0,1,3];
 assert.match(Object.fromEntries(C.treeRows(uneven).map(([k,,t])=>[k,t])).times,/uneven times are edited in the document/);
 assert.equal(C.evenTimes(uneven),null);assert.deepEqual(C.evenTimes(square()),{end:'1800 s',steps:100});
 assert.equal(C.rowOfPath(square(),'physics.pc.convection.left.ambient_temperature'),'side.left');
 const region={...square(),geometry:{version:1,components:{wall:{dimension:'2d',background:{material:'wax'}}}}};
 assert.ok(C.isRegionForm(region));assert.equal(C.rowOfPath(region,'geometry'),'region');
 assert.equal(C.treeRows(region).at(-1)[2],C.W.region_form);
});

test('S9: the adapter asks above two minutes and shows the estimate as a range',()=>{
 assert.equal(C.PHASE_CHANGE_ADAPTER.confirmAboveSeconds,120);
 assert.deepEqual(C.checkLines({ok:true,estimated_triangles:800,estimated_seconds:1.6,estimated_seconds_low:0.16}),
  ['Estimated solve time: 0.16 to 1.6 s (an estimate from runs with one thread on one machine; the Newton iterations per step vary with the front).']);
 assert.deepEqual(C.checkLines({ok:false}),[]);
});

// PC8: a 2 × 2-cell record whose liquid fraction is 0 everywhere at one instant and has a front at the other
function record(fractions){
 const xy=[0,0,0.5,0,1,0,0,0.5,0.5,0.5,1,0.5,0,1,0.5,1,1,1],tri=[];
 for(const [a,b,c,d] of [[0,1,4,3],[1,2,5,4],[3,4,7,6],[4,5,8,7]])tri.push(a,b,c,a,c,d);
 const v=k=>b64(Float32Array,fractions[k]);
 return {result:P.RECORD,run:'p2d-test',adapter:C.ID,kind:C.PHASE_CHANGE,document:square(),
  mesh:{nodes:b64(Float64Array,xy),node_count:9,triangles:b64(Uint32Array,tri),triangle_count:8,boundary:{}},
  fields:[{name:'temperature',title:'T',unit:'K',where:'nodes',values:v(1)},{name:'liquid_fraction',title:'f',unit:'',where:'nodes',values:v(1),scale:1}],
  default_field:'temperature',isolines:[{field:'liquid_fraction',value:0.5,title:'melt front'}],values:[],
  time:{values:[0,1],unit:'s'},steps:{fields:{liquid_fraction:[v(0),v(1)],temperature:[v(0),v(1)]}}};
}
test('PC8: a document where nothing melts draws no front and says so; one with a front draws it',()=>{
 const r=P.checkRecord(record([new Array(9).fill(0),[1,0.5,0,1,0.5,0,1,0.5,0]]));
 const none=P.atInstant(r,0),[spec]=P.isolinesOf(none);
 assert.deepEqual(P.isolineSegments(none,spec.field,spec.value).segments,[]);
 assert.equal(P.isolineText(none,spec),'No melt front here: f is below 0.5 everywhere.');
 const front=P.atInstant(r,1),s=P.isolineSegments(front,spec.field,spec.value);
 // the nodes at exactly 0.5 count as liquid: the front lies on the edges from x = 0.5 to x = 1
 assert.ok(s.segments.length>0);
 for(const seg of s.segments)for(const p of seg)assert.ok(p[0]>=0.5&&p[0]<=1,`${p}`);
 assert.equal(P.isolineText(front,spec),'melt front: f = 0.5 (the white and black line)');
});
