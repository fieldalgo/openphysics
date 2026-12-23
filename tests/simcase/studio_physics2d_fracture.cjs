// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Phase-field fracture on the 2D physics page, the adapter's page part (workspace-physics2d-fracture.mjs), registered
// before the code (K): the setters write the shipped plate from its geometry, cracks, factors and controls byte for
// byte; each setter and its removal give the document back; the setters refuse in named words before the document
// changes; an uneven factor list and the initial cracks are kept through Save and Open; equal English and Korean keys;
// a session written, read and written again is the same, and a Studio without the adapter refuses the kind.
// FR1-FR7 (the route, the record, the curve) are in test_studio_physics2d_fracture.py.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const {spawnSync}=require('node:child_process');
const {pathToFileURL}=require('node:url');
const root='../../packages/simcase/src/simcase/studio/static/';
const STATIC=path.join(__dirname,root);
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'../../examples/simcase',name+'.json'),'utf8'));
const clone=x=>JSON.parse(JSON.stringify(x));
let A,P,S;
test.before(async()=>{
 await import(root+'workspace-physics2d-view.mjs');                    // registers the adapters, as the app does
 A=await import(root+'workspace-physics2d-fracture.mjs');P=await import(root+'workspace-physics2d.mjs');
 S=await import(root+'workspace-physics2d-session.mjs');
});

/** The shipped plate with only what the page does not edit: its geometry, initial cracks, load factors (uneven:
 * 0.4, 0.8, 1.6) and mesh controls. */
function skeleton(){
 const d=clone(load('phase_field_edge_crack'));
 delete d.materials;
 const e=d.physics.crack;d.physics.crack={type:e.type,initial_cracks:e.initial_cracks,load_factors:e.load_factors};
 d.mesh={controls:d.mesh.controls};
 return d;
}
function write(d){
 d=A.setMaterial(d,'steel',{youngs_modulus:'210 GPa',poisson_ratio:'0.3',critical_energy_release_rate:'2.7 kJ/m^2'});
 d=A.setPlane(d,'strain');d=A.setCrackDensity(d,'AT2');d=A.setSplit(d,'volumetric-deviatoric');d=A.setLengthScale(d,'0.06 mm');
 d=A.setBoundary(d,'bottom',{condition:'displacement',x:'0 mm',y:'0 mm'});
 d=A.setBoundary(d,'top',{condition:'displacement',x:'',y:'5 um'});
 return A.setElementSize(d,'0.1 mm');
}

test('K: the setters write the shipped plate from its geometry, cracks, factors and controls, byte for byte',()=>{
 const shipped=load('phase_field_edge_crack');
 assert.equal(JSON.stringify(write(skeleton())),JSON.stringify(shipped));
 // the shipped examples of the page: the plate as shipped, and below cracking (its first two factors)
 const examples=JSON.parse(fs.readFileSync(path.join(STATIC,'physics2d-fracture-examples.json'),'utf8'));
 assert.deepEqual(examples.map(x=>x.name),['phase_field_edge_crack_below_cracking','phase_field_edge_crack']);
 assert.equal(JSON.stringify(examples[1].document),JSON.stringify(shipped));
 const below=clone(shipped);below.name=examples[0].document.name;below.physics.crack.load_factors={values:[0.4,0.8]};
 assert.equal(JSON.stringify(examples[0].document),JSON.stringify(below));
});

test('K: each setter and its removal give the document back',()=>{
 const d=load('phase_field_edge_crack'),text=JSON.stringify(d),same=x=>assert.equal(JSON.stringify(x),text);
 // the optional keys: set, then blank (the engine's default)
 const settings={staggered_iteration_limit:'300',damage_tolerance:'1e-3',energy_tolerance:'1e-9',residual_stiffness:'0'};
 const set=A.setSolver(d,settings);
 assert.deepEqual(['staggered_iteration_limit','damage_tolerance','energy_tolerance','residual_stiffness'].map(k=>set.physics.crack[k]),[300,1e-3,1e-9,0]);
 same(A.setSolver(set,Object.fromEntries(Object.keys(settings).map(k=>[k,'']))));
 // a boundary: a traction on a free side, then free again; top free, then its displacement again
 same(A.setBoundary(A.setBoundary(d,'right',{condition:'traction',x:'',y:'1 MPa'}),'right',{condition:'free'}));
 const freed=A.setBoundary(d,'top',{condition:'free'});
 assert.deepEqual(Object.keys(freed.physics.crack.prescribed_displacement),['bottom']);
 same(A.setBoundary(freed,'top',{condition:'displacement',y:'5 um'}));
 // the values, changed and set back
 same(A.setPlane(A.setPlane(d,'stress'),'strain'));
 same(A.setCrackDensity(A.setCrackDensity(d,'AT1'),'AT2'));
 same(A.setSplit(A.setSplit(d,'none'),'volumetric-deviatoric'));
 same(A.setLengthScale(A.setLengthScale(d,'0.1 mm'),'0.06 mm'));
 same(A.setElementSize(A.setElementSize(d,'0.2 mm'),'0.1 mm'));
 same(A.setMaterial(A.setMaterial(d,'steel',{youngs_modulus:'70 GPa',poisson_ratio:'0.33',critical_energy_release_rate:'8 kN/m'}),
  'steel',{youngs_modulus:'210 GPa',poisson_ratio:'0.3',critical_energy_release_rate:'2.7 kJ/m^2'}));
 // a ramp, and the ramp the factors were: a uniform list reads as its ramp and is written back as it was
 const ramp=A.setRamp(d,'1.2','3');
 assert.deepEqual(ramp.physics.crack.load_factors,{values:[0.4,0.8,1.2]});
 assert.deepEqual(A.rampOf(ramp),{end:1.2,count:3});
 assert.equal(JSON.stringify(A.setRamp(ramp,'1.2','3')),JSON.stringify(ramp));
 const list=clone(d);list.physics.crack.load_factors=[0.25,0.5,0.75,1];
 assert.deepEqual(A.rampOf(list),{end:1,count:4});
 assert.equal(JSON.stringify(A.setRamp(list,'1','4')),JSON.stringify(list));
});

test('K: the setters refuse in named words before the document changes',()=>{
 const d=load('phase_field_edge_crack'),before=JSON.stringify(d);
 const mat=(over)=>()=>A.setMaterial(d,'steel',{youngs_modulus:'210 GPa',poisson_ratio:'0.3',critical_energy_release_rate:'2.7 kJ/m^2',...over});
 assert.throws(mat({critical_energy_release_rate:'0 kJ/m^2'}),/The critical energy release rate Gc must be above 0\./);
 assert.throws(mat({critical_energy_release_rate:'-1 N/m'}),/The critical energy release rate Gc must be above 0\./);
 assert.throws(mat({critical_energy_release_rate:'2.7 J/m2'}),/J\/m2 is not a unit of the critical energy release rate Gc \(kJ\/m\^2, N\/m, kN\/m\)\./);
 for(const nu of ['0.5','-1','0.7'])assert.throws(mat({poisson_ratio:nu}),/Poisson's ratio is above -1 and below 0\.5\./);
 assert.throws(mat({poisson_ratio:'a'}),/Enter Poisson's ratio as a number\./);
 assert.throws(mat({youngs_modulus:'0 GPa'}),/Young's modulus must be above 0\./);
 assert.throws(()=>A.setLengthScale(d,'0 mm'),/The length scale must be above 0\./);
 assert.throws(()=>A.setLengthScale(d,'-0.06 mm'),/The length scale must be above 0\./);
 assert.throws(()=>A.setLengthScale(d,'0.06'),/Give the length scale a unit \(mm, m, um, cm\)\./);
 for(const n of ['0','501','2.5',''])assert.throws(()=>A.setRamp(d,'1.6',n),/The load steps are a whole number from 1 to 500\./);
 assert.throws(()=>A.setRamp(d,'0','3'),/The end load factor is not 0/);
 for(const n of ['0','-3','2.5'])assert.throws(()=>A.setSolver(d,{staggered_iteration_limit:n}),/The staggered iteration limit is a whole number of at least 1\./);
 assert.throws(()=>A.setSolver(d,{damage_tolerance:'0'}),/Damage tolerance must be above 0\./);
 assert.throws(()=>A.setSolver(d,{residual_stiffness:'0.1'}),/The residual stiffness is from 0 to 0\.01\./);
 assert.throws(()=>A.setBoundary(d,'top',{condition:'displacement',x:'',y:''}),/A prescribed displacement holds x, y or both/);
 assert.throws(()=>A.setBoundary(d,'top',{condition:'support'}),/A boundary has a prescribed displacement, a traction or neither/);
 assert.throws(()=>A.setPlane(d,'axisymmetric'),/The plane is strain or stress\./);
 assert.throws(()=>A.setCrackDensity(d,'AT3'),/The crack density is AT1 or AT2\./);
 assert.throws(()=>A.setSplit(d,'amor'),/The energy split is none, volumetric-deviatoric or spectral\./);
 assert.throws(()=>A.setMaterial(d,'glass',{}),/The body's material is steel, not glass\./);
 assert.equal(JSON.stringify(d),before);
});

test('K: an uneven factor list and the initial cracks are kept through the setters, Save and Open',()=>{
 let d=load('phase_field_edge_crack');
 d.physics.crack.load_factors={values:[0.4,0.8,1.6,0.8,1.8]};                       // unloading, then reloading
 const cracks=JSON.stringify(d.physics.crack.initial_cracks),factors=JSON.stringify(d.physics.crack.load_factors);
 assert.equal(A.rampOf(d),null);
 assert.equal(JSON.stringify(A.setRamp(d,'','')),JSON.stringify(d));   // the ramp form, shown empty, applied alone: kept
 assert.throws(()=>A.setRamp(d,'2',''),/The load steps are a whole number/);
 const rows=Object.fromEntries(A.treeRows(d).map(([k,,text])=>[k,text]));
 assert.match(rows.load_factors,/0\.4, 0\.8, 1\.6, 0\.8, 1\.8 \(5 factors, not a uniform ramp: edited in the document\)/);
 assert.match(rows.initial_cracks,/1 segment\(s\): \(0 mm, 0 mm\)–\(0\.3 mm, 0 mm\)/);
 assert.match(rows.mesh,/0\.1 mm; 1 mesh control\(s\), edited in the document/);
 d=A.setLengthScale(A.setMaterial(d,'steel',{youngs_modulus:'200 GPa',poisson_ratio:'0.3',critical_energy_release_rate:'2.7 kJ/m^2'}),'0.05 mm');
 const back=S.readPhysics2dSession(JSON.parse(S.writePhysics2dSession(d,[]))).document;
 assert.equal(JSON.stringify(back.physics.crack.initial_cracks),cracks);
 assert.equal(JSON.stringify(back.physics.crack.load_factors),factors);
 assert.deepEqual(back,d);
});

test('K: the English and Korean tables have the same keys, the Korean in Hangul',()=>{
 const en=A.STRINGS.en,ko=A.STRINGS.ko;
 assert.deepEqual(Object.keys(ko).sort(),Object.keys(en).sort());
 for(const [k,v] of Object.entries(ko)){
  const placeholders=s=>(s.match(/\{\w+\}/g)||[]).sort();
  assert.deepEqual(placeholders(v),placeholders(en[k]),k);
  assert.match(v,/[\uac00-\ud7a3]/,k);
 }
});

/** A small record of the kind (two triangles, a load path of two steps), as the adapter writes it. */
function record(doc){
 const b64=(a,T)=>Buffer.from(new T(a).buffer).toString('base64');
 const f4=a=>b64(a,Float32Array);
 const nodes=[0,0,1,0,1,1,0,1],tris=[0,1,2,0,2,3];
 return {result:P.RECORD,run:'p2d-000000000001',adapter:'fracture2d',kind:A.FRACTURE,document:doc,document_sha256:'0'.repeat(64),seconds:1,
  mesh:{nodes:b64(nodes,Float64Array),node_count:4,triangles:b64(tris,Uint32Array),triangle_count:2,boundary:{bottom:b64([0,1],Uint32Array),top:b64([2,3],Uint32Array)},coordinates:['x','y'],axisymmetric:false},
  fields:[{name:'damage',title:'d',unit:'1',where:'nodes',values:f4([0,0.2,0.1,1]),scale:1},
   {name:'displacement',title:'|u|',unit:'m',where:'nodes',of_vector:'magnitude',values:f4([0,0,4e-6,4e-6]),scale:4e-6},
   {name:'initial_damage',title:'d₀',unit:'1',where:'nodes',values:f4([0,0,0,1]),scale:1}],
  default_field:'damage',vector:{name:'displacement',title:'u',unit:'m',interpolation:'p1',components:['x','y'],values:f4([0,0,0,0,0,4e-6,0,4e-6])},
  values:[['Load factor',0.8,null]],boundary:{columns:[{key:'reaction_y',title:'reaction force y per depth',unit:'N/m'}],rows:[{name:'top',reaction_y:2}],depth:null},
  balance:null,warnings:[],path:{points:[{index:1,load_factor:0.4},{index:2,load_factor:0.8}]},
  steps:{fields:{damage:[f4([0,0.1,0.05,1]),f4([0,0.2,0.1,1])]},vector:[f4([0,0,0,0,0,2e-6,0,2e-6]),f4([0,0,0,0,0,4e-6,0,4e-6])],
   boundary_rows:[[{name:'top',reaction_y:1}],[{name:'top',reaction_y:2}]],values:[[['Load factor',0.4,null]],[['Load factor',0.8,null]]]},
  history:{title:'Load–displacement',unit:'N/m',x:{values:[2e-6,4e-6],unit:'m',title:'top u_y',at:[2e-6,4e-6]},series:[{name:'top reaction y',values:[1,2]}]},
  complete:true};
}

test('K: a session written, read and written again is the same; a Studio without the adapter refuses the kind',()=>{
 const d=load('phase_field_edge_crack'),rec=record(d);
 P.checkRecord(rec);
 const text=S.writePhysics2dSession(d,[rec]),read=S.readPhysics2dSession(JSON.parse(text));
 assert.equal(S.writePhysics2dSession(read.document,read.runs),text);
 // an older Studio: the shell and its other adapters, not this one
 const script=`const P=await import(${JSON.stringify(pathToFileURL(path.join(STATIC,'workspace-physics2d.mjs')).href)});
const F=await import(${JSON.stringify(pathToFileURL(path.join(STATIC,'workspace-physics2d-flow.mjs')).href)});
P.registerAdapter(F.FLOW_ADAPTER);
const S=await import(${JSON.stringify(pathToFileURL(path.join(STATIC,'workspace-physics2d-session.mjs')).href)});
try{S.readPhysics2dSession(JSON.parse(process.argv[1]));console.log('read');}catch(e){console.log(e.message);}`;
 const out=spawnSync(process.execPath,['--input-type=module','-e',script,text],{encoding:'utf8'});
 assert.equal(out.status,0,out.stderr);
 assert.match(out.stdout,/This 2D physics session holds a mechanics\.phase_field_fracture2d record, which this Studio does not run; it runs flow\.stokes2d/);
});

test('the tree, its rows and the warnings\' rows; the check\'s estimate in words; Run asks above 120 s',()=>{
 const d=load('phase_field_edge_crack');
 const rows=A.treeRows(d).map(([k])=>k);
 assert.deepEqual(rows,['type','material.steel','plane','crack_density','split','length_scale','boundaries.bottom','boundaries.top',
  'boundaries.left','boundaries.right','initial_cracks','load_factors','solver','mesh']);
 const paths=['materials.steel.critical_energy_release_rate','physics.crack.split','physics.crack.length_scale','physics.crack.prescribed_displacement.top.y',
  'physics.crack.traction.right','physics.crack.initial_cracks[0].to','physics.crack.load_factors','physics.crack.staggered_iteration_limit','mesh',
  'physics.crack.supports','physics.crack.prescribed_displacement','geometry.components.plate'];
 assert.deepEqual(paths.map(p=>A.rowOfPath(d,p)),['material.steel','split','length_scale','boundaries.top','boundaries.right','initial_cracks',
  'load_factors','solver','mesh','type','boundaries.bottom','type']);
 const marked=A.treeRows(d,{path:'physics.crack.split'}).find(([k])=>k==='split')[2];
 assert.match(marked,/⚠$/);
 const stress=clone(d);stress.physics.crack.plane='stress';
 assert.match(A.treeRows(stress).find(([k])=>k==='split')[2],/plane stress takes the split none only/);
 assert.deepEqual(A.checkLines({ok:true,estimated_triangles:800,estimated_lower_bound:true,estimated_seconds_low:0.32,estimated_seconds:2.56}),
  ['Estimated 0.32 to 2.6 s with one thread (from runs on one machine; the iterations grow sharply at a critical load)',
   'The triangle estimate is a lower bound: mesh.controls refine beyond the element size.','The peak load depends on the length scale ℓ.']);
 assert.deepEqual(A.checkLines({ok:false}),[]);
 assert.equal(A.FRACTURE_ADAPTER.confirmAboveSeconds,120);
 assert.ok(P.typesOf().includes(A.FRACTURE));
 // the stop's words, EN and KO, with the record's note
 assert.equal(A.STRINGS.en.stopped_at.replace('{f}','0.8').replace('{of}','1.6'),'stopped at load factor 0.8 of 1.6');
 assert.equal(A.STRINGS.ko.stopped_at.replace('{f}','0.8').replace('{of}','1.6'),'하중 계수 1.6 중 0.8에서 멈춤');
});
