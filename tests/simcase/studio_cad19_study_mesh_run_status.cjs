// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v15.md sections 5 and 10: a study's run is of the meshes its parts resolve to, the study's own mesh
// fields where given, else the run's settings. Results compares a study run part by part with what the current
// document and the settings shown resolve to, so a study with its own mesh reads as current whatever the Volume mesh
// form shows, and any change that would mesh it differently (the study's mesh, a value it falls back to, sized faces
// and bodies, another mesh of the run) still says "mesh". A run whose parts cannot be told is compared as before.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'workspace-cad-materials.mjs');});
const clone=x=>structuredClone(x);
const face=s=>`body3/extrude2/sketch1/${s}`;
const base={format:'openphysics-cad',version:16,name:'Bar',unit:'mm',next_id:40,files:[],workplanes:[],commands:[],
 materials:[{id:'mat4',name:'Steel',thermal_conductivity:50,young_modulus:2e11,poisson_ratio:0.3,thermal_expansion:1.2e-5,electrical_conductivity:1e6}],
 bodies:[{body:'body3',material:'mat4'}],interfaces:[],
 conditions:[{id:'bc5',kind:'fixed',faces:[face('start')],unresolved:[]},{id:'bc6',kind:'pressure',pa:1e6,faces:[face('end')],unresolved:[]},
  {id:'bc7',kind:'fixed_temperature',kelvin:300,faces:[face('start')],unresolved:[]},{id:'bc8',kind:'potential',volts:0,faces:[face('start')],unresolved:[]},
  {id:'bc9',kind:'potential',volts:1,faces:[face('end')],unresolved:[]}],studies:[]};
const doc=(...studies)=>({...clone(base),studies:clone(studies)});
const structural=(f={})=>({id:'study1',name:'Load',kind:'structural',...f});
const run=(d,f={})=>({result:'cad-structural-v2',study:'study1',document:clone(d),settings:{h_mm:2,curve_tolerance_mm:0.5},...f});

test('a study with its own mesh reads as current whatever the Volume mesh form shows',()=>{
 const d=doc(structural({mesh:{h_mm:2,curve_tolerance_mm:0.5}})),r=run(d);
 for(const form of [{h_mm:4},{h_mm:2},{h_mm:10,curve_tolerance_mm:1},{}])
  assert.deepEqual(M.runStatus(r,d,form),{current:true,differs:[]},JSON.stringify(form));
 // the same record saved and opened again
 assert.deepEqual(M.runStatus(JSON.parse(JSON.stringify(r)),clone(d),{h_mm:4}),{current:true,differs:[]});
 // renamed: names are not compared
 const named=clone(d);named.studies[0].name='Renamed';
 assert.deepEqual(M.runStatus(r,named,{h_mm:4}),{current:true,differs:[]});
});

test('the study\'s mesh changed, added or removed: earlier, with "mesh" alone',()=>{
 const d=doc(structural({mesh:{h_mm:2,curve_tolerance_mm:0.5}})),r=run(d);
 const finer=clone(d);finer.studies[0].mesh.h_mm=1;
 assert.deepEqual(M.runStatus(r,finer,{h_mm:4}),{current:false,differs:['mesh']});
 const tol=clone(d);tol.studies[0].mesh.curve_tolerance_mm=0.1;
 assert.deepEqual(M.runStatus(r,tol,{h_mm:4}),{current:false,differs:['mesh']});
 const gone=clone(d);delete gone.studies[0].mesh;
 assert.deepEqual(M.runStatus(r,gone,{h_mm:4}),{current:false,differs:['mesh']},'without its mesh it takes the form\'s 4 mm');
 assert.deepEqual(M.runStatus(r,gone,{h_mm:2,curve_tolerance_mm:0.5}),{current:true,differs:[]},'the form resolving to the same mesh');
 // a study without its own mesh, given one equal to what it ran with: the same mesh
 const plain=doc(structural()),pr=run(plain);
 const written=clone(plain);written.studies[0].mesh={h_mm:2,curve_tolerance_mm:0.5};
 assert.deepEqual(M.runStatus(pr,written,{h_mm:7}),{current:true,differs:[]});
});

test('only some values of its own: the others follow the form, and a change to them is a change of mesh',()=>{
 const d=doc(structural({mesh:{h_mm:2}})),r=run(d,{settings:{h_mm:2,curve_tolerance_mm:0.3}});
 assert.deepEqual(M.runStatus(r,d,{h_mm:9,curve_tolerance_mm:0.3}),{current:true,differs:[]},'the form\'s size is not used');
 assert.deepEqual(M.runStatus(r,d,{h_mm:9,curve_tolerance_mm:0.2}),{current:false,differs:['mesh']},'its tolerance came from the form');
 assert.deepEqual(M.runStatus(r,d,{h_mm:9}),{current:false,differs:['mesh']},'a tolerance taken away');
 const own=doc(structural({mesh:{curve_tolerance_mm:0.3}})),ro=run(own,{settings:{h_mm:2,curve_tolerance_mm:0.3}});
 assert.deepEqual(M.runStatus(ro,own,{h_mm:2,curve_tolerance_mm:1}),{current:true,differs:[]});
 assert.deepEqual(M.runStatus(ro,own,{h_mm:3,curve_tolerance_mm:0.3}),{current:false,differs:['mesh']});
});

test('a study without a mesh of its own is compared with the form, as before',()=>{
 const d=doc(structural()),r=run(d);
 assert.deepEqual(M.runStatus(r,d,{h_mm:2,curve_tolerance_mm:0.5}),{current:true,differs:[]});
 assert.deepEqual(M.runStatus(r,d,{h_mm:3,curve_tolerance_mm:0.5}),{current:false,differs:['mesh']});
});

test('several meshes: each part against its own field, from the record\'s meshes',()=>{
 const ts={id:'study1',name:'Hot load',kind:'thermo_structural',reference_kelvin:293.15,mesh:{h_mm:2},heat_mesh:{h_mm:4}};
 const d=doc(ts);
 const r={result:'cad-thermo-structural-v2',study:'study1',document:clone(d),settings:{h_mm:2,curve_tolerance_mm:0.5},
  meshes:[{parts:['heat'],mesh_key:'k1',settings:{h_mm:4,curve_tolerance_mm:0.5},nodes:10,tetrahedra:20},
   {parts:['structure'],mesh_key:'k2',settings:{h_mm:2,curve_tolerance_mm:0.5},nodes:30,tetrahedra:40}]};
 assert.deepEqual(M.runStatus(r,d,{h_mm:8,curve_tolerance_mm:0.5}),{current:true,differs:[]});
 assert.deepEqual(M.runStatus(r,d,{h_mm:8,curve_tolerance_mm:0.2}),{current:false,differs:['mesh']},'both parts took the form\'s tolerance');
 const heat=clone(d);heat.studies[0].heat_mesh.h_mm=3;
 assert.deepEqual(M.runStatus(r,heat,{h_mm:8,curve_tolerance_mm:0.5}),{current:false,differs:['mesh']},'the heat mesh alone');
 // a part missing from meshes cannot be told: compared with the form, as before
 const lost={...r,meshes:[r.meshes[1]]};
 assert.deepEqual(M.runStatus(lost,d,{h_mm:8,curve_tolerance_mm:0.5}),{current:false,differs:['mesh']});
 assert.deepEqual(M.runStatus(lost,d,{h_mm:2,curve_tolerance_mm:0.5}),{current:true,differs:[]});
 // one mesh for both parts: the record's settings are every part's
 const one=doc({...ts,heat_mesh:{h_mm:2}}),ro={...r,document:clone(one),meshes:undefined};delete ro.meshes;
 assert.deepEqual(M.runStatus(ro,one,{h_mm:8,curve_tolerance_mm:0.5}),{current:true,differs:[]});
 const apart=clone(one);apart.studies[0].heat_mesh.h_mm=4;
 assert.deepEqual(M.runStatus(ro,apart,{h_mm:8,curve_tolerance_mm:0.5}),{current:false,differs:['mesh']});
});

test('a Joule study\'s electric mesh, and a thermo-structural study\'s named heat study',()=>{
 const joule={id:'study2',name:'Hot spot',kind:'joule',mesh:{h_mm:2,curve_tolerance_mm:0.5},electric_mesh:{h_mm:3}};
 const d=doc(joule);
 const r={result:'cad-joule-v3',study:'study2',document:clone(d),settings:{h_mm:2,curve_tolerance_mm:0.5},
  meshes:[{parts:['electric'],settings:{h_mm:3,curve_tolerance_mm:0.4}},{parts:['heat'],settings:{h_mm:2,curve_tolerance_mm:0.5}}]};
 assert.deepEqual(M.runStatus(r,d,{h_mm:9,curve_tolerance_mm:0.4}),{current:true,differs:[]});
 assert.deepEqual(M.runStatus(r,d,{h_mm:9,curve_tolerance_mm:0.3}),{current:false,differs:['mesh']},'the electric mesh\'s tolerance came from the form');
 const named=doc({id:'study3',name:'Heat',kind:'transient_heat',initial_kelvin:300,time:{end_s:10,steps:10},mesh:{h_mm:3,curve_tolerance_mm:0.5}},
  {id:'study1',name:'Hot load',kind:'thermo_structural',reference_kelvin:293.15,heat:'study3',mesh:{h_mm:2,curve_tolerance_mm:0.5}});
 const rn={result:'cad-thermo-structural-v2',study:'study1',document:clone(named),settings:{h_mm:2,curve_tolerance_mm:0.5},
  meshes:[{parts:['heat'],settings:{h_mm:3,curve_tolerance_mm:0.5}},{parts:['structure'],settings:{h_mm:2,curve_tolerance_mm:0.5}}]};
 assert.deepEqual(M.runStatus(rn,named,{h_mm:6}),{current:true,differs:[]});
 const heat=clone(named);heat.studies[0].mesh.h_mm=1;
 assert.deepEqual(M.runStatus(rn,heat,{h_mm:6}),{current:false,differs:['mesh']},'the named heat study\'s mesh');
 const gone=clone(named);gone.studies.shift();delete gone.studies[0].heat;
 assert.equal(M.runStatus(rn,gone,{h_mm:6}).current,false,'its heat study gone');
});

test('what else meshes or solves it differently still says so: sized faces and bodies, the study\'s bodies, order and shape',()=>{
 const d=doc(structural({mesh:{h_mm:2,curve_tolerance_mm:0.5}})),r=run(d);
 const sized=clone(d);sized.conditions.push({id:'bc20',kind:'mesh_size',size:0.5,faces:[face('end')],unresolved:[]});
 assert.deepEqual(M.runStatus(r,sized,{h_mm:4}),{current:false,differs:['mesh']});
 const body=clone(d);body.bodies[0].mesh_size=1;
 assert.deepEqual(M.runStatus(r,body,{h_mm:4}),{current:false,differs:['mesh']});
 for(const [what,f] of [['bodies',{bodies:['body3']}],['element order',{element_order:2}],['curved elements',{element_order:2,element_shape:'curved'}]]){
  const changed=clone(d);Object.assign(changed.studies[0],f);
  assert.deepEqual(M.runStatus(r,changed,{h_mm:4}),{current:false,differs:['study']},what);
 }
 const both=clone(d);both.studies[0].element_order=2;both.studies[0].mesh.h_mm=3;
 assert.deepEqual(M.runStatus(r,both,{h_mm:4}),{current:false,differs:['mesh','study']});
});

test('a study deleted: compared as before, and never current',()=>{
 const d=doc(structural({mesh:{h_mm:2,curve_tolerance_mm:0.5}})),r=run(d);
 const gone=doc();
 const st=M.runStatus(r,gone,{h_mm:2,curve_tolerance_mm:0.5});
 assert.equal(st.current,false);assert.ok(st.differs.includes('study'));
 assert.equal(M.partSettings(r,gone,{h_mm:2}),null);
});

test('a sweep: each point is meshed with the swept study\'s settings, else the run\'s',()=>{
 const sweep={id:'study8',name:'Pressures',kind:'sweep',study:'study1',parameter:{condition:'bc6',field:'pa'},values:[1e6,2e6]};
 const d=doc(structural({mesh:{h_mm:2,curve_tolerance_mm:0.5}}),sweep);
 const r={result:'cad-sweep-v2',study:'study8',document:clone(d),settings:{h_mm:6}};
 assert.deepEqual(M.runStatus(r,d,{h_mm:9}),{current:true,differs:[]});
 const changed=clone(d);changed.studies[0].mesh.h_mm=1;
 assert.deepEqual(M.runStatus(r,changed,{h_mm:9}),{current:false,differs:['mesh']});
 const plain=doc(structural(),sweep),rp={...r,document:clone(plain)};
 assert.deepEqual(M.runStatus(rp,plain,{h_mm:6}),{current:true,differs:[]});
 assert.deepEqual(M.runStatus(rp,plain,{h_mm:9}),{current:false,differs:['mesh']});
});

test('a run of no study (steady heat) is compared with the form as before',()=>{
 const d=doc(structural({mesh:{h_mm:2,curve_tolerance_mm:0.5}}));
 const steady={result:'cad-steady-heat-v3',document:clone(d),settings:{h_mm:3}};
 assert.deepEqual(M.runStatus(steady,d,{h_mm:3}),{current:true,differs:[]});
 assert.deepEqual(M.runStatus(steady,d,{h_mm:2}),{current:false,differs:['mesh']});
});

test('the parts a study resolves from, in the server\'s order',()=>{
 const d=doc({id:'s1',kind:'electric'},{id:'s2',kind:'joule'},{id:'s3',kind:'thermo_structural'},{id:'s4',kind:'thermo_structural',heat:'s2'},{id:'s5',kind:'sweep',study:'s1'},
  {id:'s6',kind:'transient_heat'},{id:'s7',kind:'thermo_structural',heat:'s9'});
 assert.deepEqual(M.studyParts(d,'s1'),[['electric',0,'mesh']]);
 assert.deepEqual(M.studyParts(d,'s2'),[['electric',1,'electric_mesh'],['heat',1,'mesh']]);
 assert.deepEqual(M.studyParts(d,'s3'),[['heat',2,'heat_mesh'],['structure',2,'mesh']]);
 assert.deepEqual(M.studyParts(d,'s4'),[['electric',1,'electric_mesh'],['heat',1,'mesh'],['structure',3,'mesh']]);
 assert.deepEqual(M.studyParts(d,'s6'),[['heat',5,'mesh']]);
 assert.equal(M.studyParts(d,'s5'),null);assert.equal(M.studyParts(d,'s7'),null);assert.equal(M.studyParts(d,'nope'),null);
});
