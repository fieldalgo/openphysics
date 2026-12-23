// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7d Studio (cad_document_v15.md section 10): the meshes and transfers of a run on several
// meshes, read from its record (the server's shape: `meshes` after `mesh`, `transfers` after `versions`), and
// the maps kept on a mesh other than the study's own; a run on one mesh shows none of it.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const f32=a=>Buffer.from(new Float32Array(a).buffer).toString('base64');

// a coupled transient joule run: the heat mesh is the study's own, the electric mesh is finer
const joule=()=>({result:'cad-joule-v3',run:'r1',maps:'kept',mesh_key:'h'.repeat(64),
 values:{electric:{bodies:{body3:{joule_w:0.11,minimum_v:0,maximum_v:0.5}}},heat:{times_s:[0,1,2],saved_s:[1,2]}},
 field:{saved_s:[1,2]},surface:{temperature:[f32([300,301]),f32([302,303])],temperature_min:{value:300,unit:'K'},temperature_max:{value:303,unit:'K'}},
 meshes:[
  {parts:['electric'],mesh_key:'e'.repeat(64),settings:{h_mm:1},nodes:1694,tetrahedra:6401,field:{potential_v:'x'},surface:{positions:'p',potential:f32([0,0.5])}},
  {parts:['heat'],mesh_key:'h'.repeat(64),settings:{h_mm:2},nodes:349,tetrahedra:1017}],
 transfers:[
  {from:'electric',to:'heat',field:'joule_w_m3',method:'conservative',source_mesh_key:'e'.repeat(64),target_mesh_key:'h'.repeat(64),
   total_source:0.110629,total_raw:0.1106,total_target:0.110629,relative_error_raw:-2.6e-4,relative_error:1.25e-16,
   bodies:{body3:{total_source:0.110629,total_raw:0.1106,total_target:0.110629}},nodes_outside:0,max_outside_mm:0,
   transfers_made:35,largest_outside_mm:0,largest_relative_error_raw:3e-4,largest_relative_error:4.1e-16},
  {from:'heat',to:'electric',field:'temperature',method:'interpolation',source_mesh_key:'h'.repeat(64),target_mesh_key:'e'.repeat(64),
   nodes_outside:3,max_outside_mm:0.0012,transfers_made:70,largest_outside_mm:0.002}]});

test('the meshes of a run: parts, settings, sizes, the study’s own marked',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const m=T.recordMeshes(joule());
 assert.deepEqual(m.map(x=>[x.parts.join(),x.h_mm,x.curve_tolerance_mm,x.nodes,x.tetrahedra,x.own]),
  [['electric',1,null,1694,6401,false],['heat',2,null,349,1017,true]]);
 assert.deepEqual(T.partsText(['heat','structure']),{en:'heat and structure',ko:'열·구조'});
});

test('the transfers: words, the outside rule, the totals and errors of a conservative projection',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const [c,i]=T.transferRows(joule());
 assert.deepEqual(c.words,{en:'Joule heat, electric mesh → heat mesh (conservative projection)',ko:'줄 발열, 전기 메시 → 열 메시(보존 투영)'});
 assert.equal(c.total_raw,0.1106);assert.equal(c.relative_error_raw,-2.6e-4);assert.equal(c.transfers_made,35);
 assert.deepEqual(c.bodies,[{body:'body3',total_source:0.110629,total_raw:0.1106,total_target:0.110629}]);
 assert.deepEqual(i.words,{en:'temperature, heat mesh → electric mesh (interpolation)',ko:'온도, 열 메시 → 전기 메시(보간)'});
 assert.equal(i.nodes_outside,3);assert.equal(i.max_outside_mm,0.0012);assert.equal(i.largest_outside_mm,0.002);
 assert.equal('total_source' in i,false);
});

test('a one-way steady run leaves the run-wide keys out: they read as null',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const r=joule();r.transfers=[{from:'heat',to:'structure',field:'temperature',method:'interpolation',nodes_outside:0,max_outside_mm:0}];
 const [x]=T.transferRows(r);
 assert.equal(x.transfers_made,null);assert.equal(x.largest_outside_mm,null);
});

test('the maps on the electric mesh: the potential, over the conducting bodies’ range',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const r=joule();
 assert.deepEqual(T.otherMeshMaps(r).map(m=>[m.key,m.en,m.ko]),[['0:potential','Potential on the electric mesh','전기 메시의 전위']]);
 const s=T.otherMeshSurface(r,'0:potential');
 assert.equal(s.positions,'p');assert.equal(s.temperature,r.meshes[0].surface.potential);
 assert.deepEqual([s.temperature_min,s.temperature_max],[{value:0,unit:'V'},{value:0.5,unit:'V'}]);
 assert.equal(T.otherMeshSurface(r,'1:potential'),null);
 r.maps='dropped';assert.deepEqual(T.otherMeshMaps(r),[]);
});

test('the heat mesh of a thermo-structural run: its temperature at each saved time',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const r={result:'cad-structural-v3',maps:'kept',field:{saved_s:[5,10]},surface:{von_mises:'v'},
  meshes:[{parts:['heat'],mesh_key:'a',settings:{h_mm:2},nodes:1,tetrahedra:1,field:{saved_s:[5,10]},
   surface:{positions:'q',temperature:[f32([1]),f32([2])],temperature_min:{value:290,unit:'K'},temperature_max:{value:320,unit:'K'}}},
   {parts:['structure'],mesh_key:'b',settings:{h_mm:1,curve_tolerance_mm:0.05},nodes:2,tetrahedra:2}]};
 assert.deepEqual(T.otherMeshMaps(r).map(m=>m.key),['0:temperature:0','0:temperature:1']);
 assert.equal(T.otherMeshMaps(r)[1].en,'Temperature at t = 10 s on the heat mesh');
 const s=T.otherMeshSurface(r,'0:temperature:1');
 assert.equal(s.temperature,r.meshes[0].surface.temperature[1]);assert.equal(s.temperature_max.value,320);
 assert.equal(T.recordMeshes(r)[1].curve_tolerance_mm,0.05);
});

test('a run on one mesh: no meshes, no transfers, no other maps',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const r=joule();delete r.meshes;delete r.transfers;
 assert.deepEqual(T.recordMeshes(r),[]);assert.deepEqual(T.transferRows(r),[]);assert.deepEqual(T.otherMeshMaps(r),[]);
});

test('the compare panel: runs on different meshes compare their summaries, not their maps',async()=>{
 const C=await import(base+'workspace-cad-compare.mjs'),K=await import(base+'workspace-cad-ko.mjs');
 const fs=require('node:fs'),path=require('node:path');
 const r=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_study_records.json'),'utf8')).records.joule;
 const entry=(parts,key)=>({parts,mesh_key:key,settings:{h_mm:1},nodes:10,tetrahedra:20});
 const a={...structuredClone(r),meshes:[entry(['electric'],'e1'),entry(['heat'],r.mesh_key)]};
 const b={...structuredClone(r),meshes:[entry(['electric'],'e2'),entry(['heat'],r.mesh_key)]};
 const c=C.compareRuns(a,b);
 assert.equal(c.fields,false);assert.equal(c.refusal.code,'CAD_COMPARE');assert.equal(c.refusal.params.reason,'mesh');
 assert.ok(c.rows.length,'the summary rows still show');
 const w=K.cadRefusal(c.refusal,b.document);
 assert.ok(w.en&&w.ko&&!/undefined/.test(w.en+w.ko));
 assert.equal(C.compareRuns(a,structuredClone(a)).fields,true);
});

// real runs of the server's implementation (5b31bc562), recorded for the acceptance cases (Studio's fixtures)
const real=name=>JSON.parse(require('node:fs').readFileSync(require('node:path').join(__dirname,'data','cad_v15_records',name+'.json'),'utf8')).record;

test('a real joule run (TR3b, scheme S): its meshes, its Joule heat transfer, the electric mesh’s potential',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const r=real('TR3b_S_e2_h1.4');
 assert.deepEqual(T.recordMeshes(r).map(m=>[m.parts.join(),m.h_mm,m.nodes,m.tetrahedra,m.own]),[['electric',2,572,1833,false],['heat',1.4,1413,5177,true]]);
 const [x,...rest]=T.transferRows(r);assert.equal(rest.length,0);
 assert.equal(x.words.en,'Joule heat, electric mesh → heat mesh (conservative projection)');
 assert.equal(x.nodes_outside,0);assert.equal(x.transfers_made,null);
 assert.equal(x.total_target,r.transfers[0].total_target);assert.equal(x.relative_error_raw,r.transfers[0].relative_error_raw);
 assert.deepEqual(x.bodies.map(b=>b.body),Object.keys(r.transfers[0].bodies));
 assert.deepEqual(T.otherMeshMaps(r).map(m=>m.key),['0:potential']);
 const s=T.otherMeshSurface(r,'0:potential');
 assert.equal(s.temperature,r.meshes[0].surface.potential);assert.equal(s.positions,r.meshes[0].surface.positions);
 assert.equal(s.temperature_min.unit,'V');
});

test('a real coupled thermo-elastic run (TR4): both transfers over the run, the heat mesh’s temperature at each saved time',async()=>{
 const T=await import(base+'workspace-cad-transfers.mjs');
 const r=real('TR4_h1_s1.3');
 assert.deepEqual(T.recordMeshes(r).map(m=>[m.parts.join(),m.own]),[['heat',false],['structure',true]]);
 const [a,b]=T.transferRows(r);
 assert.deepEqual([a.field,a.method,a.transfers_made],['temperature','interpolation',r.transfers[0].transfers_made]);
 assert.deepEqual([b.field,b.method,b.transfers_made],['thermoelastic_w_m3','conservative',r.transfers[1].transfers_made]);
 assert.equal(b.largest_relative_error_raw,r.transfers[1].largest_relative_error_raw);
 const maps=T.otherMeshMaps(r),saved=r.meshes[0].field.saved_s;
 assert.equal(maps.length,saved.length);
 assert.equal(T.otherMeshSurface(r,maps.at(-1).key).temperature,r.meshes[0].surface.temperature.at(-1));
});
