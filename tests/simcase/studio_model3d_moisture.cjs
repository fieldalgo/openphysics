// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's moisture kinds (workspace-model3d-moisture.mjs) and orthotropic materials on the 3D page: the page a
// document opens on, the tree rows, the run records in a session, their surfaces and values, the two word tables.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let V,S,Q,R,T,ST,E,C;
before(async()=>{
 [V,S,Q,R,T,ST,E,C]=await Promise.all(['wave','session','moisture','transient','structure','stress','recovery'].map(n=>import(`${STATIC}workspace-model3d-${n}.mjs`)).concat(import(STATIC+'workspace-document-route.mjs')));
});
const b64=(values,Type=Float32Array)=>Buffer.from(Type.from(values).buffer).toString('base64');
const f32=t=>{const b=Buffer.from(t,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const document=(type,entry={},materials={})=>({openphysics:'0.3',name:'package',geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',
 domain:{xmin:0,xmax:1,ymin:0,ymax:1,zmin:0,zmax:1},background:{material:null},features:[]}}},
 materials:{copper:{impermeable:true,youngs_modulus:'120 GPa',poisson_ratio:0.34},...materials},
 physics:{m:{type,initial_relative_humidity:'10 %',prescribed_relative_humidity:{z1:'85 %'},...entry}},
 study:{type:'transient',time:{unit:'h',values:[0,24,48],maximum_step:'1 h'}},mesh:{element_size:'1 mm'}});
const CFRP={diffusion_coefficient:'1e-12 m^2/s',saturated_moisture_concentration:'4 kg/m^3',hygroscopic_expansion_coefficient:'2e-4 m^3/kg',
 orthotropic:{youngs_modulus:['140 GPa','10 GPa','10 GPa']}};
/** A record of two surface triangles over four nodes at two times. */
function record(type){
 const stress=type===Q.HYGROTHERMAL,row=(k,t,u,s)=>({index:k,time:{value:t,unit:'s'},moisture_mass:{value:1e-8*k,unit:'kg'},minimum_relative_humidity:{value:0.1,unit:'1'},
  maximum_relative_humidity:{value:0.85,unit:'1'},...(stress?{maximum_displacement:{value:u,unit:'m'},maximum_von_mises_stress:{value:s,unit:'Pa'}}:{})});
 const nodes=stress?['displacement_magnitude','relative_humidity']:['relative_humidity'],tris=stress?['von_mises_stress','moisture_concentration']:['moisture_concentration'];
 const values={run:'h3d-00000000c001',times:[row(1,0,0,0),row(2,86400,1e-6,3e7)],stored_times:3,time_steps:48,impermeable_regions:['copper'],exposure_mass:{value:1e-9,unit:'kg'},
  largest_mass_imbalance:{value:2e-24,unit:'kg'},mean_moisture_concentration_by_region:{copper:{value:0,unit:'kg/m^3'},mould:{value:1.5,unit:'kg/m^3'}},
  ...(stress?{peak_von_mises_stress:{value:{value:3e7},time:{value:86400},region:'mould'},reaction_force_by_support:{z0:{value:[1,2,3],unit:'N'}},von_mises_note:'note'}:{}),mesh:{nodes:4,tetrahedra:2}};
 const run=(count,size,at)=>b64(Array.from({length:2*count*size},(_,i)=>i%5===4&&at?NaN:i+(at?0.5:100)));
 return {result:stress?Q.HYGROTHERMAL_RECORD:Q.MOISTURE_RECORD,run:values.run,document:document(type,stress?{supports:{z0:'fixed'}}:{}),document_sha256:'',values,mesh:values.mesh,maps:'kept',
  surface:{positions:b64([0,0,0, 1,0,0, 0,1,0, 1,1,0]),indices:b64([0,1,2,1,3,2],Uint32Array),counts:{vertices:4,triangles:2},origin_m:[0,0,0],
   time_node_fields:run(nodes.length,4,true),time_triangle_fields:run(tris.length,2,false),time_node_field_names:nodes,time_triangle_field_names:tris}};
}

test('both types open on the 3D page under their own entry name',()=>{
 for(const type of [Q.MOISTURE,Q.HYGROTHERMAL]){
  const doc=document(type);assert.equal(C.documentRoute(doc),'model3d');assert.deepEqual(C.model3dDocument(doc),{doc,renamed:null});
  assert.equal(V.waveOf(doc).type,type);assert.throws(()=>V.addWave(doc,type==='moisture.transient3d'?Q.HYGROTHERMAL:Q.MOISTURE),/Not a kind this page adds/);
 }
});

test('the tree shows every value the file gives, and marks the refused one',()=>{
 const doc=document(Q.HYGROTHERMAL,{supports:{z0:'fixed'},temperature:'358 K',stress_free_temperature:'448 K',element_order:2,
  material_axes:{ply:{axis_1:[0,1,0],axis_2:[-1,0,0]}}},{cfrp:CFRP});
 const rows=Object.fromEntries(V.waveRows(doc).map(r=>[r.key,r]));
 assert.equal(rows.wave.label,'Swelling stress (3D)');assert.equal(rows['wave:humidity:z1'].note,'z1 · 85 %');
 assert.equal(rows['wave:temperature'].note,'358 K · stress-free 448 K');assert.equal(rows['wave:axes:ply'].note,'ply · 1 (0, 1, 0), 2 (-1, 0, 0)');
 assert.match(rows['wave:material'].note,/copper impermeable, E 120 GPa, ν 0\.34 · cfrp D 1e-12 m\^2\/s, .*orthotropic, as the file has it/);
 assert.equal(rows['wave:study'].note,'3 · 0 to 48 h · longest step 1 h');assert.ok(Object.values(rows).every(r=>!r.problem));
 const marked=path=>V.waveRows(doc,{run:{ok:false,path}}).filter(r=>r.problem).map(r=>r.key);
 assert.deepEqual(marked('physics.m.prescribed_relative_humidity.z1'),['wave:humidity:z1']);
 assert.deepEqual(marked('physics.m.material_axes.ply.axis_2'),['wave:axes:ply']);
 assert.deepEqual(marked('materials.cfrp.diffusion_coefficient'),['wave:material']);assert.deepEqual(marked('study.time.maximum_step'),['wave:study']);
 assert.deepEqual(marked('physics.m.supports'),['wave']);
 delete doc.study.time.maximum_step;assert.match(V.waveRows(doc).at(-1).note,/no maximum_step/);
 assert.deepEqual(R.studyRow(doc).label,'Study 1 · Time dependent');
});

test('a session keeps the records, and a record without maps keeps its values',()=>{
 for(const type of [Q.MOISTURE,Q.HYGROTHERMAL]){
  const r=record(type);assert.ok(S.MODEL3D_KINDS.includes(type));
  const raw=r.document;r.document_sha256=S.documentDigest(raw);
  const written=S.writeModel3dSession(raw,null,[r]),back=S.readModel3dSession(JSON.parse(written));
  assert.equal(JSON.parse(written).version,2);assert.deepEqual(back.runs,[r]);assert.equal(S.writeModel3dSession(back.document,null,back.runs),written);
  const lost=structuredClone(r);delete lost.surface.time_node_fields;assert.throws(()=>S.readModel3dSession(JSON.parse(S.writeModel3dSession(raw,null,[lost]))));
  const bare=E.valuesOnlyRecord(r);assert.equal(bare.maps,'not kept');assert.deepEqual(bare.counts,{surface_nodes:4,surface_triangles:2});assert.equal(bare.surface,undefined);
 }
});

test('the drawn surface is the record at the chosen time; the run opens at the last',()=>{
 for(const type of [Q.MOISTURE,Q.HYGROTHERMAL]){
  const r=record(type),nodes=f32(r.surface.time_node_fields),tris=f32(r.surface.time_triangle_fields);
  assert.equal(Q.lastEntry(r),2);assert.deepEqual(V.menuOf(r).map(m=>m.label),['Time 1 · 0 s','Time 2 · 24 h']);assert.equal(V.menuWord(r),'Time');
  const n=r.surface.time_node_field_names.length,k=r.surface.time_node_field_names.indexOf('relative_humidity');
  for(const entry of [1,2]){
   const s=V.waveSurface(r,'relative_humidity',entry),at=((entry-1)*n+k)*4;
   assert.deepEqual([...f32(s.temperature)],[...nodes.slice(at,at+4)]);assert.ok(Number.isFinite(s.temperature_max.value));assert.equal(s.time_node_fields,undefined);
   const m=r.surface.time_triangle_field_names.length,j=r.surface.time_triangle_field_names.indexOf('moisture_concentration'),c=f32(V.waveSurface(r,'moisture_concentration',entry).temperature);
   assert.equal(c.length,6);assert.equal(c[0],tris[((entry-1)*m+j)*2]);assert.equal(c[3],tris[((entry-1)*m+j)*2+1]);
  }
  assert.throws(()=>V.waveSurface(r,'relative_humidity',3),/time: 1 to 2/);
 }
});

test('values, times, probe, comparison and the von Mises note',()=>{
 const r=record(Q.HYGROTHERMAL),rows=Object.fromEntries(V.waveValueRows(r.values,r.result));
 assert.equal(rows['Absorbed mass, 24 h'],'2e-8 kg');assert.equal(rows['Mean concentration at the last time, copper'],'takes up no moisture');
 assert.equal(rows['Peak von Mises stress'],'30000000 Pa at 24 h, in mould');assert.equal(rows['Stored times'],'2 of 3 shown of the stored times');
 assert.equal(Q.moistureTimeTable(r.values).rows.length,2);assert.equal(Q.moistureTimeTable(record(Q.MOISTURE).values).head.length,3);
 assert.match(Q.vonMisesNote(r.values),/does not judge/);assert.equal(Q.vonMisesNote(record(Q.MOISTURE).values),'');
 const probe={point:[0,0,1],region:'mould',time_index:2,time:{value:86400},impermeable:false,relative_humidity:{value:0.5},moisture_concentration:{value:2},
  displacement_magnitude:{value:1e-6},von_mises_stress:{value:3e7},stress:{value:{xx:1,yy:2,zz:3,xy:4,yz:5,xz:6}}};
 assert.match(V.waveProbeText(probe,'mm'),/^24 h: w = 0\.5, C = 2 kg\/m³, \|u\| = 0\.000001 m, von Mises 30000000 Pa, .* in mould\.$/);
 assert.match(V.waveProbeText({...probe,impermeable:true,relative_humidity:null,stress:undefined},'mm'),/^24 h: takes up no moisture at/);
 assert.equal(V.waveCompareRows(r,r).length,3);assert.equal(V.waveCompareRows(r,record(Q.MOISTURE))[0][1],'—');
 assert.equal(V.isComplexKind(Q.MOISTURE),false);assert.equal(V.isComplexRecord(r),false);assert.equal(Q.timeText(604800),'7 d');
});

test('an orthotropic material is not a missing one on the two elastic pages, and its refusal is marked',()=>{
 const doc={materials:{cfrp:CFRP,steel:{}},physics:{heat:{type:'mechanics.thermoelastic3d',supports:{z0:'fixed'}}}};
 const material=(rows,key)=>rows.find(r=>r.key===key);
 let row=material(ST.stressRows(doc),'mech:material');assert.match(row.note,/not set for steel; cfrp: orthotropic, as the file has it$/);
 row=material(ST.stressRows(doc,{run:{ok:false,path:'materials.cfrp.orthotropic.poisson_ratio'}}),'mech:material');assert.ok(row.problem);
 const solid={...doc,physics:{load:{type:'mechanics.elasticity3d',supports:{z0:'fixed'}}}};
 row=material(T.solidRows(solid,{run:{ok:false,path:'physics.load.material_axes.ply'}}),'solid:material');assert.ok(row.problem);assert.match(row.note,/not set for steel; cfrp/);
});

test('the English and Korean words have equal keys, and every Korean entry has Hangul',()=>{
 assert.deepEqual(Object.keys(Q.STRINGS.ko).sort(),Object.keys(Q.STRINGS.en).sort());
 for(const [k,v] of Object.entries(Q.STRINGS.ko))assert.match(v,/[가-힣]/,k);
});
