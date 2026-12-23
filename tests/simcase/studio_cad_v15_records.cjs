// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 15 section 10: a run on several meshes writes `meshes` after `mesh` and
// `transfers` after `versions`; the own mesh's field is that of version 14 plus what it receives, every
// other mesh's entry holds its own field and surface, and each transfer entry names its parts, meshes,
// totals and outside nodes. The records are real runs of the server's implementation (5b31bc562), recorded for
// the acceptance cases: TR3b scheme S's first level (a joule run, electric h 2 and heat h 1.4, one conservative
// transfer) and TR4's first level (a coupled thermo-elastic run over transient heat, heat h 1 and
// structure h 1.3, both transfers repeated), and TR1's run on one mesh (a version 15 document without
// mesh settings), whose record has neither key.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let R;
test.before(async()=>{R=await import(root+'workspace-cad-heat-record.mjs');});
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'data','cad_v15_records',name+'.json'),'utf8')).record;
const joule=()=>load('TR3b_S_e2_h1.4'),thermo=()=>load('TR4_h1_s1.3'),one=()=>load('TR1_one_mesh');

test('real records of runs on several meshes are read, each by its own reader',()=>{
 const j=joule(),t=thermo();
 assert.deepEqual(Object.keys(j).slice(5,10),['mesh_key','mesh','meshes','versions','transfers']);
 assert.equal(R.isCadStudyRecord(j),true);assert.equal(R.isCadStructuralRecord(j),false);
 assert.equal(R.isCadStructuralRecord(t),true);assert.equal(R.isCadStudyRecord(t),false);
 // the maps may be left out, and the other meshes' fields and surfaces with them
 for(const [r,read] of [[j,R.isCadStudyRecord],[t,R.isCadStructuralRecord]]){
  const {field,surface,...bare}=structuredClone(r);
  bare.maps='not kept';bare.meshes=bare.meshes.map(({field,surface,...m})=>m);
  assert.equal(read(bare),true);
 }
});

test('the shape of meshes and transfers is checked (section 10)',()=>{
 const refused=(make,change,read,why)=>{const r=make();change(r);assert.equal(read(r),false,why);};
 const S=R.isCadStudyRecord,T=R.isCadStructuralRecord;
 refused(joule,r=>{delete r.meshes;},S,'transfers without meshes');
 refused(joule,r=>{delete r.transfers;},S,'meshes without transfers');
 refused(joule,r=>{r.meshes.reverse();},S,'meshes out of the order of the parts');
 refused(joule,r=>{r.meshes[1].settings={h_mm:9};},S,'the own entry is not the record\'s settings');
 refused(joule,r=>{r.meshes[1].mesh_key=r.meshes[0].mesh_key;},S,'two entries of one mesh');
 refused(joule,r=>{delete r.meshes[0].field;},S,'another mesh without its field');
 refused(joule,r=>{r.meshes[1].field=r.meshes[0].field;},S,'the own entry repeats the geometry');
 refused(joule,r=>{r.transfers[0].target_mesh_key=r.transfers[0].source_mesh_key;},S,'a target that is not the heat mesh');
 refused(joule,r=>{r.transfers[0].method='interpolation';},S,'Joule heat is projected');
 refused(joule,r=>{r.transfers[0].relative_error_raw*=2;},S,'the raw error is not its totals\' ');
 refused(joule,r=>{r.transfers[0].bodies.body3.total_raw*=2;},S,'the bodies do not sum to the total');
 refused(joule,r=>{r.transfers[0].transfers_made=1;},S,'a steady run transfers once and says nothing more');
 refused(joule,r=>{delete r.field.joule_w_m3;},S,'the heat mesh keeps the density it received');
 refused(joule,r=>{r.field.joule_w_m3=r.field.temperature_k;},S,'one density per target tetrahedron');
 refused(joule,r=>{r.field.potential_v=r.meshes[0].field.potential_v;},S,'the electric field lies on the electric mesh');
 refused(thermo,r=>{delete r.transfers[1].largest_relative_error;},T,'a repeated conservative transfer bounds every iterate');
 refused(thermo,r=>{r.transfers[0].largest_outside_mm=-1;},T,'the largest outside distance covers the last');
 refused(thermo,r=>{r.transfers.reverse();},T,'transfers in the order of section 9.1');
 refused(thermo,r=>{delete r.meshes[0].field.thermoelastic_w_m3;},T,'the heat mesh keeps the thermoelastic heat it received');
 refused(thermo,r=>{r.meshes[0].field.saved_s.pop();},T,'one saved time per saved temperature');
 refused(thermo,r=>{r.meshes[0].parts=['heat','structure'];},T,'a part on two meshes');
});

test('a run on one mesh keeps version 14\'s layout and reads as before',()=>{
 const r=one();
 assert.equal(r.document.version,15);
 assert.equal(Object.hasOwn(r,'meshes')||Object.hasOwn(r,'transfers'),false);
 assert.equal(R.isCadStructuralRecord(r),true);
 // the keys of several meshes on a run of one are refused
 assert.equal(R.isCadStructuralRecord({...r,meshes:[],transfers:[]}),false);
});
