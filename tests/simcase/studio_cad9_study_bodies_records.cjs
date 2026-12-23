// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What a structural record reader checks for a study's bodies (version 16 section 18.5): values.bodies and
// field.region_names are the study's bodies (every body without the key) in the model's order;
// mesh.solved_tetrahedra is there exactly with the key, right after mesh.tetrahedra and at most it; and
// values.unused_conditions is there exactly when the key leaves structural conditions on unlisted bodies, listing
// those in the document's order. A record whose study lists fewer bodies than it solved, as a server that does not
// yet solve a study's bodies writes, is refused rather than shown as the listed bodies' result.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs'),{pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const base=()=>structuredClone(JSON.parse(fs.readFileSync(path.join(__dirname,'cad9_study_bodies_record.json'),'utf8')).records.two_blocks);
let R;
test.before(async()=>{R=await import(root+'workspace-cad-heat-record.mjs');});
const listing=(r,bodies)=>{r.document.studies[0]={...r.document.studies[0],bodies};return r;};
const withSolved=(r,n)=>{const m={};for(const [k,v] of Object.entries(r.mesh)){m[k]=v;if(k==='tetrahedra')m.solved_tetrahedra=n;}r.mesh=m;return r;};

test('the record as the server wrote it, for a study without the key, is read',()=>{
 assert.equal(R.isCadStructuralRecord(base()),true);
 const r=base();r.mesh={...r.mesh,solved_tetrahedra:240};
 assert.equal(R.isCadStructuralRecord(r),false,'solved_tetrahedra without the key');
});

test('a study that lists fewer bodies than the record solved is refused',()=>{
 assert.equal(R.isCadStructuralRecord(listing(base(),['body3'])),false);
 assert.equal(R.isCadStructuralRecord(withSolved(listing(base(),['body3']),120)),false,'even with its share counted');
});

test('a study listing every body needs solved_tetrahedra right after tetrahedra and at most it',()=>{
 assert.equal(R.isCadStructuralRecord(listing(base(),['body3','body6'])),false,'the key without solved_tetrahedra');
 assert.equal(R.isCadStructuralRecord(withSolved(listing(base(),['body3','body6']),240)),true);
 assert.equal(R.isCadStructuralRecord(withSolved(listing(base(),['body3','body6']),241)),false,'more than the mesh');
 const r=listing(base(),['body3','body6']);r.mesh={...r.mesh,solved_tetrahedra:240};
 assert.equal(R.isCadStructuralRecord(r),false,'out of its place');
});

/** The record a server solving `bodies: ["body3"]` writes, without its maps: body3's values, its conditions'
 * forces, the two on body6 listed as unused, and body3's tetrahedra. */
function body3Only(){
 const r=withSolved(listing(base(),['body3']),120);
 delete r.field;delete r.surface;r.maps='not kept';
 const v=r.values,e=2*v.bodies.body3.strain_energy_j;
 r.values={reactions_n:{bc70:v.reactions_n.bc70},loads_n:{bc71:v.loads_n.bc71},
  force_balance_n:[0,1,2].map(k=>v.reactions_n.bc70[k]+v.loads_n.bc71[k]),overlaps:{},bodies:{body3:v.bodies.body3},
  load_work_j:e,stress_work_j:e,unused_conditions:['bc72','bc73']};
 return r;
}

test('the listed body alone, with the conditions on the other body listed last as unused, is read',()=>{
 assert.equal(R.isCadStructuralRecord(body3Only()),true);
 assert.deepEqual(R.studyUnusedConditions(body3Only().document,['body3']),['bc72','bc73']);
});

test('unused_conditions must list exactly those conditions, last, and only when there are any',()=>{
 const missing=body3Only();delete missing.values.unused_conditions;
 assert.equal(R.isCadStructuralRecord(missing),false,'left out');
 const short=body3Only();short.values.unused_conditions=['bc72'];
 assert.equal(R.isCadStructuralRecord(short),false,'one missing');
 const order=body3Only();order.values.unused_conditions=['bc73','bc72'];
 assert.equal(R.isCadStructuralRecord(order),false,'out of the document order');
 const first=body3Only();first.values={unused_conditions:first.values.unused_conditions,...first.values};
 assert.equal(R.isCadStructuralRecord(first),false,'not the last key');
 const all=base();delete all.field;delete all.surface;all.maps='not kept';all.values.unused_conditions=[];
 assert.equal(R.isCadStructuralRecord(all),false,'none to list');
});

test('values.bodies must be the listed bodies',()=>{
 const r=body3Only();r.values.bodies={...r.values.bodies,body6:base().values.bodies.body6};
 assert.equal(R.isCadStructuralRecord(r),false);
});
