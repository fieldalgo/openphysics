// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A face the mesher left without a triangle (cad_document_v16.md section 11, "A face with no triangle"; NIST
// FTC-11 AP242 e2, face 1227): a record's heat rates name it with 0 W while its field and surface leave it out.
// The page's readers take such a face only when its rate is exactly 0, at every time of a record of several
// times, and refuse every other difference. The kept records here are the server's (cad_study_records.json,
// cad_structure_records.json); a face with 0 W is taken out of their mesh as the mesher would leave it.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const load=(file,key)=>structuredClone(JSON.parse(fs.readFileSync(path.join(__dirname,file),'utf8')).records[key]);
let R;
test.before(async()=>{R=await import(root+'workspace-cad-heat-record.mjs');});

const heatOf=r=>r.values.heat&&r.values.heat.outward_w?r.values.heat:r.values;
const zero=w=>Array.isArray(w)?w.every(x=>x===0):w===0;
/** The record with `face` taken out of its mesh: no boundary entry, and its surface piece unnamed. */
function unmeshed(r,face){
 const out=structuredClone(r);
 delete out.field.boundary_faces[face];
 for(const s of out.surface.faces)if(s.names.includes(face))s.names=[];
 return out;
}

test('the rule itself: a rated face may lack a boundary entry only at exactly 0 W, at every time',()=>{
 const b={a:'x',b:'y'};
 assert.equal(R.meshedFaces(b,{a:1,b:2}),true);
 assert.equal(R.meshedFaces(b,{a:1,b:2,c:0}),true,'a face with no triangle at 0 W');
 assert.equal(R.meshedFaces(b,{a:1,b:2,c:1e-12}),false,'any other rate is refused');
 assert.equal(R.meshedFaces(b,{a:[1,1],b:[2,2],c:[0,0]}),true,'at every time');
 assert.equal(R.meshedFaces(b,{a:[1,1],b:[2,2],c:[0,1e-9]}),false);
 assert.equal(R.meshedFaces({...b,d:'z'},{a:1,b:2}),false,'a boundary face with no rate is refused');
 assert.equal(R.meshedFaces(null,{a:1}),false);
});

for(const [file,key,read] of [['cad_study_records.json','transient_heat','isCadStudyRecord'],['cad_study_records.json','joule','isCadStudyRecord'],
 ['cad_structure_records.json','thermo_transient_free','isCadStructuralRecord'],['cad_structure_records.json','thermo_steady_clamped','isCadStructuralRecord']]){
 test(`${key}: a face with 0 W and no triangle is read; one that carries heat is not`,()=>{
  const r=load(file,key);
  assert.ok(R[read](r),'the record as the server wrote it');
  const out=heatOf(r).outward_w;
  const quiet=Object.keys(out).find(f=>zero(out[f])),busy=Object.keys(out).find(f=>!zero(out[f]));
  assert.ok(quiet&&busy);
  assert.ok(R[read](unmeshed(r,quiet)),`${quiet} (0 W) left out of the mesh`);
  assert.equal(R[read](unmeshed(r,busy)),false,`${busy} carries heat, so its missing triangles are refused`);
 });
}

test('electric: a face with 0 A and no triangle is read; one that carries current is not',()=>{
 const r=load('cad_study_records.json','electric');
 assert.ok(R.isCadStudyRecord(r));
 const out=r.values.outward_a;
 const quiet=Object.keys(out).find(f=>out[f]===0),busy=Object.keys(out).find(f=>out[f]!==0);
 assert.ok(quiet&&busy);
 assert.ok(R.isCadStudyRecord(unmeshed(r,quiet)),`${quiet} (0 A) left out of the mesh`);
 assert.equal(R.isCadStudyRecord(unmeshed(r,busy)),false,`${busy} carries current`);
});
