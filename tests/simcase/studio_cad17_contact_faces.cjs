// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11.8, surface.contact_faces in Studio: the reader's check of the touching faces, the faces the
// contact pressure map draws (every pair or one, a hidden first body leaving its pairs out, moved with the deformation) and
// the choice of pair, on a real record the server wrote for the registered case CT17 (three pairs,
// tests/simcase/cad17_contact_faces_record.json). The faces are checked against the record's own values: each pair's area
// at the start, its vertices and pressing vertices, and its largest pressure.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const fixture=JSON.parse(fs.readFileSync(path.join(__dirname,'cad17_contact_faces_record.json'),'utf8')).record;
let F,R;
test.before(async()=>{F=await import(root+'workspace-cad-contact-faces.mjs');R=await import(root+'workspace-cad-heat-record.mjs');});
const copy=()=>structuredClone(fixture);
const b64=a=>Buffer.from(a.buffer,a.byteOffset,a.byteLength).toString('base64');

test('the touching faces agree with the record\'s own values of each pair',()=>{
 const faces=F.contactFacesOf(fixture),contacts=fixture.values.contacts;
 assert.deepEqual(faces.map(f=>f.tag),Object.keys(contacts),'in the order of values.contacts');
 for(const f of faces){
  const c=contacts[f.tag],p=f.positions;let area=0;
  for(let t=0;t<f.indices.length;t+=3){
   const [a,b,d]=[0,1,2].map(j=>3*f.indices[t+j]),u=[0,1,2].map(k=>p[b+k]-p[a+k]),v=[0,1,2].map(k=>p[d+k]-p[a+k]);
   area+=0.5*Math.hypot(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]);
  }
  assert.ok(Math.abs(area*1e6-c.paired_area_mm2)<=1e-6*c.paired_area_mm2,`${f.tag}: area ${area*1e6} mm² against ${c.paired_area_mm2}`);
  assert.equal(f.first,c.slave);assert.equal(f.pressure.length,c.vertices);
  assert.equal([...f.pressure].filter(x=>x>0).length,c.pressing_vertices);
  assert.ok(Math.abs(Math.max(...f.pressure)-c.max_pressure_pa)<=1e-6*c.max_pressure_pa);
 }
});

test('the reader takes a record with the touching faces and one without them',()=>{
 assert.equal(R.isCadStructuralRecord(fixture),true);
 const without=copy();delete without.surface.contact_faces;
 assert.equal(R.isCadStructuralRecord(without),true,'a record from before the key');
});

test('the reader refuses touching faces that break section 11.8',()=>{
 const tags=Object.keys(fixture.values.contacts),max=fixture.surface.contact_pressure_max.value;
 assert.equal(F.contactFacesOk(fixture.surface.contact_faces,tags,max),true);
 const bad=[
  ['a pair left out',x=>{delete x['~body8|body12'];}],
  ['the pairs in another order',x=>{const e=x['~body3|body12'];delete x['~body3|body12'];x['~body3|body12']=e;}],
  ['a fifth array',x=>{x['~body3|body12'].normals='';}],
  ['a pressure below 0',x=>{const p=F.contactFacesOf({...fixture,surface:{...fixture.surface,contact_faces:x}})[0].pressure.slice();p[0]=-1;x['~body3|body12'].pressure=b64(p);}],
  ['a pressure above the record\'s largest',x=>{const p=F.contactFacesOf({...fixture,surface:{...fixture.surface,contact_faces:x}})[0].pressure.slice();p[0]=max*1.01;x['~body3|body12'].pressure=b64(p);}],
  ['a triangle on a vertex the entry lacks',x=>{const e=F.contactFacesOf({...fixture,surface:{...fixture.surface,contact_faces:x}})[0];const i=e.indices.slice();i[0]=e.pressure.length;x['~body3|body12'].indices=b64(i);}],
  ['one pressure short',x=>{const p=F.contactFacesOf({...fixture,surface:{...fixture.surface,contact_faces:x}})[0].pressure.slice(1);x['~body3|body12'].pressure=b64(p);}],
 ];
 for(const [why,change] of bad){
  const r=copy();change(r.surface.contact_faces);
  assert.equal(F.contactFacesOk(r.surface.contact_faces,tags,max),false,why);
  assert.equal(R.isCadStructuralRecord(r),false,`${why}: the record is refused`);
 }
});

test('a pair with no pressing vertex is kept, its pressures 0',()=>{
 const r=copy(),e=r.surface.contact_faces['~body8|body12'];
 e.pressure=b64(new Float32Array(F.contactFacesOf(fixture)[1].pressure.length));
 assert.equal(F.contactFacesOk(r.surface.contact_faces,Object.keys(r.values.contacts),r.surface.contact_pressure_max.value),true);
});

test('the map draws every pair, or the one chosen, and leaves out a pair whose first body is hidden',()=>{
 const all=F.contactOverlay(fixture);
 assert.deepEqual(all.tags,['~body3|body12','~body8|body12','~body12|body16']);
 assert.equal(all.indices.length/3,97+48+58);assert.equal(all.pressure.length,62+33+39);
 assert.equal(all.lo,0);assert.equal(all.hi,fixture.surface.contact_pressure_max.value);
 assert.ok(all.indices.every(i=>i<all.pressure.length));
 const one=F.contactOverlay(fixture,{pair:'~body8|body12'});
 assert.deepEqual(one.tags,['~body8|body12']);assert.equal(one.indices.length/3,48);
 assert.equal(one.hi,all.hi,'one scale for every pair');
 // the wall's face: flat in x, at the block's side, 10 mm by 10 mm
 assert.ok(one.half[0]<1e-9);assert.ok(Math.abs(one.half[1]-0.005)<1e-6&&Math.abs(one.half[2]-0.005)<1e-6);
 assert.equal(F.contactOverlay(fixture,{hidden:new Set(['body12'])}),null,'the block is the first body of every pair');
 assert.deepEqual(F.contactOverlay(fixture,{hidden:new Set(['body8'])}).tags,Object.keys(fixture.values.contacts),'the second body hidden keeps the pair');
 assert.equal(F.contactOverlay({...fixture,surface:{...fixture.surface,contact_faces:undefined}}),null);
});

test('the faces move with the deformation scale',()=>{
 const rest=F.contactOverlay(fixture,{scale:0}),moved=F.contactOverlay(fixture,{scale:1000}),f=F.contactFacesOf(fixture);
 const d=[].concat(...f.map(x=>[...x.displacement]));
 for(let i=0;i<rest.positions.length;i++)assert.ok(Math.abs(moved.positions[i]-(rest.positions[i]+1000*d[i]))<=1e-6*Math.max(1e-3,Math.abs(moved.positions[i])));
});

test('the choice of pair names each pair by its bodies, first body first',()=>{
 assert.deepEqual(F.contactPairChoices(fixture),[{value:'',en:'All pairs',ko:'모든 쌍'},
  {value:'~body3|body12',en:'body12 · body3',ko:'body12 · body3'},{value:'~body8|body12',en:'body12 · body8',ko:'body12 · body8'},
  {value:'~body12|body16',en:'body12 · body16',ko:'body12 · body16'}]);
 assert.deepEqual(F.contactPairChoices(fixture,b=>`[${b}]`)[1].en,'[body12] · [body3]','an assembly names its instances');
 const single=copy();for(const k of ['~body8|body12','~body12|body16'])delete single.surface.contact_faces[k];
 assert.deepEqual(F.contactPairChoices(single),[],'one pair needs no choice');
});

test('the reader takes the contact warnings of section 11.9 and no longer W-CONTACT-MISSED',()=>{
 const warned=code=>{const r=copy();r.values={...r.values,warnings:[{code,message:'m'}]};return R.isCadStructuralRecord(r);};
 for(const code of ['W-CONTACT-COARSE','W-CONTACT-PRESSURE','W-CONTACT-P1-CURVED'])assert.equal(warned(code),true,code);
 assert.equal(warned('W-CONTACT-MISSED'),false,'left the contract');
});

test('a second-order record with curved elements keeps its touching faces as corner triangles with vertex pressures',()=>{
 // a real record of CT5 (a cylinder in a tube) at order 2, element_shape curved (tests/simcase/cad17_contact_order2_record.json)
 const o2=JSON.parse(fs.readFileSync(path.join(__dirname,'cad17_contact_order2_record.json'),'utf8')).record;
 assert.equal(o2.document.studies.find(s=>s.id===o2.study).element_order,2);
 assert.ok(Object.hasOwn(o2.field,'edge_nodes_m'),'curved elements');
 assert.equal(R.isCadStructuralRecord(o2),true);
 const [f]=F.contactFacesOf(o2),c=o2.values.contacts[f.tag];
 let area=0;const p=f.positions;
 for(let t=0;t<f.indices.length;t+=3){
  const [a,b,d]=[0,1,2].map(j=>3*f.indices[t+j]),u=[0,1,2].map(k=>p[b+k]-p[a+k]),v=[0,1,2].map(k=>p[d+k]-p[a+k]);
  area+=0.5*Math.hypot(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]);
 }
 // the corner triangles are flat chords of the curved faces, so their area is a little below the true one
 assert.ok(area*1e6<=c.paired_area_mm2&&area*1e6>0.99*c.paired_area_mm2,`${area*1e6} mm² against ${c.paired_area_mm2}`);
 assert.equal(f.pressure.length,c.vertices);assert.equal([...f.pressure].filter(x=>x>0).length,c.pressing_vertices);
 assert.ok(Math.abs(Math.max(...f.pressure)-c.max_pressure_pa)<=1e-6*c.max_pressure_pa);
 const o=F.contactOverlay(o2);assert.equal(o.indices.length/3,97);assert.equal(o.hi,o2.surface.contact_pressure_max.value);
 assert.deepEqual(F.contactPairChoices(o2),[],'one pair');
});
