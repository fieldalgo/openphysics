// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Structure (E1): the model (workspace-model3d-structure.mjs), a structure run's
// surface, values, compare rows, session version 2 with its record, recovery and the word tables.
// Pre-registered (fixed before implementation; never loosened): K1 (Structure in and out is one edit
// each, at physics.solid, no heat key), K2 (supports and loads write the engine's keys; a value outside
// the form is refused in the editor), K4 (switching keeps the geometry and materials byte for byte, with
// a note), K5 (session version 2: write → read → write digests equal; a Studio before this change refuses
// the file in its own words), K6 (the deformed surface and the values from the record), K8 (Compare:
// a structure pair's rows; a mixed pair refused in the guard's words), K9 (English and Korean word
// tables with equal key sets).
// model3d-elasticity-run-record.json is the /record of Studio's card 1 with Structure
// (studio_structure3d_fixtures.py) through POST /api/model3d/run, run id h3d-00000000e001;
// test_studio_structure3d_fixtures.py checks it is the route's record.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');const {pathToFileURL}=require('node:url');
const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let E,X,S,C,R,M,F;
before(async()=>{
 E=await import(STATIC+'workspace-model3d-structure.mjs');X=await import(STATIC+'workspace-model3d-stress.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');C=await import(STATIC+'workspace-model3d-compare.mjs');
 R=await import(STATIC+'workspace-model3d-recovery.mjs');M=await import(STATIC+'workspace-model3d.mjs');
 F=await import(STATIC+'workspace-model3d-fields.mjs');
});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const geometryOnly=()=>{const d=card();delete d.physics;return d;};
const fixture=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const record=()=>fixture('model3d-elasticity-run-record.json');
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const f32=b64=>new Float32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);
const keep=d=>JSON.stringify({geometry:d.geometry,materials:d.materials,mesh:d.mesh,name:d.name});

test('K1: Structure in and out is one edit each, at physics.solid, with no heat key',()=>{
 const doc=geometryOnly(),{doc:add,notice}=E.addStructure(doc);
 assert.equal(notice,null);
 assert.deepEqual(add.physics,{solid:{type:'mechanics.elasticity3d',supports:{}}});
 assert.ok(!('heat' in add.physics));
 const {doc:back}=E.removeSolid(add);
 assert.deepEqual(back,doc);
 assert.equal(JSON.stringify(back),JSON.stringify(doc));
 assert.equal(E.addStructure(add).doc,add);                       // already Structure: the same document
});

test('K2: supports and loads write the engine keys; values outside the form are refused in the editor',()=>{
 let d=E.addStructure(geometryOnly()).doc;
 d=E.setSolidSupport(d,'z0','fixed');d=E.setSolidSupport(d,'x0','roller');
 d=E.setTraction(d,'x1',['1 MPa','0','-2.5e5 Pa']);d=E.setGaugePressure(d,'z1','0.5 MPa');
 d=E.setBodyForce(d,['0','0','-77000 N/m^3']);
 assert.deepEqual(d.physics.solid,{type:'mechanics.elasticity3d',supports:{z0:'fixed',x0:'roller'},
  traction:{x1:['1 MPa','0 Pa','-2.5e5 Pa']},gauge_pressure:{z1:'0.5 MPa'},body_force_density:['0 N/m^3','0 N/m^3','-77000 N/m^3']});
 assert.throws(()=>E.setTraction(d,'x1',['1 K','0','0']),{message:'K is not a unit of a traction component (Pa, kPa, MPa, GPa, psi, ksi).'});
 assert.throws(()=>E.setTraction(d,'x1',['1 MPa','0']),{message:'A traction has three components: x, y and z.'});
 assert.throws(()=>E.setGaugePressure(d,'z1','high'),{message:'Enter a gauge pressure as a number and a unit such as 1 Pa.'});
 assert.throws(()=>E.setSolidSupport(d,'z0','pinned'),{message:'A support is Fixed or Roller.'});
 assert.throws(()=>E.setSolidSupport(d,'  ','fixed'),{message:'Enter the boundary name of the support.'});
 d=E.removeLoad(E.removeLoad(d,'traction','x1'),'gauge_pressure','z1');
 assert.ok(!('traction' in d.physics.solid)&&!('gauge_pressure' in d.physics.solid));
 d=E.removeSolidSupport(d,'x0');assert.deepEqual(d.physics.solid.supports,{z0:'fixed'});
 // E and ν come from the materials, as Solid mechanics writes them
 d=X.setPoissonRatio(X.setYoungsModulus(d,'Cu','120 GPa'),'Cu','0.34');
 assert.equal(d.materials.Cu.youngs_modulus,'120 GPa');assert.equal(d.materials.Cu.poisson_ratio,0.34);
 assert.throws(()=>X.setPoissonRatio(d,'Cu','0.5'),{message:'Poisson ratio must be between −1 and 0.5.'});
});

test('K2: the tree rows of Structure: material, supports, loads, Free; a missing E or ν is named',()=>{
 let d=E.addStructure(card()).doc;
 const empty=E.solidRows(d);
 assert.equal(empty[0].label,'Structure (3D)');assert.equal(empty[0].note,'not set: add a support');assert.equal(empty[0].problem,true);
 assert.match(empty[1].note,/^from Materials \(E, ν\); not set for /);
 d=E.setTraction(E.setSolidSupport(d,'z0','fixed'),'x1',['1 MPa','0 MPa','0 MPa']);
 const rows=E.solidRows(d);
 assert.deepEqual(rows.map(r=>r.key),['solid','solid:material','solid:support:z0','solid:traction:x1','solid:free']);
 assert.deepEqual(rows.map(r=>r.label),['Structure (3D)','Elastic material','Fixed 1','Traction 1','Free']);
 const tree=M.treeRows(d,null,null,null,{runs:[record()]});
 assert.ok(!tree.some(r=>r.key==='heat'),'no Heat transfer row beside Structure');
 assert.equal(tree.at(-1).label,'Run 1 · Displacement (deformed) · von Mises stress');
 const marks=E.markedSolidRows(d,{run:{ok:false,path:'materials.Cu.youngs_modulus'}});
 assert.ok(marks.has('solid:material'));
});

test('K4: switching among Heat, Structure and Natural frequencies keeps geometry and materials byte for byte',async()=>{
 const N=await import(STATIC+'workspace-model3d-modes.mjs');
 const heat=card(),before=keep(heat);
 const s=E.addStructure(heat);assert.equal(s.notice,'Heat transfer settings removed; Undo restores them.');
 assert.equal(keep(s.doc),before);
 const m=N.addModes(E.setSolidSupport(s.doc,'z0','fixed'));assert.equal(m.notice,'Structure settings removed; Undo restores them.');
 assert.equal(keep(m.doc),before);assert.deepEqual(m.doc.physics.solid.supports,{z0:'fixed'});   // the supports carry over
 const s2=E.addStructure(m.doc);assert.equal(s2.notice,'Natural frequency settings removed; Undo restores them.');
 const r=E.removeSolid(s2.doc);assert.equal(keep(r.doc),before);assert.ok(!('physics' in r.doc));
});

test('K5: session version 2 with the structure document and record; write → read → write digests equal',()=>{
 const r=record(),doc=r.document;
 assert.equal(S.sessionVersion(doc,[r]),2);
 const text=S.writeModel3dSession(doc,null,[r]),read=S.readModel3dSession(JSON.parse(text));
 assert.equal(read.version,2);
 const again=S.writeModel3dSession(read.document,read.view,read.runs);
 console.log(`K5 structure: ${sha(text)} ${sha(again)} equal ${text===again}`);
 assert.equal(text,again);
 assert.equal(S.documentDigest(read.document),S.documentDigest(doc));
 assert.equal(S.canonicalDigest(read.runs[0].values),S.canonicalDigest(r.values));
 assert.throws(()=>S.readModel3dSession({...JSON.parse(text),version:1}),{message:'A version 1 model3d session holds no mechanics.elasticity3d document.'});
 // a record without its surface fields is not a structure record
 const bad=structuredClone(r);delete bad.surface.von_mises_stress;
 assert.throws(()=>S.writeModel3dSession(doc,null,[bad]),/^Error: Run 1 of the 3D model is not a /);
});

test('K5: a Studio before this change refuses the structure file in its own words',async()=>{
 // the session module as it was before this change: the same module without the two new rows of its
 // kind table, its imports pointed at this checkout's static folder
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const before=source.split('\n').filter(l=>!/^ \{kind:(ELASTIC|MODES|CONTACT|PLASTIC|HYPER)_KIND,/.test(l)&&!/^ \{kind:(DRIVEN|INDUCTION|PRESSURE|AMODES|MAGNETOSTATICS|EDDY|PIEZO_MODES|PIEZO_HARMONIC|TOPOLOGY|CONJUGATE|STOKES3D|NAVIER_STOKES3D|EXPLICIT|MOVING|MOISTURE|HYGROTHERMAL|PRESTRESSED|CELL_STIFFNESS|CELL_CONDUCTIVITY|THERMO_STEADY|THERMO_TRANSIENT|ROTATING)_KIND,|^ \/\/ (W1|M2|R12|C1|3D flow|X1|moving conductors|thermoelectric): /.test(l)).join('\n')   // N1: and its three rows
  .replace(/^ \{kind:STRESS_KIND,(.*)\},$/m,' {kind:STRESS_KIND,$1}]);')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(before,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,before);
  const Old=await import(pathToFileURL(file).href);
  const text=S.writeModel3dSession(record().document,null,[record()]);
  assert.throws(()=>Old.readModel3dSession(JSON.parse(text)),{message:'This model3d session holds a mechanics.elasticity3d document, which this Studio does not run; '+
   'it runs thermal.steady3d, thermal.transient3d, joule.steady3d and mechanics.thermoelastic3d documents.'});
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('K5: recovery keeps a structure record values-only with its counts',()=>{
 const r=record(),v=R.valuesOnlyRecord(r);
 assert.equal(v.maps,'not kept');assert.ok(!('surface' in v));
 assert.equal(v.counts.surface_nodes,f32(r.surface.positions).length/3);
 assert.equal(v.counts.surface_triangles,Uint8Array.from(Buffer.from(r.surface.indices,'base64')).length/12);
 assert.ok(S.isRecord(v,2));
});

test('K6: the deformed surface and the values come from the record',()=>{
 const r=record(),s=r.surface,scale=E.deformation(r).scale;
 assert.ok(scale>0);
 const rest=f32(s.positions),u=f32(s.displacement),vm=f32(s.von_mises_stress);
 const mag=E.structureSurface(r,'displacement_magnitude');
 const pos=f32(mag.positions),val=f32(mag.temperature);
 for(let k=0;k<rest.length;k++)assert.equal(pos[k],Math.fround(rest[k]+scale*u[k]));
 for(let i=0;i<val.length;i++)assert.equal(val[i],Math.fround(Math.hypot(u[3*i],u[3*i+1],u[3*i+2])));
 assert.equal(mag.temperature_min.unit,'m');
 const v=E.structureSurface(r,'von_mises_stress');
 const per=f32(v.temperature);assert.equal(per.length,3*vm.length);
 for(let t=0;t<vm.length;t++)for(let j=0;j<3;j++)assert.equal(per[3*t+j],vm[t]);
 assert.equal(v.temperature_max.unit,'Pa');
 assert.equal(E.structureSurface(r,'temperature').field,'displacement_magnitude');   // no temperature
 assert.equal(E.structureSurface(r,'stress_xx'),null);                               // a held run answers it
 const rows=E.structureValueRows(r.values,r.document);
 assert.equal(rows[0][0],'Largest displacement |u|');
 assert.ok(rows.some(([k,v])=>k==='Strain energy'&&v===`${Number(r.values.strain_energy.value.toPrecision(6))} J`));
 assert.ok(rows.some(([k])=>k==='Reaction force, Fixed 1 (z0)'));
 assert.deepEqual(F.quantitiesOf(r).map(q=>q.field),E.QUANTITIES.map(q=>q.field));
 assert.ok(!E.QUANTITIES.some(q=>q.field==='temperature'));
});

test('K8: Compare: a structure pair, a structure and thermal stress pair refused in the guard words',()=>{
 const a=record(),b=structuredClone(a);b.run='h3d-00000000e002';b.values.strain_energy.value*=2;
 const rows=E.structureCompareRows(a,b);
 const se=rows.find(x=>x[0]==='Strain energy');
 assert.equal(se[3],`${Number((b.values.strain_energy.value-a.values.strain_energy.value).toPrecision(6))} J`);
 assert.equal(C.pairProblem([a,b],0,1),null);
 const stress={...structuredClone(a),result:'mechanics-thermoelastic3d-run-v1'};
 assert.equal(C.pairProblem([stress,a],0,1),'Compare takes two runs of one kind; Run 2 is structure, Run 1 is thermal stress.');
});

test('K9: the word tables have equal key sets in English and Korean, none empty',()=>{
 const en=Object.keys(E.STRINGS.en).sort(),ko=Object.keys(E.STRINGS.ko).sort();
 assert.deepEqual(ko,en);
 for(const lang of ['en','ko'])for(const [k,v] of Object.entries(E.STRINGS[lang]))assert.ok(typeof v==='string'&&v.length>0,`${lang}.${k}`);
 for(const k of en)assert.notEqual(E.STRINGS.ko[k],E.STRINGS.en[k],`ko.${k} is translated`);
});
