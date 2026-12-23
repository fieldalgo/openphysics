// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Solid mechanics (S1): the model (workspace-model3d-stress.mjs), a thermal stress run's
// fields, deformed surface and values, session version 2 with the stress record, recovery and Compare's
// pair rule (workspace-model3d-compare.mjs).
// Pre-registered (Studio 3D physics draft §3.4, accepted 2026-11-29; never loosened): B6-B8 (one entry at
// physics.heat, stress free at 300 K written explicitly, a transient study refused both ways), B9-B11
// (the record's two surface fields, the stress components from a held run only, the deformation scale
// and its words), PX4's half here (session version 2 with the stress document and record: digests equal
// after write -> read -> write), PX7's pair rule (a stress pair's cells from /values; the mixed-pair words).
// model3d-stress-run-record.json is the /record of Studio's card 1 with Solid mechanics
// (tests/simcase/test_studio_stress3d.py's stress_card()) through POST /api/model3d/run, run id h3d-00000000c001.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let X,S,M,R,C,T,J,F;
before(async()=>{
 X=await import(STATIC+'workspace-model3d-stress.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');
 C=await import(STATIC+'workspace-model3d-compare.mjs');T=await import(STATIC+'workspace-model3d-transient.mjs');
 J=await import(STATIC+'workspace-model3d-joule.mjs');F=await import(STATIC+'workspace-model3d-fields.mjs');
});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const fixture=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const stress=()=>fixture('model3d-stress-run-record.json');
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const throwsWords=(fn,words)=>assert.throws(fn,{message:words});
// copy the bytes out first: a small Buffer is a view into Node's shared pool, so its .buffer is the pool
const f32=b64=>new Float32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);
const withSupports=doc=>X.setSupport(X.setSupport(X.setSupport(X.addSolidMechanics(doc),'z0','fixed'),'x0','roller'),'domain.y1','roller');

test('B6, B7: Solid mechanics in and out is one edit each; stress free at 300 K written; one entry at physics.heat',()=>{
 const doc=card(),add=X.addSolidMechanics(doc);
 assert.deepEqual(Object.keys(add.physics),['heat']);
 assert.equal(add.physics.heat.type,'mechanics.thermoelastic3d');
 assert.equal(add.physics.heat.stress_free_temperature,'300 K');
 assert.deepEqual(add.physics.heat.supports,{});
 assert.deepEqual(add.physics.heat.prescribed_temperature,doc.physics.heat.prescribed_temperature);
 assert.equal(X.addSolidMechanics(add),add);
 const back=X.removeSolidMechanics(withSupports(doc));
 assert.equal(back.notice,'Solid mechanics settings removed; Undo restores them.');
 assert.deepEqual(back.doc.physics.heat,doc.physics.heat);
 assert.deepEqual(M.heatOf(add),add.physics.heat);
});

test('B8: a transient study and Solid mechanics are refused both ways; Joule and Solid mechanics too',()=>{
 const words='Solid mechanics needs a steady study; thermal stress from transient heat is not in this release.';
 throwsWords(()=>X.addSolidMechanics(T.switchStudy(card(),'transient').doc),words);
 throwsWords(()=>T.switchStudy(X.addSolidMechanics(card()),'transient'),words);
 throwsWords(()=>X.addSolidMechanics(J.addElectricCurrents(card()).doc),'Solid mechanics with Electric currents is not in this release; remove Electric currents first.');
 throwsWords(()=>J.addElectricCurrents(X.addSolidMechanics(card())),'Electric currents with Solid mechanics is not in this release; remove Solid mechanics first.');
});

test('Supports: Fixed n and Roller n in document order; the tree rows, the roller normal, Free and Thermal expansion',()=>{
 const doc=withSupports(card());
 assert.deepEqual(doc.physics.heat.supports,{z0:'fixed',x0:'roller','domain.y1':'roller'});
 assert.deepEqual(X.supportLabels(doc),{z0:'Fixed 1',x0:'Roller 1','domain.y1':'Roller 2'});
 const rows=M.treeRows(doc),row=k=>rows.find(r=>r.key===k);
 for(const k of ['heat','mech','mech:material','mech:support:z0','mech:support:x0','mech:support:domain.y1','mech:free','mph','mph:expansion'])assert.ok(row(k),k);
 assert.equal(row('mech').label,'Solid mechanics (3D)');
 assert.equal(row('mech:support:z0').note,'z0 · all directions');
 assert.equal(row('mech:support:x0').note,'x0 · normal (x)');
 assert.equal(row('mech:support:domain.y1').note,'domain.y1 · normal (y)');
 assert.equal(row('mech:free').note,'every other outer face');
 assert.equal(row('mph:expansion').note,'Heat transfer → Solid mechanics (T) · stress-free 300 K');
 assert.equal(row('mech:material').note,'from Materials (E, ν, α); not set for Si, Si (top), SiO2, Cu');
 assert.equal(row('mech').problem,false);
 assert.equal(M.treeRows(X.addSolidMechanics(card())).find(r=>r.key==='mech').problem,true);   // no support yet
 const removed=X.removeSupport(doc,'x0');
 assert.deepEqual(X.supportLabels(removed),{z0:'Fixed 1','domain.y1':'Roller 1'});
});

test('Settings: E (Pa), ν in (−1, 0.5) in the draft words, α signed (1/K), the stress-free temperature',()=>{
 let doc=X.addSolidMechanics(card());
 doc=X.setYoungsModulus(doc,'Cu','120 GPa');doc=X.setYoungsModulus(doc,'Si','130e9');
 doc=X.setPoissonRatio(doc,'Cu','0.34');doc=X.setExpansionCoefficient(doc,'Cu','17 ppm/K');doc=X.setExpansionCoefficient(doc,'Si','-1e-7');
 assert.deepEqual([doc.materials.Cu.youngs_modulus,doc.materials.Si.youngs_modulus,doc.materials.Cu.poisson_ratio],['120 GPa','130e9 Pa',0.34]);
 assert.deepEqual([doc.materials.Cu.linear_expansion_coefficient,doc.materials.Si.linear_expansion_coefficient],['17 ppm/K','-1e-7 1/K']);
 for(const nu of ['0.5','-1','0.7','-1.5'])throwsWords(()=>X.setPoissonRatio(doc,'Cu',nu),'Poisson ratio must be between −1 and 0.5.');
 throwsWords(()=>X.setYoungsModulus(doc,'Cu','0 GPa'),"Young's modulus must be positive.");
 throwsWords(()=>X.setYoungsModulus(doc,'Cu','1 W'),"W is not a unit of Young's modulus (Pa, kPa, MPa, GPa, psi, ksi).");
 assert.equal(X.setStressFree(doc,'293.15').physics.heat.stress_free_temperature,'293.15 K');
 throwsWords(()=>X.setStressFree(doc,'0 K'),'The stress-free temperature must be between 1 K and 2000 K.');
});

test('Tree marks: a reader refusal at its path from the check; the rigid-motion refusal after the failed run',()=>{
 const doc=withSupports(card());
 const marks=(check,failure)=>X.stressRows(doc,check,failure).filter(r=>r.problem).map(r=>r.key).sort();
 assert.deepEqual(marks({run:{ok:false,path:'materials.Cu.linear_expansion_coefficient',refused:'Thermal expansion coefficient is missing for Cu.'}}),['mech:material']);
 assert.deepEqual(marks({run:{ok:false,path:'materials.Cu.poisson_ratio',refused:'Poisson ratio must be between −1 and 0.5.'}}),['mech:material']);
 const one='Supports leave Component 1 free to move or turn in 3 independent ways; fix one face, or add rollers on three faces, normal to x, y and z.';
 const body='Supports leave lid, a separate body of Component 1, free to move or turn in 6 independent ways; fix one of its faces, or add rollers on three of its faces, normal to x, y and z.';
 assert.deepEqual(marks({run:{ok:false,path:'physics.heat.supports',refused:one}}),['mech']);
 assert.deepEqual(marks({run:{ok:false,path:'physics.heat.supports.x0',refused:'a roller needs one plane face normal to x, y or z; x0 is not one'}}),['mech:support:x0']);
 for(const m of [one,body])assert.deepEqual(marks(null,{message:m,code:'E-CONTRACT'}),['mech']);
 assert.equal(X.isRigidRefusal('Supports leave stack3d free to move or turn in 3 independent ways; fix one face.'),false);   // the server names the component
});

test('B11: the deformation scale draws the largest displacement as 1 % of the domain diagonal, named in words',()=>{
 // a domain whose diagonal is 48.3 mm, the largest |u| 0.21 µm: scale 0.01 × 48.3e-3 / 0.21e-6 = 2300
 const rec={values:{maximum_displacement:{value:0.21e-6}},document:{geometry:{components:{c:{length_unit:'mm',domain:{xmin:0,xmax:48.3,ymin:0,ymax:0,zmin:0,zmax:0}}}}}};
 assert.deepEqual(X.deformation(rec),{scale:2300,text:'Deformation × 2,300: the largest displacement, 0.21 µm, drawn as 1 % of the domain diagonal.'});
 rec.values.maximum_displacement.value=0;
 assert.deepEqual(X.deformation(rec),{scale:0,text:'No displacement: the supports hold every node.'});
 // card 1's zmax is an expression, so the diagonal is the surface's bounding box (metres from origin_m)
 const r=stress(),d=X.deformation(r),p=f32(r.surface.positions),span=[0,1,2].map(a=>{let lo=Infinity,hi=-Infinity;
  for(let i=a;i<p.length;i+=3){lo=Math.min(lo,p[i]);hi=Math.max(hi,p[i]);}return hi-lo;});
 assert.equal(X.domainDiagonal(r.document),null);
 const diag=Math.hypot(...span);
 assert.ok(d.scale>0&&Math.abs(d.scale*r.values.maximum_displacement.value/(0.01*diag)-1)<0.05,d.text);
 console.log(`B11 card 1: ${d.text}`);
});

test('B9, B10: the record keeps u per surface node and the von Mises stress per triangle; σ components need a held run',()=>{
 const r=stress(),s=r.surface,n=s.counts.vertices,tri=s.counts.triangles,u=f32(s.displacement);
 assert.equal(u.length,3*n);assert.equal(f32(s.von_mises_stress).length,tri);
 const scale=X.deformation(r).scale,rest=f32(s.positions);
 const mag=X.stressSurface(r,'displacement_magnitude'),moved=f32(mag.positions),val=f32(mag.temperature);
 for(let k=0;k<rest.length;k++)assert.ok(Math.abs(moved[k]-(rest[k]+scale*u[k]))<=1e-6*Math.max(1,Math.abs(moved[k])));
 for(let i=0;i<n;i++)assert.ok(Math.abs(val[i]-Math.hypot(u[3*i],u[3*i+1],u[3*i+2]))<=1e-6*Math.max(val[i],1e-30));
 assert.deepEqual([...f32(mag.rest_positions)],[...rest]);
 const ux=f32(X.stressSurface(r,'displacement_x').temperature);for(let i=0;i<n;i++)assert.equal(ux[i],u[3*i]);
 const vm=X.stressSurface(r,'von_mises_stress'),each=f32(vm.temperature),per=f32(s.von_mises_stress);
 assert.equal(vm.counts.vertices,3*tri);for(let t=0;t<tri;t++)for(let j=0;j<3;j++)assert.equal(each[3*t+j],per[t]);
 assert.equal(X.stressSurface(r,'stress_xx'),null);
 assert.equal(X.recomputeText('stress_xx'),'Recompute this run to show σ_xx.');
 const live={values:Buffer.from(new Float32Array(tri).fill(5).buffer).toString('base64')};
 assert.equal(f32(X.stressSurface(r,'stress_xx',live).temperature)[0],5);
 assert.deepEqual(F.quantitiesOf(r).map(q=>q.field),X.QUANTITIES.map(q=>q.field));
});

test('The values rows: the largest |u| with its place, the largest von Mises per region, the reactions by label',()=>{
 const r=stress(),rows=Object.fromEntries(X.stressValueRows(r.values,r.document,'µm'));
 assert.ok(rows['Largest displacement |u|'].includes(' at ('));
 for(const region of Object.keys(r.values.maximum_von_mises_stress_by_region))assert.ok(rows[`Largest von Mises stress, ${region}`],region);
 assert.ok(rows['Reaction force, Fixed 1 (z0)'].endsWith(' N'));
 assert.equal(X.CORNER_NOTE,'Stress at a sharp corner grows as the mesh is refined; read it away from corners.');
});

test('PX4 (half): a session with the stress document and record is version 2; write → read → write digests equal',()=>{
 const r=stress(),doc=r.document;
 assert.equal(S.sessionVersion(doc,[]),2);assert.equal(S.sessionVersion(card(),[r]),2);assert.equal(S.sessionVersion(card(),[]),1);
 const text=S.writeModel3dSession(doc,null,[r]),read=S.readModel3dSession(JSON.parse(text));
 assert.equal(read.version,2);
 const again=S.writeModel3dSession(read.document,read.view,read.runs);
 console.log(`PX4 cjs: ${sha(text)} ${sha(again)} equal ${text===again}`);
 assert.equal(again,text);
 const bad={...r,surface:{...r.surface}};delete bad.surface.von_mises_stress;
 throwsWords(()=>S.writeModel3dSession(doc,null,[bad]),'Run 1 of the 3D model is not a thermal-steady3d-run-v1, thermal-transient3d-run-v1, joule-steady3d-run-v1, mechanics-thermoelastic3d-run-v1, mechanics-elasticity3d-run-v1, mechanics-modes3d-run-v1, mechanics-elasticity3d-hexahedra-run-v1, mechanics-modes3d-hexahedra-run-v1, mechanics-contact3d-run-v1, mechanics-plasticity3d-run-v1, mechanics-hyperelasticity3d-run-v1, mechanics-contact3d-friction-run-v1, mechanics-finite-strain-plasticity3d-run-v1, em-driven3d-run-v1, em-induction-heating3d-run-v1, acoustics-pressure3d-run-v1, acoustics-modes3d-run-v1, em-magnetostatics3d-run-v1, em-eddy-current3d-run-v1, piezoelectric-modes3d-run-v1, piezoelectric-harmonic3d-run-v1, mechanics-topology3d-run-v1, thermal-conjugate3d-run-v1, flow-stokes3d-run-v1, flow-navier-stokes3d-run-v1, em-moving-conductor3d-run-v1, mechanics-explicit-dynamics3d-run-v1, moisture-transient3d-run-v1, mechanics-hygrothermal3d-run-v1, mechanics-prestressed-modes3d-run-v1, mechanics-homogenization3d-run-v1, thermal-homogenization3d-run-v1, thermoelectric-steady3d-run-v1, thermoelectric-transient3d-run-v1 or mechanics-rotating-modes3d-run-v1 record.');
 throwsWords(()=>S.readModel3dSession({...JSON.parse(text),version:1}),'A version 1 model3d session holds no mechanics.thermoelastic3d document.');
});

test('Recovery: a stress record values-only, with its counts',()=>{
 const r=stress(),v=R.valuesOnlyRecord(r);
 assert.equal(v.maps,'not kept');assert.equal(v.surface,undefined);
 assert.deepEqual(v.counts,{surface_nodes:r.surface.counts.vertices,surface_triangles:r.surface.counts.triangles});
 assert.ok(S.isRecord(v,2));
});

test('PX7 (rule): a stress pair adds its rows; a mixed pair is refused in words',()=>{
 const a=stress(),b=JSON.parse(JSON.stringify(a));b.run='h3d-00000000c002';
 b.values.maximum_displacement.value*=2;
 const rows=C.stressCompareRows(a,b),row=Object.fromEntries(rows.map(r=>[r[0],r.slice(1)]));
 const u=a.values.maximum_displacement.value;
 assert.deepEqual(row['Largest displacement |u|'],[`${Number(u.toPrecision(6))} m`,`${Number((2*u).toPrecision(6))} m`,`${Number((2*u-u).toPrecision(6))} m`]);
 for(const k of Object.keys(a.values.reaction_force_by_support))assert.ok(row[`Reaction force z, ${k}`],k);
 const heat=fixture('model3d-run-record.json');
 assert.equal(C.pairProblem([heat,a],0,1),'Compare takes two runs of one kind; Run 2 is thermal stress, Run 1 is heat transfer.');
 assert.equal(C.pairProblem([a,b],0,1),null);
});
