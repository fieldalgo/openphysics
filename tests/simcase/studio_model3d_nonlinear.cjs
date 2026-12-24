// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Contact, Plasticity and Large deformation (N1): the model (workspace-model3d-nonlinear.mjs),
// a run's surface and values at its load steps, session version 2 with its record, recovery and the word tables.
// Pre-registered (fixed before implementation; never loosened): K1 (each kind in and out gives the document back
// byte for byte), K2 (the setters write the engine's keys; a value outside the form is refused in named words),
// K5 (session version 2: write → read → write digests equal; a Studio before this change refuses the file in
// its own words), K6 (the drawn surface is the record's arrays), K9 (English and Korean word tables with equal
// key sets, every Korean entry with Hangul unless only symbols or units).
// The three record fixtures are the /record of the documents of studio_nonlinear3d_fixtures.py through
// POST /api/model3d/run; test_studio_nonlinear3d_fixtures.py checks they are the route's records.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');const {pathToFileURL}=require('node:url');
const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let N,S,C,R,M,F;
before(async()=>{
 N=await import(STATIC+'workspace-model3d-nonlinear.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 C=await import(STATIC+'workspace-model3d-compare.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');F=await import(STATIC+'workspace-model3d-fields.mjs');
});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const geometryOnly=()=>{const d=card();delete d.physics;return d;};
const fixture=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const RECORDS={contact:'model3d-contact-run-record.json',plasticity:'model3d-plasticity-run-record.json',
 hyper:'model3d-hyperelasticity-run-record.json'};
const record=kind=>fixture(RECORDS[kind]);
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const f32=b64=>new Float32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);
const u32=b64=>new Uint32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);

test('K1: each kind in and out gives the document back byte for byte, at physics.solid',()=>{
 for(const [add,entry] of [[N.addContact,{type:'mechanics.contact3d',supports:{},contact:{}}],
  [N.addPlasticity,{type:'mechanics.plasticity3d',supports:{},load_factors:[1]}],
  [N.addLargeDeformation,{type:'mechanics.hyperelasticity3d',supports:{},load_steps:10}]]){
  const doc=geometryOnly(),{doc:added,notice}=add(doc);
  assert.equal(notice,null);assert.deepEqual(added.physics,{solid:entry});
  const {doc:back,notice:gone}=N.removeNonlinear(added);
  assert.equal(JSON.stringify(back),JSON.stringify(doc));
  assert.match(gone,/ settings removed; Undo restores them\.$/);
  assert.equal(add(added).doc,added);                 // already of the kind: the same document
 }
 const heat=card(),c=N.addContact(heat);
 assert.equal(c.notice,'Heat transfer settings removed; Undo restores them.');
 assert.equal(N.addPlasticity(c.doc).notice,'Contact settings removed; Undo restores them.');
 assert.equal(JSON.stringify(N.removeNonlinear(c.doc).doc.geometry),JSON.stringify(heat.geometry));
});

test('K2: the setters write the engine keys; values outside the form are refused in named words',()=>{
 let d=N.addContact(geometryOnly()).doc;
 d=N.setSupport(d,'z0','fixed');d=N.setPrescribedDisplacement(d,'x1',{x:'0.2 mm',y:'',z:'-1e-3 m'});
 d=N.setContactPair(d,'face',{slave:'upper.z0',master:'lower.z1'});
 d=N.setContactPair(d,'top',{slave:'z1',plane:{point:['0 mm','0 mm','4 mm'],normal:['0','0','-1'],displacement:['0 mm','0 mm','-0.004 mm']}});
 assert.deepEqual(d.physics.solid,{type:'mechanics.contact3d',supports:{z0:'fixed'},contact:{
  face:{slave:'upper.z0',master:'lower.z1'},
  top:{slave:'z1',rigid_plane:{point:['0 mm','0 mm','4 mm'],normal:[0,0,-1],displacement:['0 mm','0 mm','-0.004 mm']}}},
  prescribed_displacement:{x1:{x:'0.2 mm',z:'-1e-3 m'}}});
 assert.throws(()=>N.setContactPair(d,'self',{slave:'z1',master:'z1'}),{message:'The master is the slave; self contact is not supported.'});
 assert.throws(()=>N.setContactPair(d,'p',{slave:'z1',plane:{point:['0 mm','0 mm','0 mm'],normal:['0','0','0']}}),{message:'The normal must not be zero.'});
 assert.throws(()=>N.setContactPair(d,'1x',{slave:'z1',master:'z0'}),{message:'A contact pair is named by a word: letters, digits and _, not starting with a digit.'});
 assert.throws(()=>N.setPrescribedDisplacement(d,'x1',{x:'2 K'}),{message:'K is not a unit of the x displacement (mm, m, um, nm, pm, in, mil).'});
 assert.throws(()=>N.setPrescribedDisplacement(d,'x1',{}),{message:'Give at least one of x, y and z.'});
 assert.throws(()=>N.setPrescribedDisplacement(d,'z0',{x:'1 mm'}),{message:'z0 also has a support; give that boundary one entry.'});
 assert.throws(()=>N.setSupport(d,'z0','pinned'),{message:'A support is Fixed or Roller.'});
 // F1: a contact takes load factors once it has a friction coefficient
 assert.throws(()=>N.setLoadFactors(d,'1'),{message:'Set a friction coefficient first: a frictionless contact is one solve and takes no load factors.'});
 d=N.removeContactPair(N.removePrescribedDisplacement(d,'x1'),'face');
 assert.deepEqual(Object.keys(d.physics.solid.contact),['top']);assert.ok(!('prescribed_displacement' in d.physics.solid));

 let p=N.addPlasticity(card()).doc;
 p=N.setLoadFactors(p,'0.25, 0.5 1 0.5 0 -0.5');
 // F1 (post hoc fix): a tagged array; the plain list this setter wrote before is refused by the reader beyond 3 numbers
 assert.deepEqual(p.physics.solid.load_factors,{values:[0.25,0.5,1,0.5,0,-0.5]});
 p=N.setPlasticProperty(p,'Cu','yield_stress','70 MPa');p=N.setPlasticProperty(p,'Cu','isotropic_hardening_modulus','1 GPa');
 assert.equal(p.materials.Cu.yield_stress,'70 MPa');assert.equal(p.materials.Cu.isotropic_hardening_modulus,'1 GPa');
 assert.ok(!('isotropic_hardening_modulus' in N.setPlasticProperty(p,'Cu','isotropic_hardening_modulus','').materials.Cu));
 assert.throws(()=>N.setPlasticProperty(p,'Cu','yield_stress','0 MPa'),{message:'A yield stress must be positive.'});
 assert.throws(()=>N.setPlasticProperty(p,'Cu','kinematic_hardening_modulus','-1 GPa'),{message:'A hardening modulus must not be negative.'});
 assert.throws(()=>N.setLoadFactors(p,'1, x'),{message:'x is not a finite number.'});
 assert.throws(()=>N.setLoadFactors(p,''),{message:'Give 1 to 200 load factors.'});

 let h=N.addLargeDeformation(card()).doc;
 h=N.setLoadFactors(h,'0.5, 0.8, 1');assert.deepEqual(h.physics.solid.load_factors,{values:[0.5,0.8,1]});assert.ok(!('load_steps' in h.physics.solid));
 assert.throws(()=>N.setLoadFactors(h,'0.5, 0.4, 1'),{message:'The load factors must increase from above 0 and end at 1.'});
 h=N.setLoadSteps(h,'20');assert.equal(h.physics.solid.load_steps,20);assert.ok(!('load_factors' in h.physics.solid));
 assert.throws(()=>N.setLoadSteps(h,'0'),{message:'Give 1 to 200 load steps.'});
 assert.throws(()=>N.setLoadSteps(h,'2.5'),{message:'Give 1 to 200 load steps.'});
});

test('K2: the tree rows of each kind; a missing yield stress is named; the run row names the kind',()=>{
 let p=N.addPlasticity(card()).doc;
 const rows=N.nonlinearRows(p);
 assert.equal(rows[0].label,'Plasticity (3D)');assert.equal(rows[0].problem,true);
 assert.match(rows[1].note,/^from Materials \(E, ν, σy, hardening\); not set for /);
 p=N.setPrescribedDisplacement(N.setSupport(p,'z0','fixed'),'z1',{z:'0.01 mm'});
 assert.deepEqual(N.nonlinearRows(p).map(r=>r.key),['solid','solid:material','solid:support:z0','nl:prescribed:z1','nl:path']);
 const tree=M.treeRows(p,null,null,null,{runs:[record('plasticity')]});
 assert.ok(!tree.some(r=>r.key==='heat'),'no Heat transfer row beside Plasticity');
 assert.equal(tree.at(-1).label,'Run 1 · Displacement (deformed) · equivalent plastic strain');
 const c=N.addContact(geometryOnly()).doc;
 assert.deepEqual(N.nonlinearRows(c).map(r=>[r.key,r.note]).slice(-2),[['nl:pair','not set: add a contact pair'],['nl:friction','frictionless']]);   // F1: the friction row
 assert.ok(N.markedNonlinearRows({run:{ok:false,path:'physics.solid.contact.ball.rigid_sphere'}}).has('nl:pair:ball'));
 assert.ok(N.markedNonlinearRows({run:{ok:false,path:'materials.steel.yield_stress'}}).has('solid:material'));
});

test('the tree of another plastic model names its own keys, its model and its load cases',()=>{
 const example=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'..','..','examples','simcase',`${name}.json`),'utf8'));
 const note=(rows,key)=>rows.find(r=>r.key===key)?.note;
 const soil=N.nonlinearRows(example('plasticity_soil_triaxial'));
 assert.match(note(soil,'solid:material'),/^from Materials \(E, ν, friction and dilation angle, cohesion\)$/);
 assert.equal(note(soil,'nl:model'),'Drucker–Prager (soil, rock, concrete)');
 assert.ok(soil.some(r=>r.label==='Load cases'));assert.ok(!soil.some(r=>r.label==='Load steps'));
 assert.ok(soil.some(r=>r.key.startsWith('nl:prescribed:')));
 const metal=N.nonlinearRows(example('plasticity_chaboche_cycle'));
 assert.match(note(metal,'solid:material'),/^from Materials \(E, ν, σy, back stresses\)$/);assert.equal(note(metal,'nl:model'),'Chaboche (cyclic metal)');
 const cases=N.nonlinearRows(example('plasticity_load_cases'));
 assert.ok(!cases.some(r=>r.key==='nl:model'));assert.ok(cases.some(r=>r.label==='Load cases'));
 const missing=example('plasticity_soil_triaxial');for(const m of Object.values(missing.materials))delete m.cohesion;
 assert.match(note(N.nonlinearRows(missing),'solid:material'),/; not set for /);
});

test('K5: session version 2 with each kind\'s document and record; write → read → write digests equal',()=>{
 for(const kind of Object.keys(RECORDS)){
  const r=record(kind),doc=r.document;
  assert.equal(S.sessionVersion(doc,[r]),2);
  const text=S.writeModel3dSession(doc,null,[r]),read=S.readModel3dSession(JSON.parse(text));
  const again=S.writeModel3dSession(read.document,read.view,read.runs);
  console.log(`K5 ${kind}: ${sha(text)} ${sha(again)} equal ${text===again}`);
  assert.equal(read.version,2);assert.equal(text,again);
  assert.equal(S.documentDigest(read.document),S.documentDigest(doc));
  assert.equal(S.canonicalDigest(read.runs[0].values),S.canonicalDigest(r.values));
  assert.throws(()=>S.readModel3dSession({...JSON.parse(text),version:1}),{message:`A version 1 model3d session holds no ${doc.physics.solid.type} document.`});
  const bad=structuredClone(r);delete bad.surface[N.KIND_FIELD[r.result]];
  assert.throws(()=>S.writeModel3dSession(doc,null,[bad]),/^Error: Run 1 of the 3D model is not a /);
  const v=R.valuesOnlyRecord(r);
  assert.equal(v.maps,'not kept');assert.ok(S.isRecord(v,2));
  assert.equal(v.counts.surface_nodes,f32(r.surface.positions).length/3);
 }
});

test('K5: a Studio before this change refuses each kind\'s file in its own words',async()=>{
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const before=source.split('\n').filter(l=>!/^ \{kind:(CONTACT|PLASTIC|HYPER)_KIND,/.test(l)&&!/^ \{kind:(DRIVEN|INDUCTION|PRESSURE|AMODES|MAGNETOSTATICS|EDDY|PIEZO_MODES|PIEZO_HARMONIC|TOPOLOGY|CONJUGATE|STOKES3D|NAVIER_STOKES3D|EXPLICIT|MOVING|MOISTURE|HYGROTHERMAL|PRESTRESSED|CELL_STIFFNESS|CELL_CONDUCTIVITY|THERMO_STEADY|THERMO_TRANSIENT|ROTATING)_KIND,|^ \/\/ (W1|M2|R12|C1|3D flow|X1|moving conductors|thermoelectric): |record:HEX_|^ \/\/ on hexahedra: /.test(l)).join('\n')
  .replace(/^ \{kind:MODES_KIND,(.*)\},$/m,' {kind:MODES_KIND,$1}]);')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(before,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,before);
  const Old=await import(pathToFileURL(file).href);
  for(const kind of Object.keys(RECORDS)){
   const r=record(kind),text=S.writeModel3dSession(r.document,null,[r]);
   assert.throws(()=>Old.readModel3dSession(JSON.parse(text)),{message:`This model3d session holds a ${r.document.physics.solid.type} document, which this Studio does not run; `+
    'it runs thermal.steady3d, thermal.transient3d, joule.steady3d, mechanics.thermoelastic3d, mechanics.elasticity3d and mechanics.modes3d documents.'});
  }
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('K6: the drawn surface is the record\'s arrays: u, the von Mises stress and the kind\'s own field',()=>{
 for(const kind of Object.keys(RECORDS)){
  const r=record(kind),s=r.surface,u=f32(s.displacement),ix=u32(s.indices),own=N.KIND_FIELD[r.result],n=u.length/3;
  const mag=N.nonlinearSurface(r,'displacement_magnitude');
  const drawn=f32(mag.temperature);
  for(let i=0;i<n;i++)assert.equal(drawn[i],Math.fround(Math.hypot(u[3*i],u[3*i+1],u[3*i+2])));
  assert.equal(mag.temperature_min.unit,'m');
  for(const field of ['von_mises_stress',own]){
   const q=N.quantityOf(r,field),out=N.nonlinearSurface(r,field),values=f32(s[field]),shown=f32(out.temperature);
   if(q.where==='triangles'){assert.equal(shown.length,3*ix.length/3);for(let t=0;t<ix.length/3;t++)for(let j=0;j<3;j++)assert.equal(shown[3*t+j],values[t]);}
   else assert.deepEqual([...shown],[...values]);
   assert.equal(out.temperature_max.unit,q.unit);
  }
  assert.equal(N.unitWords(N.quantityOf(r,own)),r.result==='mechanics-contact3d-run-v1'?'Pa':'1 (dimensionless)');
  if(N.isSteppedRecord(r)){
   const last=N.lastStep(r);assert.equal(last,r.values.steps.length);
   assert.equal(N.nonlinearSurface(r,'displacement_magnitude',{step:1}),null);       // another step needs a held run
   assert.equal(N.fieldAtStep(r,'stress_xx',1),false);assert.equal(N.fieldAtStep(r,'displacement_x',1),true);
   assert.equal(N.stepRows(r.values,r.result).length,last);
  }
  assert.deepEqual(F.quantitiesOf(r).map(q=>q.field),N.quantitiesOf(r).map(q=>q.field));
  assert.ok(N.nonlinearValueRows(r.values,r.document,r.result).length>3);
 }
});

test('K8: Compare takes a pair of one nonlinear kind and refuses a mixed pair',()=>{
 const a=record('plasticity'),b=record('hyper');
 assert.equal(C.pairProblem([a,a],0,1),null);
 assert.notEqual(C.pairProblem([a,b],0,1),null);
 assert.ok(N.nonlinearCompareRows(a,a).every(row=>row[3]==='—'||/^0 /.test(row[3])));
});

test('K9: the English and Korean word tables have equal key sets, every Korean word translated',()=>{
 const en=N.STRINGS.en,ko=N.STRINGS.ko;
 assert.deepEqual(Object.keys(ko).sort(),Object.keys(en).sort());
 for(const [k,v] of Object.entries(ko)){
  assert.ok(typeof v==='string'&&v.length>0,k);
  const onlySymbols=!/[A-Za-z]/.test(en[k].replace(/\b(von Mises|J|E|ν|σy)\b/g,''));
  assert.ok(onlySymbols||/[\uAC00-\uD7A3]/.test(v),`${k}: ${v}`);
 }
});
