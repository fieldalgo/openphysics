// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's friction coefficient and hyperelastic material model (F1): the setters of
// workspace-model3d-nonlinear.mjs, the documents they write, the frictional run record in a session, its surface.
// Pre-registered (fixed before implementation, 2026-12-20; never loosened):
//  K1  each setter (friction on the entry, on a pair, load factors on a contact, model type, C01 fraction, Ogden
//      terms) and its removal gives the document back byte for byte;
//  K2  I1: the setters alone, from the shipped examples, write the four documents of
//      studio_session_fixtures/model3d-friction-model-documents.json (canonical JSON, byte for byte), which the
//      route tests run (test_studio_friction_model3d.py); the tree rows show the coefficient and the model, the run
//      row names friction; R2: values outside the form are refused in named words;
//  K5  version 2 write → read → write digests equal for the friction record and the model records; the session
//      module without the friction row, standing in for the Studio of main 79eed8ce5, refuses the friction record
//      in its own words and reads the model records;
//  K6  the drawn surface of the friction record is its contact pressure and state per surface node.
// The friction, Mooney–Rivlin and Ogden record fixtures are the route's (test_studio_friction_model3d_fixtures.py).
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');const {pathToFileURL}=require('node:url');
const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
const EXAMPLES=path.join(__dirname,'..','..','examples','simcase');
let N,S,M;
before(async()=>{
 N=await import(STATIC+'workspace-model3d-nonlinear.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');
});
const read=(dir,name)=>JSON.parse(fs.readFileSync(path.join(dir,name),'utf8'));
const example=name=>read(EXAMPLES,`${name}.json`);
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const f32=b64=>new Float32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);
const text=d=>JSON.stringify(d);

test('K1: each setter and its removal gives the document back byte for byte',()=>{
 const c=example('contact_sphere_on_block'),h=example('hyperelastic_block_stretch');
 let d=N.setFriction(c,'0.5');assert.equal(d.physics.indent.friction_coefficient,0.5);
 assert.equal(text(N.setFriction(d,'')),text(c));
 d=N.setFriction(c,'0.3','ball');assert.equal(d.physics.indent.contact.ball.friction_coefficient,0.3);
 assert.equal(text(N.setFriction(d,'','ball')),text(c));
 const f=N.setFriction(c,'0.5'),l=N.setLoadFactors(f,'0.25 0.5 1');
 assert.deepEqual(l.physics.indent.load_factors,{values:[0.25,0.5,1]});
 assert.equal(text(N.removeLoadFactors(l)),text(f));
 for(const type of ['mooney_rivlin','ogden']){
  const m=N.setModel(h,type);assert.equal(m.physics.stretch.model.type,type);
  assert.equal(text(N.setModel(m,'neo_hookean')),text(h));
 }
 assert.equal(text(N.setModel(N.setC01Fraction(N.setModel(h,'mooney_rivlin'),'0.3'),'neo_hookean')),text(h));
 assert.equal(text(N.setModel(N.setOgdenTerms(N.setModel(h,'ogden'),'1:2, 0.5:3'),'neo_hookean')),text(h));
 assert.equal(N.setModel(h,'neo_hookean').physics.stretch.model,undefined);
});

test('K2 (I1): the setters write the documents the route tests run',()=>{
 const want=read(FIXTURES,'model3d-friction-model-documents.json');
 const a=N.setLoadFactors(N.setFriction(example('contact_sphere_on_block'),'0.5'),'0.25, 0.5, 0.75, 1, 0.5');
 const b=N.setFriction(a,'0.3','ball');
 const c=N.setC01Fraction(N.setModel(example('hyperelastic_block_stretch'),'mooney_rivlin'),'0.3');
 const d=N.setOgdenTerms(N.setModel(example('hyperelastic_block_stretch'),'ogden'),'1:1.3, 0.0019:5, -0.0159:-2');
 const got={friction:a,friction_pair:b,mooney_rivlin:c,ogden:d};
 for(const k of Object.keys(want)){
  const x=S.canonicalJson(got[k]),y=S.canonicalJson(want[k]);
  console.log(`I1 ${k}: ${sha(x)} ${sha(y)} equal ${x===y}`);
  assert.equal(x,y,k);
 }
});

test('K2: tree rows name the coefficient and the model; the run row names friction',()=>{
 const want=read(FIXTURES,'model3d-friction-model-documents.json');
 const rows=N.nonlinearRows(want.friction_pair);
 assert.deepEqual(rows.find(r=>r.key==='nl:friction').note,'0.5');
 assert.match(rows.find(r=>r.key==='nl:pair:ball').note,/^z1 · Rigid sphere · μ 0\.3$/);
 assert.equal(rows.find(r=>r.key==='nl:path').note,'(0.25, 0.5, 0.75, 1, 0.5)');
 assert.equal(N.nonlinearRows(want.mooney_rivlin).find(r=>r.key==='nl:model').note,'Mooney–Rivlin (C01 fraction 0.3)');
 assert.equal(N.nonlinearRows(want.ogden).find(r=>r.key==='nl:model').note,'Ogden (1:1.3, 0.0019:5, -0.0159:-2)');
 const tree=M.treeRows(want.friction,null,null,null,{runs:[read(FIXTURES,'model3d-friction-run-record.json')]});
 assert.equal(tree.at(-1).label,'Run 1 · Displacement (deformed) · contact pressure, stick and slip');
 assert.ok(N.markedNonlinearRows({run:{ok:false,path:'physics.indent.friction_coefficient'}}).has('nl:friction'));
 assert.ok(N.markedNonlinearRows({run:{ok:false,path:'physics.stretch.model.c01_fraction'}}).has('nl:model'));
});

test('K2 (R2): values outside the form are refused in named words',()=>{
 const c=example('contact_sphere_on_block'),h=example('hyperelastic_block_stretch');
 assert.throws(()=>N.setFriction(c,'-0.1'),{message:'A friction coefficient must not be negative.'});
 assert.throws(()=>N.setFriction(c,'high'),{message:'Enter the friction coefficient as a number, such as 0.3; high is not one.'});
 assert.throws(()=>N.setFriction(c,'0.3','nope'),{message:'No contact pair nope.'});
 assert.throws(()=>N.setLoadFactors(N.setFriction(c,'0.5'),'1, x'),{message:'x is not a finite number.'});
 assert.throws(()=>N.setModel(h,'yeoh'),{message:'A material model is Neo-Hookean, Mooney–Rivlin or Ogden.'});
 const mr=N.setModel(h,'mooney_rivlin'),og=N.setModel(h,'ogden');
 for(const bad of ['1.5','-0.1','','x'])assert.throws(()=>N.setC01Fraction(mr,bad),{message:'The C01 fraction is a number from 0 to 1.'});
 assert.throws(()=>N.setC01Fraction(og,'0.3'),{message:'Choose the Mooney–Rivlin model first.'});
 assert.throws(()=>N.setOgdenTerms(og,'1:-1.3'),{message:'1:-1.3: each Ogden term needs a nonzero exponent and weight × exponent > 0.'});
 assert.throws(()=>N.setOgdenTerms(og,'1:0'),{message:'1:0: each Ogden term needs a nonzero exponent and weight × exponent > 0.'});
 assert.throws(()=>N.setOgdenTerms(og,'1,2'),{message:'1 is not an Ogden term weight:exponent.'});
 assert.throws(()=>N.setOgdenTerms(og,Array(7).fill('1:2').join(',')),{message:'Give 1 to 6 Ogden terms as weight:exponent.'});
 assert.throws(()=>N.setOgdenTerms(mr,'1:2'),{message:'Choose the Ogden model first.'});
});

test('K5: version 2 digests; a Studio before this change refuses the friction record and reads the model records',async()=>{
 const records={friction:'model3d-friction-run-record.json',mooney_rivlin:'model3d-mooney-rivlin-run-record.json',ogden:'model3d-ogden-run-record.json'};
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const before=source.split('\n').filter(l=>!/^ \{kind:CONTACT_KIND,record:FRICTION_RECORD,/.test(l)&&!/^ \{kind:(DRIVEN|INDUCTION|PRESSURE|AMODES|MAGNETOSTATICS|EDDY|PIEZO_MODES|PIEZO_HARMONIC|TOPOLOGY|CONJUGATE|STOKES3D|NAVIER_STOKES3D|EXPLICIT|MOVING|MOISTURE|HYGROTHERMAL|PRESTRESSED|CELL_STIFFNESS|CELL_CONDUCTIVITY|THERMO_STEADY|THERMO_TRANSIENT|ROTATING)_KIND,|^ \/\/ (W1|M2|R12|C1|3D flow|X1|moving conductors|thermoelectric): /.test(l)).join('\n')
  .replace(/^ \{kind:HYPER_KIND,(.*)\},$/m,' {kind:HYPER_KIND,$1}]);')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(before,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,before);
  const Old=await import(pathToFileURL(file).href);
  for(const [k,name] of Object.entries(records)){
   const r=read(FIXTURES,name),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
   const again=S.writeModel3dSession(back.document,back.view,back.runs);
   console.log(`K5 ${k}: ${sha(t)} ${sha(again)} equal ${t===again}`);
   assert.equal(back.version,2);assert.equal(t,again);
   assert.equal(S.canonicalDigest(back.runs[0].values),S.canonicalDigest(r.values));
   // post hoc (added with the error injection X4, stricter): the documents read back are the ones saved, model and
   // friction keys included
   assert.equal(S.canonicalJson(back.document),S.canonicalJson(r.document));
   assert.equal(S.canonicalJson(back.runs[0].document),S.canonicalJson(r.document));
   if(k==='friction')assert.throws(()=>Old.readModel3dSession(JSON.parse(t)),{message:/^Run 1 of the model3d session is not a .* or mechanics-hyperelasticity3d-run-v1 record\.$/});
   else assert.equal(Old.readModel3dSession(JSON.parse(t)).runs[0].values.model.type,k);
  }
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('K6: the friction record draws its contact pressure and state per surface node; steps are its load factors',()=>{
 const r=read(FIXTURES,'model3d-friction-run-record.json'),s=r.surface;
 for(const field of ['contact_pressure','contact_state']){
  const out=N.nonlinearSurface(r,field);
  assert.deepEqual([...f32(out.temperature)],[...f32(s[field])],field);
 }
 assert.equal(N.unitWords(N.quantityOf(r,'contact_state')),'1 (dimensionless)');
 assert.equal(N.quantityOf(r,'tangential_traction').unit,'Pa');assert.equal(N.quantityOf(r,'slip').unit,'m');
 assert.equal(N.lastStep(r),r.values.steps.length);assert.equal(N.isSteppedRecord(r),true);
 assert.equal(N.fieldAtStep(r,'stress_xx',1),true);                        // every field at every load factor
 assert.equal(N.nonlinearSurface(r,'contact_state',{step:1}),null);       // another step needs a held run
 assert.equal(N.stepRows(r.values,r.result).length,r.values.steps.length);
 // post hoc (the first browser run showed "Load factor NaN" in the step menu): every step's load factor is a number
 assert.deepEqual(r.values.steps.map(N.stepFactor),[0.25,0.5,0.75,1]);
 assert.ok([read(FIXTURES,'model3d-plasticity-run-record.json'),read(FIXTURES,'model3d-mooney-rivlin-run-record.json')]
  .every(x=>x.values.steps.every(s=>Number.isFinite(N.stepFactor(s)))));
 assert.ok(N.nonlinearValueRows(r.values,r.document,r.result).some(([k])=>k.startsWith('Stick / slip nodes')));
});
