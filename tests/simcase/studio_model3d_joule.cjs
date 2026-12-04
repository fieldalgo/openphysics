// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Electric currents (J1): the model (workspace-model3d-joule.mjs), a Joule run's
// quantities (workspace-model3d-fields.mjs), session version 2 with the Joule record and Compare's pair
// rule (workspace-model3d-compare.mjs).
// Pre-registered (Studio 3D physics draft §5; never loosened): JH6's tree marks (reader refusals at their
// path from the check; mesh-time refusals after the failed run, in the tree's labels); PX7's pair rule
// (cells of a Joule pair from /values; the mixed-pair words). Also: the switch rules and their notices
// (A7), Ground as 0 V (A2), the record's two approved fields and the Joule heat density from a held run
// only (A4), and session version 2 holding the Joule document and record with digests equal.
// model3d-joule-run-record.json is the /record of card 2 as joule.steady3d (1 V between z0 and z1;
// tests/simcase/test_joule_steady3d.py's card2()) through POST /api/model3d/run, run id h3d-00000000b001.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let J,F,S,M,R,C,T;
before(async()=>{
 J=await import(STATIC+'workspace-model3d-joule.mjs');F=await import(STATIC+'workspace-model3d-fields.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');M=await import(STATIC+'workspace-model3d.mjs');
 R=await import(STATIC+'workspace-model3d-recovery.mjs');C=await import(STATIC+'workspace-model3d-compare.mjs');
 T=await import(STATIC+'workspace-model3d-transient.mjs');
});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const fixture=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const joule=()=>fixture('model3d-joule-run-record.json');
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const throwsWords=(fn,words)=>assert.throws(fn,{message:words});
// copy the bytes out first: a small Buffer is a view into Node's shared pool, so its .buffer is the pool
const f32=b64=>new Float32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);

test('A7: Electric currents in and out are one edit each, with their notices; no time-dependent Joule yet',()=>{
 const doc=card(),add=J.addElectricCurrents(doc);
 assert.equal(add.notice,'Heat sources removed; a Joule run is heated by its current only. Undo restores them.');
 assert.equal(add.doc.physics.heat.type,'joule.steady3d');
 assert.equal(add.doc.physics.heat.heat_source_density,undefined);
 const back=J.removeElectricCurrents(add.doc);
 assert.equal(back.notice,'Electric settings removed; Undo restores them.');
 const {heat_source_density:_,...rest}=doc.physics.heat;
 assert.deepEqual(back.doc.physics.heat,rest);
 throwsWords(()=>T.switchStudy(add.doc,'transient'),'Time-dependent Joule heating comes later; remove Electric currents first.');
 throwsWords(()=>J.addElectricCurrents(T.switchStudy(doc,'transient').doc),'Time-dependent Joule heating comes later; set Study 1 to Steady first.');
});

test('A2: a 0 V fixed potential is a Ground; labels are numbered in document order within each group',()=>{
 let doc=J.addElectricCurrents(card()).doc;
 doc=J.setPotential(doc,'z1','1');doc=J.addGround(doc,'z0');doc=J.setPotential(doc,'x0','2 V');
 assert.deepEqual(doc.physics.heat.prescribed_electric_potential,{z1:'1 V',z0:'0 V',x0:'2 V'});
 assert.deepEqual(J.terminalLabels(doc),{z1:'Fixed potential 1',z0:'Ground 1',x0:'Fixed potential 2'});
 assert.deepEqual(J.terminalLabels(J.setPotential(doc,'z0','0.5')),{z1:'Fixed potential 1',z0:'Fixed potential 2',x0:'Fixed potential 3'});
 const rows=M.treeRows(doc),keys=rows.map(r=>r.key);
 for(const k of ['elec','elec:sigma','elec:fixed:z1','elec:fixed:z0','elec:fixed:x0','elec:insulating','mph','mph:heating'])assert.ok(keys.includes(k),k);
 assert.equal(rows.find(r=>r.key==='elec:fixed:z0').label,'Ground 1');
 assert.equal(rows.find(r=>r.key==='mph:heating').note,'Electric currents → Heat transfer (J·E, per tetrahedron)');
 assert.equal(J.setElectricalConductivity(doc,'Cu','6e7').materials.Cu.electrical_conductivity,'6e7 S/m');
});

test('JH6 (tree): reader refusals marked at their path, mesh-time refusals after the failed run',()=>{
 let doc=J.addGround(J.setPotential(J.addElectricCurrents(card()).doc,'z1','1'),'z0');
 const mark=(check,failure)=>J.jouleRows(doc,check,failure).filter(r=>r.problem).map(r=>r.key).sort();
 const run=(words,path)=>({run:{ok:false,refused:words,code:'E-CONTRACT',path},mesh:{ok:true}});
 assert.deepEqual(mark(run('Fixed potential needs an outer face; via.z1 is inside.','physics.heat.prescribed_electric_potential.z1'),null),['elec:fixed:z1']);
 assert.deepEqual(mark(run('Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value).','materials.SiO2.electrical_conductivity'),null),['elec:sigma']);
 assert.deepEqual(mark(null,{document:doc,message:'Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch.'}),['elec:fixed:z0','elec:fixed:z1']);
 assert.deepEqual(mark(null,{document:doc,message:"The connected group of regions via has no fixed potential."}),['elec']);
});

test('A4: the record keeps V per node and |J| per triangle; the Joule heat density needs a held run',()=>{
 const r=joule(),n=r.surface.counts;
 assert.equal(f32(r.surface.electric_potential).length,n.vertices);
 assert.equal(f32(r.surface.current_density_magnitude).length,n.triangles);
 const v=F.fieldSurface(r,'electric_potential');
 assert.deepEqual([v.temperature_min,v.temperature_max],[{value:0,unit:'V'},{value:1,unit:'V'}]);
 const j=F.fieldSurface(r,'current_density_magnitude');
 assert.equal(j.counts.vertices,3*n.triangles);
 const per=f32(j.temperature),tri=f32(r.surface.current_density_magnitude);
 for(const t of [0,17,n.triangles-1])for(let k=0;k<3;k++)assert.equal(per[3*t+k],tri[t]);
 assert.equal(F.fieldSurface(r,'joule_power_density'),null);
 assert.equal(F.NO_JOULE_MAP,'Recompute this run to show its Joule heat density.');
 assert.equal(F.fieldSurface(r,'temperature'),r.surface);
});

test('the values table of a Joule run: currents by terminal label, R and the powers from /values',()=>{
 const r=joule(),rows=Object.fromEntries(F.jouleRows(r.values,r.document));
 const sig=x=>Number(Number(x).toPrecision(6));
 assert.equal(rows['Current into Fixed potential 1 (z0)'],`${sig(r.values.inward_current.z0.value)} A`);
 assert.equal(rows['Current into Ground 1 (z1)'],`${sig(r.values.inward_current.z1.value)} A`);
 assert.equal(rows.Resistance,`${sig(r.values.resistance.value)} Ω`);
 assert.equal(rows['Joule power'],`${sig(r.values.joule_power.value)} W`);
});

test('PX7 (pair rule): Joule pairs add currents, R and power; mixed pairs are refused in words',()=>{
 const heat=fixture('model3d-run-record.json'),tr=fixture('model3d-transient-run-record.json'),a=joule(),b=joule();
 b.values=JSON.parse(JSON.stringify(b.values));b.values.joule_power.value*=2;
 assert.equal(C.pairProblem([a,b],0,1),null);
 const rows=C.jouleCompareRows(a,b),sig=x=>Number(Number(x).toPrecision(6));
 assert.deepEqual(rows.find(r=>r[0]==='Joule power'),['Joule power',`${sig(a.values.joule_power.value)} W`,`${sig(b.values.joule_power.value)} W`,`${sig(a.values.joule_power.value)} W`]);
 assert.ok(rows.some(r=>r[0]==='Current into z0')&&rows.some(r=>r[0]==='Resistance'));
 assert.equal(C.pairProblem([heat,tr],0,1),'Compare takes two runs of one study type; Run 2 is time dependent, Run 1 is steady.');
 assert.equal(C.pairProblem([heat,a],0,1),'Compare takes two runs of one kind; Run 2 is Joule heating, Run 1 is heat transfer.');
 assert.equal(C.pairProblem([tr,tr],0,1),'Compare of two time-dependent runs comes later.');
 assert.equal(C.pairProblem([heat,heat],0,1),null);
});

test('session version 2 holds the Joule document and record; Save and Open give equal digests; v1 refuses them',()=>{
 const r=joule();
 for(const runs of [[],[r],[R.valuesOnlyRecord(r)],[fixture('model3d-run-record.json'),r]]){
  const text=S.writeModel3dSession(r.document,null,runs),parsed=JSON.parse(text);
  assert.equal(parsed.version,2);
  const read=S.readModel3dSession(parsed);
  assert.equal(sha(S.writeModel3dSession(read.document,read.view,read.runs)),sha(text));
 }
 throwsWords(()=>S.readModel3dSession({format:'openphysics-studio-session',version:1,application:'model3d',document:r.document}),
  'A version 1 model3d session holds no joule.steady3d document.');
 throwsWords(()=>S.readModel3dSession({format:'openphysics-studio-session',version:1,application:'model3d',document:card(),runs:[r]}),
  'Run 1 of the model3d session is not a thermal-steady3d-run-v1 record.');
 assert.equal(JSON.parse(S.writeModel3dSession(card(),null,[fixture('model3d-run-record.json')])).version,1);
 const v=R.valuesOnlyRecord(r);assert.equal(v.maps,'not kept');assert.equal(v.surface,undefined);
 assert.equal(M.keptRunFor(r.document,[r]),0);
});
