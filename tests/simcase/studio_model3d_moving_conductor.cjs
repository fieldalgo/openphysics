// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's moving conductors (em.moving_conductor3d) in workspace-model3d-wave.mjs: shown and run as the file
// writes them, the tree rows, the record in a session and its surfaces, the value rows and the words.
// Checks (S10 of the registration):
//  a  the session row opens the sphere and plate records written as files: version 2 write → read → write digests
//     equal; a Studio before this change refuses each session in its own words;
//  b  the drawn surface is the record's arrays for each field (each triangle's value at its corners), |B| first, with
//     the field's unit;
//  c  the value rows give each body's Lorentz force with its note, torque and loss, the conductor loss, the engine's
//     motion numbers and each warning as its code and the engine's text, whatever its code, with its acknowledgement;
//  d  the English and Korean words have equal key sets, every Korean entry with Hangul; the estimate line in edges
//     reads in Korean;
//  e  no setter writes a key of the kind: Add refuses the type, the tree rows are read-only and the document is kept.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');const {pathToFileURL}=require('node:url');
const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let V,S,M,K;
before(async()=>{
 V=await import(STATIC+'workspace-model3d-wave.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');K=await import(STATIC+'workspace-cad-ko.mjs');
});
const read=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const RECORDS=['model3d-moving-sphere-run-record.json','model3d-moving-plate-run-record.json'];
const FIELDS=['magnetic_flux_density_magnitude','current_density_magnitude','joule_power_density','speed','magnetic_peclet_number'];

test('a: version 2 digests; a Studio before this change refuses each session in its own words',async()=>{
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const old=source.split('\n').filter(l=>!/^ \{kind:MOVING_KIND,/.test(l)&&!/^ \/\/ moving conductors: /.test(l)).join('\n')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(old,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,old);
  const Old=await import(pathToFileURL(file).href);
  assert.equal(Old.MODEL3D_KINDS.length,S.MODEL3D_KINDS.length-1);
  for(const name of RECORDS){
   const r=read(name),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
   const again=S.writeModel3dSession(back.document,back.view,back.runs);
   console.log(`${name}: ${sha(t)} ${sha(again)} equal ${t===again}`);
   assert.equal(back.version,2);assert.equal(t,again);
   assert.equal(S.canonicalJson(back.document),S.canonicalJson(r.document));
   assert.equal(S.canonicalDigest(back.runs[0].values),S.canonicalDigest(r.values));
   assert.equal(S.canonicalDigest(back.runs[0].surface),S.canonicalDigest(r.surface));
   assert.throws(()=>Old.readModel3dSession(JSON.parse(t)),{message:/^This model3d session holds a em\.moving_conductor3d document, which this Studio does not run; it runs /});
  }
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('b: the drawn surface is the record\'s arrays for each field, with its unit',()=>{
 const units={magnetic_flux_density_magnitude:'T',current_density_magnitude:'A/m²',joule_power_density:'W/m³',speed:'m/s',magnetic_peclet_number:'1'};
 for(const name of RECORDS){
  const r=read(name);
  assert.deepEqual(V.QUANTITIES[V.MOVING_RECORD].map(q=>q.field),FIELDS);
  assert.equal(V.menuOf(r).length,0);assert.equal(V.isComplexRecord(r),false);assert.equal(V.isWaveRecord(r),true);
  for(const q of V.QUANTITIES[V.MOVING_RECORD]){
   const s=V.waveSurface(r,q.field),per=f32(r.surface[q.field]),got=f32(s.temperature);
   const want=new Float32Array(3*per.length);for(let t=0;t<per.length;t++)for(let j=0;j<3;j++)want[3*t+j]=per[t];   // per triangle, at its corners
   assert.equal(got.length,want.length,q.field);for(let k=0;k<want.length;k++)assert.ok(Object.is(got[k],want[k]),`${q.field} ${k}`);
   assert.equal(q.unit,units[q.field]);assert.equal(s.temperature_max.unit,q.unit);
  }
 }
});

test('c: the value rows are the record\'s numbers; every warning shows its code and the engine\'s text',()=>{
 const sig=x=>Number(Number(x).toPrecision(6));
 for(const name of RECORDS){
  const r=read(name),v=r.values,rows=Object.fromEntries(V.waveValueRows(v,r.result));
  for(const [n,b] of Object.entries(v.motions)){
   assert.equal(rows[`Moving body ${n}: Lorentz force`],`(${b.lorentz_force.values.map(sig).join(', ')}) N · ${b.lorentz_note}`);
   assert.equal(rows[`Moving body ${n}: Lorentz torque`],`(${b.lorentz_torque.values.map(sig).join(', ')}) N m`);
   assert.equal(rows[`Moving body ${n}: Loss`],`${sig(b.loss.value)} W`);
   assert.equal(rows[`Moving body ${n}: Scope`],b.scope_note);
  }
  assert.equal(rows['Conductor loss'],`${sig(v.conductor_loss.value)} W`);
  assert.equal(rows['Formulation'],v.motion.formulation);
  assert.equal(rows['Largest element Péclet number'],String(Number(v.motion.peclet_max.toPrecision(4))));
  assert.equal(rows['Edges'],String(v.mesh.edges));
  const cmp=V.waveCompareRows(r,r);assert.ok(cmp.some(x=>x[0]==='Conductor loss'));
 }
 const r=read(RECORDS[1]);
 const warned={...r.values,warnings:[{code:'W-MOVING-PECLET',path:'physics.brake.accept_peclet',message:'the engine says so'},
  {code:'W-MOVING-A-LATER-CODE',path:'mesh.element_size',message:'a code this page has never seen'},
  {code:'W-MOVING-RESOLUTION',path:'mesh.element_size',message:'a thin layer',acknowledged:'checked against the sphere'}]};
 const lines=V.waveValueRows(warned,r.result).filter(x=>x[0]==='Warning').map(x=>x[1]);
 assert.deepEqual(lines,['W-MOVING-PECLET the engine says so','W-MOVING-A-LATER-CODE a code this page has never seen',
  'W-MOVING-RESOLUTION a thin layer (acknowledged: checked against the sphere)']);
});

test('d: equal word tables with Hangul; the estimate in edges reads in Korean',()=>{
 assert.deepEqual(Object.keys(V.STRINGS.en).sort(),Object.keys(V.STRINGS.ko).sort());
 for(const [k,v] of Object.entries(V.STRINGS.ko))assert.match(v,/[\uac00-\ud7a3]/,k);
 const est={edges:157717,seconds_low:349,seconds_high:582,memory_gib:6.96,confirm:true,note:'estimate from runs measured on one machine'};
 const line=M.runProgress({status:'running',step:'solve',elapsed_s:3,solve_estimate:est});
 assert.equal(line,'Solving · 0:03 · estimate for 157,717 edges: about 6–10 min and up to 6.96 GiB (estimate from runs measured on one machine)');
 assert.equal(K.korean(line),'해석 중 · 0:03 · 변 157,717개의 추정: 약 6–10분, 최대 6.96 GiB (한 컴퓨터에서 잰 실행으로 낸 추정)');
});

test('e: no setter writes a key of the kind; the tree rows are read-only and the document is kept',()=>{
 for(const name of RECORDS){
  const doc=read(name).document,was=JSON.stringify(doc);
  assert.throws(()=>V.addWave({...doc,physics:{}},V.MOVING),{message:/^Not a kind this page adds: em\.moving_conductor3d\.$/});
  const rows=V.waveRows(doc,null);
  assert.equal(rows[0].label,'Moving conductors (3D)');
  const entry=Object.values(doc.physics)[0];
  for(const n of Object.keys(entry.motion))assert.ok(rows.some(x=>x.key===`wave:motion:${n}`),n);
  assert.ok(rows.some(x=>x.key==='wave:flux_walls'&&x.note===entry.flux_walls.join(', ')));
  assert.equal(JSON.stringify(doc),was);
 }
});

test('f: the probe line in the kind words: field, current, the force density J × B, Joule, speed and Péclet; the bar',async()=>{
 const q=(value,unit)=>({value,unit});
 const answer={point:[0.01,0,0],region:'aluminium',magnetic_flux_density_magnitude:q(0.012,'T'),
  current_density_magnitude:q(3.5e4,'A/m^2'),joule_power_density:q(1.2e3,'W/m^3'),speed:q(8,'m/s'),
  magnetic_peclet_number:q(0.025,'1'),lorentz_force_density:q([-420,0,12],'N/m^3'),lorentz_force_density_magnitude:q(420.2,'N/m^3')};
 const text=V.waveProbeText(answer,'m');
 for(const part of ['|B| = 0.012 T','|J| = 35000 A/m²','J × B = (-420, 0, 12) N/m³','|J × B| = 420.2 N/m³','|v| = 8 m/s'])
  assert.ok(text.includes(part),`${part} in ${text}`);
 assert.ok(/péclet number 0\.025/i.test(text),text);
 assert.ok(!/loss density/i.test(text),text);
 const L=await import(STATIC+'workspace-model3d-legend.mjs');
 const rec={result:S.MOVING_RECORD};
 const pe=L.legendOf(rec,'magnetic_peclet_number');
 assert.equal(pe.unit,'(dimensionless)');
 assert.equal(pe.title,V.quantityOf(rec,'magnetic_peclet_number').title);
 assert.equal(L.legendOf(rec,'speed').unit,'m/s');
});
