// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's flow kinds (flow.stokes3d and flow.navier_stokes3d) in workspace-model3d-wave.mjs: the documents the
// setters write, the tree rows, the refusals, the record in a session and its surfaces, the value rows and the words.
// Checks:
//  S1  the setters alone, from the shipped ducts without their physics and fluid values, write the shipped ducts
//      (canonical JSON, byte for byte);
//  K1  each setter and its removal gives the document back byte for byte; switching the type keeps the conditions;
//  K2  the tree rows show the velocities (in the document's order), the tractions, the body force and the fluid
//      values; a run row names the kind; the engine's refusal path marks its row;
//  K3  the setters refuse values outside their form in named words before the document changes;
//  K5  version 2 write → read → write digests equal for the (d) record (P7's fixture); a Studio before this change
//      refuses a flow session in its own words;
//  K6  the drawn surface is the record's arrays for each flow field; the value rows give each boundary's flow rate and
//      force, the mass balance and the force balance with the record's numbers;
//  K9  the English and Korean words have equal key sets, every Korean entry with Hangul; the progress line with the
//      estimate reads in Korean.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');const {pathToFileURL}=require('node:url');
const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
const EXAMPLES=path.join(__dirname,'..','..','examples','simcase');
let V,S,M,K;
before(async()=>{
 V=await import(STATIC+'workspace-model3d-wave.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');K=await import(STATIC+'workspace-cad-ko.mjs');
});
const read=(dir,name)=>JSON.parse(fs.readFileSync(path.join(dir,name),'utf8'));
const example=name=>read(EXAMPLES,`${name}.json`);
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const text=d=>JSON.stringify(d);
const RECORD='model3d-flow-stokes3d-run-record.json';
const WALLS=['left','right','bottom','top'];
const bare=name=>{const d=example(name);delete d.physics;for(const k of ['dynamic_viscosity','mass_density'])delete d.materials.water[k];return d;};

test('S1: the setters write the shipped ducts',()=>{
 for(const [name,type,inlet] of [['flow_duct_stokes3d',V.STOKES3D,'1 mm/s'],['flow_duct_navier_stokes3d',V.NAVIER_STOKES3D,'10 mm/s']]){
  let d=V.addWave(bare(name),V.STOKES3D).doc;
  if(type===V.NAVIER_STOKES3D)d=V.setFlowType(d,type);
  d=V.setFlowVelocity(d,'z0',`0 m/s, 0 m/s, ${inlet}`);
  for(const w of WALLS)d=V.setFlowVelocity(d,w,'0 m/s, 0 m/s, 0 m/s');
  d=V.setTraction(d,'z1','0 Pa, 0 Pa, 0 Pa');
  d=V.setMaterialValue(d,'water','dynamic_viscosity','1e-3 Pa s');
  if(type===V.NAVIER_STOKES3D)d=V.setMaterialValue(d,'water','mass_density','1000 kg/m^3');
  const x=S.canonicalJson(d),y=S.canonicalJson(example(name));
  console.log(`S1 ${name}: ${sha(x)} ${sha(y)} equal ${x===y}`);
  assert.equal(x,y,name);
 }
});

test('K1: each setter and its removal gives the document back; the type switch keeps the conditions',()=>{
 const d=example('flow_duct_stokes3d'),b=bare('flow_duct_stokes3d');
 assert.equal(text(V.removeWave(V.addWave(b,V.STOKES3D).doc).doc),text(b));
 assert.equal(text(V.removeWave(V.addWave(b,V.NAVIER_STOKES3D).doc).doc),text(b));
 assert.equal(text(V.setFlowVelocity(V.setFlowVelocity(d,'z0','0 m/s, 0 m/s, 2 mm/s'),'z0','0 m/s, 0 m/s, 1 mm/s')),text(d));   // keeps its place
 assert.equal(text(V.setTraction(V.setTraction(d,'z1','0 Pa, 0 Pa, -1 Pa'),'z1','0 Pa, 0 Pa, 0 Pa')),text(d));
 const noOutlet=V.setTraction(d,'z1','');assert.equal(noOutlet.physics.flow.traction,undefined);
 assert.equal(text(V.setTraction(noOutlet,'z1','0 Pa, 0 Pa, 0 Pa')),text(d));
 assert.equal(text(V.setBodyForce(V.setBodyForce(d,'0 N/m^3, 0 N/m^3, -9810 N/m^3'),'')),text(d));
 assert.deepEqual(V.setBodyForce(d,'0 N/m^3, 0 N/m^3, -9.81 kN/m^3').physics.flow.body_force_density,['0 N/m^3','0 N/m^3','-9.81 kN/m^3']);
 assert.equal(text(V.setFlowType(V.setFlowType(d,V.NAVIER_STOKES3D),V.STOKES3D)),text(d));
 const ns=V.setFlowType(d,V.NAVIER_STOKES3D);
 assert.deepEqual(ns.physics.flow.prescribed_velocity,d.physics.flow.prescribed_velocity);assert.deepEqual(ns.physics.flow.traction,d.physics.flow.traction);
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(d,'water','dynamic_viscosity','2e-3 Pa s'),'water','dynamic_viscosity','1e-3 Pa s')),text(d));
 const n=example('flow_duct_navier_stokes3d');
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(n,'water','mass_density','1 g/cm^3'),'water','mass_density','1000 kg/m^3')),text(n));
 // a removed wall goes back last: the order of the velocities is the document's
 const moved=V.setFlowVelocity(V.setFlowVelocity(d,'left',''),'left','0 m/s, 0 m/s, 0 m/s');
 assert.deepEqual(Object.keys(moved.physics.flow.prescribed_velocity),['z0','right','bottom','top','left']);
});

test('K2: tree rows; a run row names the kind; the refusal path marks its row',()=>{
 const rows=d=>Object.fromEntries(M.treeRows(d,null,null,null,{runs:[]}).map(r=>[r.key,r]));
 const d=rows(example('flow_duct_stokes3d'));
 assert.equal(d.wave.label,'Stokes flow (3D)');assert.equal(d.wave.problem,false);
 assert.equal(d.wave.note,'every other outer face is stress free (fluid may cross it)');
 assert.equal(d['wave:velocity:z0'].note,'z0 · (0 m/s, 0 m/s, 1 mm/s) · written first, holds at shared edges');
 assert.equal(d['wave:velocity:left'].note,'left · (0 m/s, 0 m/s, 0 m/s)');
 assert.equal(d['wave:traction:z1'].note,'z1 · (0 Pa, 0 Pa, 0 Pa)');
 assert.equal(d['wave:material'].note,'water η 1e-3 Pa s');
 const keys=M.treeRows(example('flow_duct_stokes3d'),null,null,null,{runs:[]}).map(r=>r.key).filter(k=>k.startsWith('wave:velocity:'));
 assert.deepEqual(keys,['z0','left','right','bottom','top'].map(k=>`wave:velocity:${k}`));
 const n=rows(example('flow_duct_navier_stokes3d'));
 assert.equal(n.wave.label,'Navier–Stokes flow (3D)');assert.equal(n['wave:material'].note,'water η 1e-3 Pa s, ρ 1000 kg/m^3');
 const fresh=rows(V.addWave(bare('flow_duct_stokes3d'),V.STOKES3D).doc);
 assert.equal(fresh.wave.note,'not set: add a velocity (a wall is 0, 0, 0)');assert.equal(fresh.wave.problem,true);
 const r=read(FIXTURES,RECORD),tree=M.treeRows(r.document,null,null,null,{runs:[r]});
 assert.equal(tree.at(-1).label,'Run 1 · Flow · |u|');
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.flow.prescribed_velocity.left'}}).has('wave:velocity:left'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.flow.traction.z1'}}).has('wave:traction:z1'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.flow.prescribed_velocity'}}).has('wave'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'materials.water.mass_density'}}).has('wave:material'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.flow.body_force_density'}}).has('wave:body_force_density'));
});

test('K3: the setters refuse values outside their form in named words before the document changes',()=>{
 const d=example('flow_duct_stokes3d'),t=example('topology_cantilever3d'),was=[d,t].map(text);
 assert.throws(()=>V.setFlowVelocity(d,'z0','0 m/s, 1 mm/s'),{message:/^Enter velocity as three components x, y, z/});
 assert.throws(()=>V.setFlowVelocity(d,'z0','0 m/s, 0 m/s, 1 km/s'),{message:'km/s is not a unit of velocity z (m/s, mm/s).'});
 assert.throws(()=>V.setFlowVelocity(d,'z1','0 m/s, 0 m/s, 0 m/s'),{message:'z1 has a traction; a boundary takes a velocity or a traction, not both (delete its traction first).'});
 assert.throws(()=>V.setTraction(d,'left','0 Pa, 0 Pa, 1 Pa'),{message:'left has a velocity; a boundary takes a velocity or a traction, not both (delete its velocity first).'});
 assert.throws(()=>V.setTraction(d,'z1','0 bar, 0 Pa, 0 Pa'),{message:'bar is not a unit of traction x (Pa, kPa, MPa, GPa, psi, ksi).'});
 assert.throws(()=>V.setFlowVelocity(d,'a b','0 m/s, 0 m/s, 0 m/s'),{message:'Name one boundary.'});
 assert.throws(()=>V.setFlowType(d,'flow.stokes2d'),{message:'The type is flow.stokes3d or flow.navier_stokes3d.'});
 assert.throws(()=>V.setMaterialValue(d,'water','dynamic_viscosity','1 mPa s'),{message:'mPa s is not a unit of dynamic viscosity η (Pa s).'});
 assert.throws(()=>V.setMaterialValue(d,'water','dynamic_viscosity','0 Pa s'),{message:'Dynamic viscosity η must be positive.'});
 assert.throws(()=>V.setMaterialValue(d,'water','mass_density','1000 kg/m^3'),{message:/^Add .* first \(Mass density ρ\)\.$/});
 assert.throws(()=>V.setFlowVelocity(t,'left','0 m/s, 0 m/s, 0 m/s'),{message:'Add Stokes flow (3D) or Navier–Stokes flow (3D) first (Velocity).'});
 assert.deepEqual([d,t].map(text),was);
});

test('K5: version 2 digests; a Studio before this change refuses a flow session in its own words',async()=>{
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const old=source.split('\n').filter(l=>!/^ \{kind:(STOKES3D|NAVIER_STOKES3D|EXPLICIT|MOISTURE|HYGROTHERMAL|CELL_STIFFNESS|CELL_CONDUCTIVITY|THERMO_STEADY|THERMO_TRANSIENT|ROTATING|PRESTRESSED)_KIND,/.test(l)&&!/^ \/\/ (3D flow: |X1: |thermoelectric: |every kept stored time's fields)/.test(l)).join('\n')
  .replace(/^( \{kind:CONJUGATE_KIND,.*\}),$/m,'$1]);')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(old,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,old);
  const Old=await import(pathToFileURL(file).href);
  assert.equal(Old.MODEL3D_KINDS.length,S.MODEL3D_KINDS.length-11);   // the two flow kinds, since X1 explicit dynamics, two moisture, two cell, two thermoelectric kinds, spinning components and frequencies under load
// the two flow kinds and the two moisture kinds
  const r=read(FIXTURES,RECORD),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
  const again=S.writeModel3dSession(back.document,back.view,back.runs);
  console.log(`K5 (d): ${sha(t)} ${sha(again)} equal ${t===again}`);
  assert.equal(back.version,2);assert.equal(t,again);
  assert.equal(S.canonicalDigest(back.runs[0].values),S.canonicalDigest(r.values));
  assert.equal(S.canonicalDigest(back.runs[0].surface),S.canonicalDigest(r.surface));
  assert.throws(()=>Old.readModel3dSession(JSON.parse(t)),{message:/^This model3d session holds a flow\.stokes3d document, which this Studio does not run; it runs /});
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('K6: the drawn surface is the record\'s arrays; the value rows are the record\'s numbers',()=>{
 const r=read(FIXTURES,RECORD),v=r.values;
 assert.deepEqual(V.QUANTITIES[V.STOKES3D_RECORD].map(q=>q.field),['speed','velocity_x','velocity_y','velocity_z','pressure']);
 assert.equal(V.menuOf(r).length,0);assert.equal(V.isComplexRecord(r),false);
 for(const q of V.QUANTITIES[V.STOKES3D_RECORD]){
  const s=V.waveSurface(r,q.field),want=f32(r.surface[q.field]),got=f32(s.temperature);
  assert.equal(got.length,want.length);for(let k=0;k<want.length;k++)assert.ok(Object.is(got[k],want[k]),`${q.field} ${k}`);
  assert.equal(s.temperature_max.unit,q.unit);
 }
 const rows=Object.fromEntries(V.waveValueRows(v,r.result));
 const sig=x=>Number(Number(x).toPrecision(6));
 for(const b of v.boundaries){
  assert.equal(rows[`Flow rate (outward), ${b.name}`],`${sig(b.flow_rate.value)} m³/s`);
  assert.equal(rows[`Force on the fluid, ${b.name}`],`(${b.force.value.map(x=>Number(x.toPrecision(4))).join(', ')}) N`);
 }
 assert.equal(rows['Mass balance'],`${sig(v.balance.sum.value)} m³/s (${Number(v.balance.ratio).toExponential(2)} of the largest inflow)`);
 assert.ok(rows['Force balance (with the body force)'].endsWith(`(${Number(v.equilibrium.ratio).toExponential(2)} of the largest force)`));
 assert.equal(rows['Pressure'],`${sig(v.minimum_pressure.value)} to ${sig(v.maximum_pressure.value)} Pa`);
 assert.equal(rows['Corner tetrahedra split'],String(v.split_corner_tetrahedra));
 assert.equal(rows['About the forces'],v.force_note);assert.ok(v.force_note.includes('approximate'));
 const probe=V.waveProbeText({point:[0.5,0.5,3],region:'water',velocity:{value:[0,0,0.002],unit:'m/s'},speed:{value:0.002,unit:'m/s'},pressure:{value:1.5,unit:'Pa'}},'mm');
 assert.equal(probe,'u = (0, 0, 0.002) m/s, |u| = 0.002 m/s, p = 1.5 Pa at (0.5, 0.5, 3) mm, in water.');
 const cut={axis:'x',at:0.43,temperature_min:{value:0,unit:'m/s'},temperature_max:{value:0.002,unit:'m/s'}};   // the cut's own unit, not K
 assert.equal(M.cutLegend(cut,'mm'),'Cut x = 0.43 mm: 0–0.002 m/s');
 assert.equal(M.cutSpanText(cut,'x',0.43,'mm'),'Colours use this cut\'s range, 0–0.002 m/s (0.002 m/s).');
 const cmp=V.waveCompareRows(r,r);assert.ok(cmp.some(x=>x[0]==='Viscous dissipation'&&x[3].startsWith('0')));
});

test('the probe of a conjugate heat run reads the temperature and the speed',()=>{
 const answer={point:[4,1,0.3],region:'fluid',temperature:{value:301.25,unit:'K'},velocity_magnitude:{value:0.0125,unit:'m/s'}};
 assert.equal(V.waveProbeText(answer,'mm'),'T = 301.25 K, |u| = 0.0125 m/s at (4, 1, 0.3) mm, in fluid.');
 assert.equal(V.waveProbeText({...answer,region:'chip',velocity_magnitude:{value:0,unit:'m/s'}},'mm'),
  'T = 301.25 K, |u| = 0 m/s at (4, 1, 0.3) mm, in chip.');   // a solid: the speed is a number, not a missing field
});

test('K9: equal word tables with Hangul; the progress line with the estimate reads in Korean',()=>{
 assert.deepEqual(Object.keys(V.STRINGS.en).sort(),Object.keys(V.STRINGS.ko).sort());
 for(const [k,v] of Object.entries(V.STRINGS.ko))assert.match(v,/[\uac00-\ud7a3]/,k);
 const est={tetrahedra:9216,memory_mb:2050,seconds_low:110,seconds_high:540,newton:true,note:'estimate from runs measured on one machine'};
 const line=M.runProgress({status:'running',step:'solve',elapsed_s:3,solve_estimate:est});
 assert.equal(line,'Solving · 0:03 · estimate for 9,216 tetrahedra: about 2–9 min and up to 2,050 MB (estimate from runs measured on one machine; more Newton steps take longer)');
 assert.equal(K.korean(line),'해석 중 · 0:03 · 사면체 9,216개의 추정: 약 2–9분, 최대 2,050 MB (한 컴퓨터에서 잰 실행으로 낸 추정; 뉴턴 반복이 많으면 더 걸림)');
 const ask=M.runProgress({status:'confirm',error:{estimate:{...est,seconds_low:40,seconds_high:180,newton:false}}});
 assert.equal(ask,'Waiting for you to confirm the solve · estimate for 9,216 tetrahedra: about 40 s–3 min and up to 2,050 MB (estimate from runs measured on one machine)');
 assert.equal(K.korean(ask),'풀이 확인을 기다립니다 · 사면체 9,216개의 추정: 약 40초–3분, 최대 2,050 MB (한 컴퓨터에서 잰 실행으로 낸 추정)');
 assert.equal(M.durationRange(20,40),'about 20–40 s');assert.equal(M.durationRange(30,30.4),'about 30 s');
 assert.equal(K.korean('This solve is estimated to take more than 2 minutes; confirm it to solve on the kept mesh, or make mesh.element_size larger.'),
  '이 풀이는 2분을 넘을 것으로 추정됩니다. 확인하면 남겨 둔 메시에서 풀고, 아니면 mesh.element_size를 키우세요.');
});

test('every value field of the 3D page has its setter in the edit chain, outside a comment',()=>{
 // a comment that swallowed the next branch once sent the topology values to the conductivity setter
 const code=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8').split('\n').map(l=>l.replace(/   \/\/ .*$/,'')).join('\n');
 const fields=[...new Set([...code.matchAll(/heatField\('(w[a-z0-9]+)'/g)].map(m=>m[1]))],set=new Set([...code.matchAll(/kind==='(w[a-z0-9]+)'\?/g)].map(m=>m[1]));
 assert.ok(fields.includes('wtv')&&fields.includes('wvel')&&fields.length>10);
 assert.deepEqual(fields.filter(k=>!set.has(k)),[]);
});
