// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Transient magnetics (2D): the documents its setters write, the records it draws, its sessions and words
// (workspace-magnetics2d.mjs, workspace-magnetics2d-session.mjs).
// Pre-registered (fixed before implementation, 2026-12-21; never loosened; amendments A3, A4):
//  S1  from each example, the value setters set a drive, a material value and the times (or the speed, or the
//      angles); the documents equal studio_session_fixtures/magnetics2d-documents.json in canonical JSON, byte for
//      byte; each setter and its inverse give the document back byte for byte;
//  S3  instant k of the menu answers time[k] (angle[k]) and the arrays at index k; k outside the kept instants is
//      refused in words; index 0 is labelled;
//  S4  a machine's drawn rotor nodes are its nodes turned by rotor_angle[k] (rel <= 1e-6), the stator untouched;
//  S5  the series panel draws the record's arrays (bit for bit);
//  K1  the setters refuse values outside their form in named words before the document changes;
//  K2  the tree shows the kind, materials, drives, windings, magnets, flux walls, times or angles, speed;
//  K5  version 2 session write → read → write digests equal for each record; a session module without the new rows
//      refuses each session in its own words;
//  K9  English and Korean words with equal keys, every Korean entry with Hangul.
// The records are the S6 fixtures (studio_session_fixtures/magnetics2d-*-run-record.json: the route's record with
// the field maps of its last kept instant, amendment A4).
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');const {pathToFileURL}=require('node:url');
const {createHash}=require('node:crypto');
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const STATIC=pathToFileURL(STATIC_DIR).href+'/';
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
const EXAMPLES=path.join(__dirname,'..','..','examples','simcase');
let M,S;
before(async()=>{M=await import(STATIC+'workspace-magnetics2d.mjs');S=await import(STATIC+'workspace-magnetics2d-session.mjs');});
const read=(dir,name)=>JSON.parse(fs.readFileSync(path.join(dir,name),'utf8'));
const example=name=>read(EXAMPLES,`${name}.json`);
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const canon=v=>Array.isArray(v)?`[${v.map(canon).join(',')}]`:v&&typeof v==='object'?`{${Object.keys(v).sort().map(k=>`${JSON.stringify(k)}:${canon(v[k])}`).join(',')}}`:JSON.stringify(v);
const NAMES={e1:'transient_eddy_busbar_pair',e2:'transient_eddy_coil_over_plate',m1:'machine_slotless_4pole',m3:'machine_cogging_12s8p'};
const RECORDS={e1:'magnetics2d-busbar-run-record.json',e2:'magnetics2d-coil-run-record.json',m1:'magnetics2d-slotless-run-record.json',m3:'magnetics2d-cogging-run-record.json'};

/** The S1 edits: each example's own values set through the setters. */
function edited(name){
 let d=example(NAMES[name]);
 if(name==='e1'){
  d=M.setDrive(d,'a','current',{waveform:'sine',amplitude:'1 A',frequency:'2 kHz',phase:'90 deg'});
  d=M.setMaterialValue(d,'copper','electrical_conductivity','5.8e7 S/m');
  d=M.setTimes(d,'1 ms',200);
 }else if(name==='e2'){
  d=M.setDrive(d,'coil','current',{waveform:'sine',amplitude:'1 A',frequency:'1 kHz',phase:'90 deg'});
  d=M.setMaterialValue(d,'copper','relative_permeability','1');
  d=M.setTimes(d,'2 ms',200);
 }else if(name==='m1'){
  d=M.setDrive(d,'a','current',{waveform:'constant',value:'0 A'});
  d=M.setMaterialValue(d,'iron','relative_permeability','1000');
  d=M.setRotorSpeed(d,'9000 deg/s');
  d=M.setTimes(d,'20 ms',48);
 }else{
  d=M.setRemanence(d,'pole','1.2 T');
  d=M.setMaterialValue(d,'ndfeb','relative_permeability','1.05');
  d=M.setRotorAngles(d,[0,1.875,3.75,5.625,7.5,9.375,11.25,13.125,15]);
 }
 return d;
}

test('S1: the setters write the documents the route tests run; each setter and its inverse give the document back',()=>{
 const want=read(FIXTURES,'magnetics2d-documents.json');
 for(const name of Object.keys(NAMES)){
  const d=edited(name);
  console.log(`S1 ${name}: ${sha(canon(d))} equal ${canon(d)===canon(want[name])}`);
  assert.equal(canon(d),canon(want[name]),name);
 }
 const d=want.e1,text=canon(d);
 const back=(doc,change,undo)=>{const changed=change(doc);assert.notEqual(canon(changed),text);assert.equal(canon(undo(changed)),text);};
 back(d,x=>M.setDrive(x,'a','current',{waveform:'constant',value:'3 A'}),x=>M.setDrive(x,'a','current',{waveform:'sine',amplitude:'1 A',frequency:'2 kHz',phase:'90 deg'}));
 back(d,x=>M.setMaterialValue(x,'copper','electrical_conductivity','1e7 S/m'),x=>M.setMaterialValue(x,'copper','electrical_conductivity','5.8e7 S/m'));
 back(d,x=>M.setTimes(x,'2 ms',100),x=>M.setTimes(x,'1 ms',200));
 back(d,x=>M.setFluxWall(x,'left',''),x=>{const y=M.setFluxWall(x,'left','0 Wb/m');const order=['left','right','bottom','top'];
  const e=y.physics.field.prescribed_magnetic_vector_potential;y.physics.field.prescribed_magnetic_vector_potential=Object.fromEntries(order.map(k=>[k,e[k]]));return y;});
 const m=want.m1,mt=canon(m);
 const changed=M.setRotorSpeed(m,'18000 deg/s');assert.notEqual(canon(changed),mt);assert.equal(canon(M.setRotorSpeed(changed,'9000 deg/s')),mt);
  assert.equal(M.entryOf(M.setRotorSpeed(m,'1500 rpm')).e.rotor_speed,'1500 rpm');
});

test('K1: the setters refuse values outside their form in named words before the document changes',()=>{
 const docs=read(FIXTURES,'magnetics2d-documents.json'),before=canon(docs);
 const cases=[
  [()=>M.setMaterialValue(docs.e1,'copper','electrical_conductivity','-1 S/m'),/^The conductivity must not be negative\.$/],
  [()=>M.setMaterialValue(docs.e1,'copper','relative_permeability','0'),/^The relative permeability must be above 0\.$/],
  [()=>M.setDrive(docs.e1,'a','current',{waveform:'sine',frequency:'1 kHz'}),/^A sine drive gives its amplitude\.$/],
  [()=>M.setDrive(docs.e1,'a','current',{waveform:'sine',amplitude:'1 A'}),/^A sine drive gives its frequency\.$/],
  [()=>M.setDrive(docs.e1,'a','current',{waveform:'table',time:[0,2,1],values:[0,1,2]}),/^The table's times increase strictly\.$/],
  [()=>M.setRotorSpeed(docs.m1,'9001 deg/s'),/The nearest speed that is: 157\.079633 rad\/s \(1 pitches per step\)\.$/],
  [()=>M.setDrive(docs.m1,'a','electric_potential',{waveform:'constant',value:'1 V'}),/^A voltage-driven winding needs its resistance \(above 0 Ohm\); set it first\.$/],
  [()=>M.setRotorAngles(docs.m3,[0,1]),/^Angle 2 \(1 deg\) is not a whole pitch \(360\/192 = 1\.875 deg\); the nearest is 1\.875 deg\.$/],
  [()=>M.setRotorAngles(docs.m3,Array.from({length:402},(_,i)=>i*1.875)),/^Studio keeps at most 401 rotor angles of a sweep\.$/],
  [()=>M.setTimes(docs.e1,'1 s',20001),/^At most 20001 instants \(20000 steps\)\.$/],
  [()=>M.setResistance(docs.m1,'a','0 Ohm'),/^The resistance must be positive\.$/],
  [()=>M.setFluxWall(docs.m1,'inner','0 Wb/m'),/^A machine's flux wall is the stator's outside, "outer"\.$/],
 ];
 for(const [fn,words] of cases)assert.throws(fn,{message:words});
 assert.equal(canon(docs),before);
 console.log(`K1: ${cases.length} refusals, documents unchanged`);
});

test('K2: the tree shows the kind and every value the screen sets',()=>{
 const docs=read(FIXTURES,'magnetics2d-documents.json');
 const rows=name=>M.treeRows(docs[name]).map(r=>`${r[1]}: ${r[2]}`).join('\n');
 const e1=rows('e1');
 for(const w of ['Transient magnetics: Eddy currents in time','Materials: copper: μr 1, σ 5.8e7 S/m','Drives: a: Sine current 1 A, 2 kHz (region a)','Flux walls: left: 0 Wb/m','Times: 201 (0…0.001 s)'])assert.ok(e1.includes(w),w);
 const m1=rows('m1');
 for(const w of ['Rotating machine in time','Windings: a: current 0 A','Magnets: magnet: radial_sinusoid, B_r 1.2 T','Flux walls: outer: 0 Wb/m','Rotor speed: 9000 deg/s'])assert.ok(m1.includes(w),w);
 assert.ok(rows('m3').includes('Rotor angles: 9 (0…15 deg)'));
 assert.ok(rows('e2').includes('Drives: coil: Sine current 1 A, 1 kHz (region winding)'));
});

const f64=b64=>{const b=Buffer.from(b64,'base64');return new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};

test('S3: the menu answers the kept instants, labels index 0, refuses others in words',()=>{
 for(const name of Object.keys(RECORDS)){
  const r=read(FIXTURES,RECORDS[name]),menu=M.menuOf(r),all=f64(r.instants);
  assert.deepEqual(menu.entries.map(x=>x.k),r.kept);
  for(const x of menu.entries){
   assert.equal(x.value,all[x.k]);
   for(const f of Object.keys(r.fields))assert.deepEqual(Array.from(M.fieldValues(r,f,x.k)),Array.from(f32(r.frames[f][r.kept.indexOf(x.k)])));
  }
  const outside=r.kept.at(-1)+1;
  assert.throws(()=>M.fieldValues(r,r.default_field,outside),{message:new RegExp(`^(instant|angle): one of the kept`)});
  if(r.kept.includes(0))assert.match(menu.entries[0].label,/index 0: the state at the first time/);
  console.log(`S3 ${name}: ${r.kept.length} kept of ${r.instant_count}; ${menu.note}`);
 }
});

test('S4: a machine\'s rotor is drawn turned by its angle, the stator untouched',()=>{
 for(const name of ['m1','m3']){
  const r=read(FIXTURES,RECORDS[name]),xy=f64(r.mesh.nodes),angles=f64(r.rotor_angle),nr=r.mesh.rotor_nodes;
  for(const k of r.kept){
   const drawn=M.drawnNodes(r,k),a=angles[k];let worst=0,scale=0;
   for(let i=0;i<xy.length/2;i++){
    const x=xy[2*i],y=xy[2*i+1],[wx,wy]=i<nr?[Math.cos(a)*x-Math.sin(a)*y,Math.sin(a)*x+Math.cos(a)*y]:[x,y];
    worst=Math.max(worst,Math.abs(drawn[2*i]-wx),Math.abs(drawn[2*i+1]-wy));scale=Math.max(scale,Math.abs(wx),Math.abs(wy));
    if(i>=nr){assert.equal(drawn[2*i],x);assert.equal(drawn[2*i+1],y);}
   }
   console.log(`S4 ${name} k=${k}: angle ${a} rad, rotor nodes rel ${worst/scale}`);
   assert.ok(worst/scale<=1e-6);
  }
 }
 const e=read(FIXTURES,RECORDS.e1),k=e.kept.at(-1);
 assert.deepEqual(Array.from(M.drawnNodes(e,k)),Array.from(f64(e.mesh.nodes)));
});

test('S5: the series panel draws the record\'s arrays',()=>{
 for(const name of Object.keys(RECORDS)){
  const r=read(FIXTURES,RECORDS[name]),x=f64(r.instants),panels=M.seriesOf(r);
  assert.deepEqual(panels.map(p=>p.name),Object.keys(r.series));
  for(const p of panels){
   const s=r.series[p.name],v=f64(s.values),lines=Object.values(p.lines);
   lines.forEach((pts,j)=>pts.forEach(([t,y],i)=>{
    assert.equal(t,r.axis==='angle'?x[i]*180/Math.PI:x[i]);
    assert.equal(y,s.shape.length===1?v[i]:v[i*s.shape[1]+j]);
   }));
  }
 }
});

test('the torque note says what the machine\'s cell diagonals and sectors do to it',()=>{
 const r=read(FIXTURES,RECORDS.m3),note=mesh=>M.valueRows({...r,values:{...r.values,mesh}}).at(-1)[1];
 assert.equal(note(r.values.mesh),M.W.torque_note_one_direction);       // the fixture's stored meshes are cut one way
 assert.equal(note({}),M.W.torque_note_one_direction);                  // a record from before the key
 assert.equal(note({cell_diagonals:'alternating'}),M.W.torque_note);
 assert.equal(note({cell_diagonals:'alternating',odd_sector_layers:['rotor.layers[1]']}),M.W.torque_note_odd);
 for(const t of [M.STRINGS.en,M.STRINGS.ko])for(const k of ['torque_note','torque_note_odd','torque_note_one_direction'])assert.ok(t[k]);
});

test('K5: version 2 digests; a Studio without these rows refuses each session in its own words',async()=>{
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-magnetics2d-session.mjs'),'utf8');
 const older=source.replace(/^ \{kind:(EDDY|MACHINE|STATIC),fields:.*$/gm,'').replace(/from '\.\//g,`from '${STATIC}`);
 assert.notEqual(older,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'magnetics2d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,older);
  const Old=await import(pathToFileURL(file).href);
  assert.equal(Old.MAGNETICS2D_KINDS.length,0);
  for(const [name,f] of Object.entries(RECORDS)){
   const r=read(FIXTURES,f),t=S.writeMagnetics2dSession(r.document,[r]),back=S.readMagnetics2dSession(JSON.parse(t));
   const again=S.writeMagnetics2dSession(back.document,back.runs);
   console.log(`K5 ${name}: ${sha(t)} ${sha(again)} equal ${t===again}`);
   assert.equal(back.version,2);assert.equal(t,again);
   assert.equal(S.canonicalDigest(back.runs[0]),S.canonicalDigest(r));
   assert.equal(canon(back.document),canon(r.document));      // post hoc, after injection X9's first run
   assert.throws(()=>Old.readMagnetics2dSession(JSON.parse(t)),{message:/^This magnetics2d session holds a em\.(transient_eddy2d|rotating_machine2d|rotating_machine_static2d) record, which this Studio does not run; it runs /});
  }
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('the warnings of a run: their lines, and a session that keeps them',()=>{
 const r=read(FIXTURES,RECORDS.e1);
 assert.deepEqual(M.warningLines(r),[]);
 r.warnings=[{code:'W-MAGNITUDE',path:'materials.copper.electrical_conductivity',message:'1e12 S/m is <large>',acknowledged:null},
  {code:'W-DEPTH-RATIO',path:'',message:'thin',acknowledged:'known'}];
 assert.deepEqual(M.warningLines(r).map(w=>w.text),['W-MAGNITUDE at materials.copper.electrical_conductivity: 1e12 S/m is <large>',
  'W-DEPTH-RATIO: thin (accepted in the document: known)']);
 const back=S.readMagnetics2dSession(JSON.parse(S.writeMagnetics2dSession(r.document,[r])));
 assert.deepEqual(back.runs[0].warnings,r.warnings);
 for(const bad of ['W',[],[{code:'W'}],[{code:'W',path:'',message:1,acknowledged:null}]]){
  assert.throws(()=>S.writeMagnetics2dSession(r.document,[{...r,warnings:bad}]),{message:'Run 1 has warnings that are not a list of them.'});
 }
});

test('K9: the English and Korean words have equal key sets, every Korean entry with Hangul',()=>{
 assert.deepEqual(Object.keys(M.STRINGS.en).sort(),Object.keys(M.STRINGS.ko).sort());
 for(const [k,v] of Object.entries(M.STRINGS.ko))assert.match(v,/[\uac00-\ud7a3]/,k);
});
