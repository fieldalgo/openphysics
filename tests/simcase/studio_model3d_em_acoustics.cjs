// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's electromagnetic and acoustic kinds (W1): the setters of workspace-model3d-wave.mjs, the documents they
// write, the run records in a session, their surfaces.
// Pre-registered (fixed before implementation, 2026-12-20; never loosened):
//  K1  each setter and its removal gives the document back byte for byte;
//  K2  I1: the setters alone, from the shipped examples, write the four documents of
//      studio_session_fixtures/model3d-em-acoustics-documents.json (canonical JSON, byte for byte), which the route
//      tests run (test_studio_em_acoustics3d.py); the tree rows show frequency, ports, coils, boundaries and materials,
//      the run rows name the kind; R2: values outside the form are refused in named words before the document changes;
//  K5  version 2 write → read → write digests equal for each new record; the session module without the four rows,
//      standing in for the Studio of the base, refuses each new session in its own words;
//  K6  the drawn surface is the record's arrays for each field and menu entry;
//  K9  the English and Korean word tables have equal key sets, and every Korean entry has Hangul.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');const {pathToFileURL}=require('node:url');
const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
const EXAMPLES=path.join(__dirname,'..','..','examples','simcase');
let V,S,M;
before(async()=>{
 V=await import(STATIC+'workspace-model3d-wave.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');
});
const read=(dir,name)=>JSON.parse(fs.readFileSync(path.join(dir,name),'utf8'));
const example=name=>read(EXAMPLES,`${name}.json`);
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const text=d=>JSON.stringify(d);
const RECORDS={driven:'model3d-driven-run-record.json',induction:'model3d-induction-run-record.json',
 pressure:'model3d-pressure-run-record.json',modes:'model3d-acoustic-modes-run-record.json'};
/** The slab guide's geometry without physics or materials: Studio's start of document (a). */
function bareGuide(){const d=example('em_driven3d_dielectric_slab');delete d.physics;delete d.materials;return d;}

test('K1: each setter and its removal gives the document back byte for byte',()=>{
 const bare=bareGuide();
 let d=V.addWave(bare,V.DRIVEN).doc;assert.equal(d.physics.guide.type,V.DRIVEN);
 assert.equal(text(V.removeWave(d).doc),text(bare));
 const a=example('em_driven3d_dielectric_slab');
 assert.equal(text(V.setAbsorbing(V.setAbsorbing(a,'side'),'')),text(a));
 assert.deepEqual(V.setAbsorbing(a,'side, top').physics.guide.absorbing,['side','top']);
 assert.equal(text(V.setElementOrder(V.setElementOrder(a,''),'2')),text(a));
 assert.equal(V.setElementOrder(a,'').physics.guide.element_order,undefined);
 assert.equal(text(V.setPermittivity(V.setPermittivity(a,'dielectric',''),'dielectric','2.2 + 0.02i')),text(a));
 assert.equal(V.setPermittivity(a,'dielectric','4').materials.dielectric.relative_permittivity,4);
 assert.equal(text(V.setPorts(V.setPorts(a,'port_out'),'port_in, port_out')),text(a));
 assert.equal(text(V.setFrequency(V.setFrequency(a,'12 GHz'),'10 GHz')),text(a));
 const b=example('induction_rod_in_solenoid');
 const c1=V.addCoil(b,'second',{center:'0 mm, 0 mm',inner_radius:'2.2 mm',outer_radius:'2.5 mm',zmin:'0 mm',zmax:'0.5 mm',turns:'3',current:'5 A'});
 assert.deepEqual(c1.physics.heat.coils.second,{type:'solenoid',center:['0 mm','0 mm'],inner_radius:'2.2 mm',outer_radius:'2.5 mm',zmin:'0 mm',zmax:'0.5 mm',turns:3,current:'5 A'});
 assert.equal(text(V.removeCoil(c1,'second')),text(b));
 assert.equal(text(V.setCoilValue(V.setCoilValue(b,'solenoid','current','12 A'),'solenoid','current','10 A')),text(b));
 assert.equal(text(V.setFluxWalls(V.setFluxWalls(b,'z0, z1'),'')),text(b));
 assert.equal(text(V.removeCondition(V.setConvection(b,'domain.z1','10 W/(m^2 K)','300 K'),'convection','domain.z1')),text(b));
 assert.equal(text(V.removeCondition(V.setCondition(b,'inward_heat_flux','domain.z0','1e4 W/m^2'),'inward_heat_flux','domain.z0')),text(b));
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(b,'copper','relative_permeability','2'),'copper','relative_permeability','')),text(b));
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(b,'copper','electrical_conductivity','1 S/m'),'copper','electrical_conductivity','5.8e7 S/m')),text(b));
 const c=example('acoustic_duct');
 assert.equal(text(V.removeCondition(V.setCondition(c,'prescribed_acoustic_pressure','z1','1 Pa'),'prescribed_acoustic_pressure','z1')),text(c));
 assert.equal(text(V.setCondition(V.setCondition(c,'specific_acoustic_impedance','z1','1 Pa s/m'),'specific_acoustic_impedance','z1','411.6 Pa s/m')),text(c));
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(c,'air','speed_of_sound','340 m/s'),'air','speed_of_sound','343 m/s')),text(c));
 const m=example('acoustic_box_modes');
 assert.equal(text(V.setWaveModeCount(V.setWaveModeCount(m,'3'),'7')),text(m));
});

test('K2 (I1): the setters write the documents the route tests run',()=>{
 const want=read(FIXTURES,'model3d-em-acoustics-documents.json');
 let a=V.addWave(bareGuide(),V.DRIVEN).doc;
 a=V.setElementOrder(V.setPorts(a,'port_in, port_out'),'2');a=V.setPermittivity(a,'dielectric','2.2 + 0.02i');
 const b=V.setConvection(V.setCoilValue(example('induction_rod_in_solenoid'),'solenoid','current','12 A'),'domain.z1','10 W/(m^2 K)','300 K');
 const c=V.setFrequency(example('acoustic_duct'),'200, 300, 343 Hz');
 const d=V.setCondition(V.setWaveModeCount(example('acoustic_box_modes'),'6'),'prescribed_acoustic_pressure','z1','0 Pa');
 const got={driven:a,induction:b,pressure:c,modes:d};
 assert.deepEqual(Object.keys(got).sort(),Object.keys(want).sort());
 for(const k of Object.keys(want)){
  const x=S.canonicalJson(got[k]),y=S.canonicalJson(want[k]);
  console.log(`I1 ${k}: ${sha(x)} ${sha(y)} equal ${x===y}`);
  assert.equal(x,y,k);
 }
});

test('K2: tree rows name frequency, ports, coils, boundaries and materials; run rows name the kind',()=>{
 const want=read(FIXTURES,'model3d-em-acoustics-documents.json');
 const rows=d=>Object.fromEntries(M.treeRows(d,null,null,null,{runs:[]}).map(r=>[r.key,r]));
 const a=rows(want.driven);
 assert.equal(a.wave.label,'Driven guide (3D)');assert.equal(a['wave:frequency'].note,'10 GHz');
 assert.equal(a['wave:ports'].note,'port_in, port_out');assert.equal(a['wave:material'].note,'dielectric 2.2 + 0.02i');
 assert.equal(a['heat'],undefined);
 const b=rows(want.induction);
 assert.match(b['wave:coil:solenoid'].note,/^1 turn · 12 A · r 1\.5 mm to 2 mm$/);
 assert.equal(b['wave:bc:convection:domain.z1'].note,'domain.z1 · 10 W/(m^2 K), 300 K');
 assert.equal(b['wave:bc:prescribed_temperature:shell.side'].note,'shell.side · 300 K');
 const c=rows(want.pressure);
 assert.equal(c['wave:frequency'].note,'200, 300, 343 Hz');
 assert.equal(c['wave:bc:specific_acoustic_impedance:z1'].note,'z1 · 411.6 Pa s/m');
 const d=rows(want.modes);
 assert.equal(d['wave:mode_count'].note,'6');assert.equal(d['wave:bc:prescribed_acoustic_pressure:z1'].note,'z1 · 0 Pa');
 const words={driven:'S-parameters · |E|',induction:'Temperature · loss density · |B|',pressure:'Acoustic pressure · SPL',modes:'Acoustic modes'};
 for(const [k,name] of Object.entries(RECORDS)){
  const r=read(FIXTURES,name),tree=M.treeRows(r.document,null,null,null,{runs:[r]});
  assert.equal(tree.at(-1).label,`Run 1 · ${words[k]}`);
 }
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.heat.coils.solenoid'}}).has('wave:coil:solenoid'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'materials.dielectric.relative_permittivity.im'}}).has('wave:material'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.guide.absorbing[0]'}}).has('wave:absorbing'));
});

test('K2 (R2): values outside the form are refused in named words before the document changes',()=>{
 const a=example('em_driven3d_dielectric_slab'),b=example('induction_rod_in_solenoid'),c=example('acoustic_duct'),m=example('acoustic_box_modes');
 const before=text(a);
 assert.throws(()=>V.setFrequency(a,'-1 GHz'),{message:'A frequency must be positive.'});
 assert.throws(()=>V.setFrequency(a,'0 Hz'),{message:'A frequency must be positive.'});
 assert.throws(()=>V.setFrequency(a,'fast'),{message:/^Enter the frequency as a positive number and a unit/});
 assert.throws(()=>V.setFrequency(a,'10 GHz, 11 GHz'),{message:/^Enter the frequency/});
 assert.throws(()=>V.setFrequency(a,'10, 11 GHz'),{message:'Driven guide (3D) takes one frequency.'});
 assert.throws(()=>V.setFrequency(a,'10 PHz'),{message:'PHz is not a unit of frequency (Hz, kHz, MHz, GHz, THz).'});
 assert.throws(()=>V.setPorts(a,''),{message:'Name at least one port (a boundary name).'});
 assert.throws(()=>V.setPorts(a,'port_in, port_in'),{message:'port_in is listed twice.'});
 assert.throws(()=>V.setAbsorbing(a,'port_out'),{message:'port_out is also a port; give each face one condition.'});
 assert.throws(()=>V.setPermittivity(a,'dielectric','2.2 - 0.02i'),{message:/^Im εr must not be negative/});
 assert.throws(()=>V.setPermittivity(a,'dielectric','-1'),{message:'The real part of εr must be positive.'});
 assert.throws(()=>V.setElementOrder(a,'3'),{message:'The element order is 1 or 2.'});
 assert.equal(text(a),before);
 assert.throws(()=>V.setCoilValue(b,'solenoid','inner_radius','2 mm'),{message:'A coil\'s inner radius must be below its outer radius.'});
 assert.throws(()=>V.setCoilValue(b,'solenoid','zmin','0.5 mm'),{message:'A coil\'s z from must be below its z to.'});
 assert.throws(()=>V.setCoilValue(b,'solenoid','turns','2.5'),{message:'The turns are a whole number from 1 to 1,000,000.'});
 assert.throws(()=>V.setCoilValue(b,'solenoid','turns','0'),{message:'The turns are a whole number from 1 to 1,000,000.'});
 assert.throws(()=>V.setMaterialValue(b,'copper','electrical_conductivity','-1 S/m'),{message:'Electrical conductivity σ must not be negative.'});
 assert.throws(()=>V.setMaterialValue(c,'air','speed_of_sound','-343 m/s'),{message:'Speed of sound c must be positive.'});
 assert.throws(()=>V.setMaterialValue(c,'air','mass_density','-1.2 kg/m^3'),{message:'Mass density ρ must be positive.'});
 assert.throws(()=>V.setMaterialValue(c,'steel','mass_density','1 kg/m^3'),{message:'No material steel.'});
 assert.throws(()=>V.setWaveModeCount(m,'0'),{message:'The mode count is a whole number from 1 to 100.'});
 assert.throws(()=>V.setWaveModeCount(m,'101'),{message:'The mode count is a whole number from 1 to 100.'});
 assert.throws(()=>V.setCondition(m,'prescribed_acoustic_pressure','z1','1 Pa'),{message:'Acoustic modes take a zero pressure only (a pressure-release face).'});
 assert.throws(()=>V.setPorts(c,'z0'),{message:'Add Driven guide (3D) first (ports).'});
});

test('K5: version 2 digests; a Studio before this change refuses each new session in its own words',async()=>{
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const before=source.split('\n').filter(l=>!/^ \{kind:(DRIVEN|INDUCTION|PRESSURE|AMODES|MAGNETOSTATICS|EDDY|PIEZO_MODES|PIEZO_HARMONIC|TOPOLOGY|CONJUGATE|STOKES3D|NAVIER_STOKES3D|EXPLICIT|MOVING|MOISTURE|HYGROTHERMAL|PRESTRESSED|CELL_STIFFNESS|CELL_CONDUCTIVITY|THERMO_STEADY|THERMO_TRANSIENT|ROTATING)_KIND,/.test(l)&&!/^ \/\/ (W1: a driven run|M2: |R12: |C1: |3D flow: |X1: |moving conductors: |thermoelectric: )/.test(l)).join('\n')
  .replace(/(\{kind:CONTACT_KIND,record:FRICTION_RECORD,.*\}),(   \/\/ F1)$/m,'$1]);$2')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(before,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,before);
  const Old=await import(pathToFileURL(file).href);
  for(const [k,name] of Object.entries(RECORDS)){
   const r=read(FIXTURES,name),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
   const again=S.writeModel3dSession(back.document,back.view,back.runs);
   console.log(`K5 ${k}: ${sha(t)} ${sha(again)} equal ${t===again}`);
   assert.equal(back.version,2);assert.equal(t,again);
   assert.equal(S.canonicalDigest(back.runs[0].values),S.canonicalDigest(r.values));
   assert.equal(S.canonicalJson(back.document),S.canonicalJson(r.document));
   assert.equal(S.canonicalJson(back.runs[0].document),S.canonicalJson(r.document));
   const kind=Object.values(r.document.physics)[0].type;
   assert.throws(()=>Old.readModel3dSession(JSON.parse(t)),{message:new RegExp(`^This model3d session holds a ${kind.replace('.','\\.')} document, which this Studio does not run; it runs `)});
  }
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('K6: the drawn surface is the record\'s arrays for each field and menu entry',()=>{
 const tri=(r,values)=>{const b=Buffer.from(r.surface.indices,'base64'),ix=new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength)),n=ix.length/3,out=new Float32Array(3*n);
  for(let t=0;t<n;t++)for(let j=0;j<3;j++)out[3*t+j]=values[t];return out;};
 const same=(a,b)=>{assert.equal(a.length,b.length);for(let k=0;k<a.length;k++)assert.ok(Object.is(a[k],b[k])||a[k]===b[k],k);};
 const r=read(FIXTURES,RECORDS.driven),ports=r.values.ports.length,pf=f32(r.surface.port_fields),per=pf.length/ports/4;
 for(let d=1;d<=ports;d++)V.QUANTITIES[V.DRIVEN_RECORD].forEach((q,k)=>{
  const s=V.waveSurface(r,q.field,d);same(f32(s.temperature),tri(r,pf.subarray(((d-1)*4+k)*per,((d-1)*4+k+1)*per)));});
 assert.throws(()=>V.waveSurface(r,'electric_field_magnitude',3),{message:'port: 1 to 2'});
 const p=read(FIXTURES,RECORDS.pressure),ff=f32(p.surface.frequency_fields),nf=p.values.frequencies.length,pn=ff.length/nf/3;
 for(let j=1;j<=nf;j++)V.QUANTITIES[V.PRESSURE_RECORD].forEach((q,k)=>{
  const s=V.waveSurface(p,q.field,j);same(f32(s.temperature),ff.subarray(((j-1)*3+k)*pn,((j-1)*3+k+1)*pn));
  if(q.field==='sound_pressure_level'){const v=f32(s.temperature).filter(Number.isFinite);assert.equal(s.temperature_min.value,Math.min(...v));}});
 const m=read(FIXTURES,RECORDS.modes),mp=f32(m.surface.mode_pressures),nm=m.values.frequencies.length,mn=mp.length/nm;
 for(let j=1;j<=nm;j++)same(f32(V.waveSurface(m,'acoustic_pressure',j).temperature),mp.subarray((j-1)*mn,j*mn));
 const b=read(FIXTURES,RECORDS.induction);
 same(f32(V.waveSurface(b,'temperature').temperature),f32(b.surface.temperature));
 for(const f of ['magnetic_flux_density_magnitude','loss_density','heat_flux_magnitude'])same(f32(V.waveSurface(b,f).temperature),tri(b,f32(b.surface[f])));
 // the values tables read the record's values
 assert.deepEqual(V.waveValueRows(r.values,r.result).slice(0,3),[['Frequency','10 GHz'],['Element order','2'],['Ports','port_in, port_out']]);
 assert.equal(V.scatteringRows(r.values).length,4);
 assert.equal(V.menuOf(p).length,3);assert.equal(V.menuOf(m).length,6);assert.equal(V.menuOf(b).length,0);
});

test('K9: the English and Korean words have equal key sets, every Korean entry with Hangul',()=>{
 const en=Object.keys(V.STRINGS.en).sort(),ko=Object.keys(V.STRINGS.ko).sort();
 assert.deepEqual(en,ko);
 for(const [k,v] of Object.entries(V.STRINGS.ko))assert.match(v,/[\uac00-\ud7a3]/,k);
});

test('a metal body in a driven guide: its empty material is named, and the size at its sharp edges is a field that goes back byte for byte',()=>{
 const slab=example('em_driven3d_dielectric_slab'),metal=example('em_driven3d_inductive_window');
 const keys=d=>M.fieldsOf(d,'mesh').map(f=>f.key);
 assert.deepEqual(keys(slab),['mesh.element_size']);
 assert.deepEqual(keys(metal),['mesh.element_size','mesh.conductor_edge_size']);
 const field=M.fieldsOf(metal,'mesh')[1],set=M.editField(metal,field,'1 mm').doc;
 assert.equal(set.mesh.conductor_edge_size,'1 mm');
 assert.equal(M.editField(metal,field,'1').doc.mesh.conductor_edge_size,'1 mm');
 assert.equal(text(M.editField(set,field,'').doc),text(metal));
 // the field stays while the document has the key, so that it can be removed there
 const solid=JSON.parse(text(set));for(const f of solid.geometry.components.guide.features)f.material='physmat:vacuum';
 assert.deepEqual(keys(solid),['mesh.element_size','mesh.conductor_edge_size']);
 assert.equal(M.conductorNote(metal,null),'No material: a perfect conductor in this guide.');
 const cavity=JSON.parse(text(metal));delete cavity.physics;
 assert.equal(M.conductorNote(cavity,null),'');assert.equal(M.conductorNote(metal,'dielectric'),'');
 const material=M.fieldsOf(metal,'feature:0').find(f=>f.kind==='material');
 assert.equal(text(M.editField(M.editField(slab,{...material},'').doc,{...material},'dielectric').doc),text(slab));
});

test('a matched layer in a driven guide: a field of sides and thicknesses, back byte for byte, and what came back from it in the values',()=>{
 const slab=example('em_driven3d_dielectric_slab'),name=Object.keys(slab.physics)[0];
 const set=V.setMatchedLayer(slab,'z1 15 mm, x0 1e1 mm');
 assert.deepEqual(set.physics[name].pml,{pml_thickness:{z1:'15 mm',x0:'1e1 mm'}});
 assert.equal(V.matchedLayerText(set.physics[name]),'z1 15 mm, x0 1e1 mm');
 assert.equal(text(V.setMatchedLayer(set,V.matchedLayerText(set.physics[name]))),text(set));
 assert.equal(text(V.setMatchedLayer(set,'')),text(slab));
 for(const bad of ['15 mm','left 15 mm','z1 15','z1 0 mm','z1 -3 mm','z1 5 mm, z1 6 mm'])assert.throws(()=>V.setMatchedLayer(slab,bad),undefined,bad);
 assert.ok(V.waveRows(set).some(r=>r.key==='wave:pml'&&r.note==='z1 15 mm, x0 1e1 mm'));
 assert.ok(!V.waveRows(slab).some(r=>r.key==='wave:pml'));
});
