// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's magnetic and piezoelectric kinds (M2): the setters of workspace-model3d-wave.mjs for
// em.magnetostatics3d, em.eddy_current3d, piezoelectric.modes3d and piezoelectric.harmonic3d, the documents they
// write, the run records in a session, their surfaces.
// Pre-registered (fixed before implementation, 2026-12-20; never loosened):
//  K1  each setter and its removal gives the document back byte for byte;
//  K2  I1: the setters alone, from the shipped examples, write the four documents of
//      studio_session_fixtures/model3d-magnetic-piezo-documents.json (canonical JSON, byte for byte), which the route
//      tests run (test_studio_magnetic_piezo3d.py); the tree rows show the ports, flux walls, electrodes, supports,
//      frequencies and materials, the run rows name the kind;
//  R2  the setters refuse values outside their form in named words before the document changes;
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
let V,S,M,MO;
before(async()=>{
 V=await import(STATIC+'workspace-model3d-wave.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');MO=await import(STATIC+'workspace-model3d-modes.mjs');
});
const read=(dir,name)=>JSON.parse(fs.readFileSync(path.join(dir,name),'utf8'));
const example=name=>read(EXAMPLES,`${name}.json`);
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
// a base64 field read within its own bytes: Buffer.from may hand back a view into a shared pool (byteOffset, byteLength)
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const u32=b64=>{const b=Buffer.from(b64,'base64');return new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const text=d=>JSON.stringify(d);
const EXAMPLE={magnetostatics:'magnetostatics_iron_rod_in_solenoid',eddy:'eddy_current_coaxial_line',
 piezo_modes:'piezo_thickness_resonator',piezo_harmonic:'piezo_thickness_admittance'};
const RECORDS={magnetostatics:'model3d-magnetostatics-run-record.json',eddy:'model3d-eddy-current-run-record.json',
 piezo_modes:'model3d-piezo-modes-run-record.json',piezo_harmonic:'model3d-piezo-harmonic-run-record.json'};
/** An example's geometry without physics: Studio's start of a document before a kind is added. */
function bare(name){const d=example(name);delete d.physics;return d;}

test('K1: each setter and its removal gives the document back byte for byte',()=>{
 for(const [k,type] of [['magnetostatics',V.MAGNETOSTATICS],['eddy',V.EDDY],['piezo_modes',V.PIEZO_MODES],['piezo_harmonic',V.PIEZO_HARMONIC]]){
  const b=bare(EXAMPLE[k]),d=V.addWave(b,type).doc;
  assert.equal(Object.values(d.physics)[0].type,type);assert.equal(Object.keys(d.physics)[0],V.ENTRY_KEY[type]);
  assert.equal(text(V.removeWave(d).doc),text(b),k);
 }
 const coil={center:'0 mm, 0 mm',inner_radius:'2.2 mm',outer_radius:'2.5 mm',zmin:'0 mm',zmax:'0.5 mm',turns:'3',current:'5 A'};
 const a=example(EXAMPLE.magnetostatics);
 assert.equal(text(V.removeCoil(V.addCoil(a,'second',coil),'second')),text(a));
 assert.equal(text(V.setCoilValue(V.setCoilValue(a,'solenoid','current','5 A'),'solenoid','current','10 A')),text(a));
 assert.equal(text(V.setFluxWalls(V.setFluxWalls(a,'z0, z1'),'')),text(a));
 const conductor={region:'rod',terminals:'rod.bottom, rod.top',current:'2 A'};
 const ac=V.addConductor(V.setFluxWalls(a,'z0, z1'),'bar',conductor);
 assert.deepEqual(ac.physics.field.conductors.bar,{region:'rod',terminals:['rod.bottom','rod.top'],current:'2 A'});
 assert.equal(text(V.removeConductor(ac,'bar')),text(V.setFluxWalls(a,'z0, z1')));
 assert.equal(text(V.setRemanence(V.setRemanence(a,'air','0 T, 0 T, 1.2 T'),'air','')),text(a));
 assert.deepEqual(V.setRemanence(a,'air','0, 0, 1.2 T').materials.air.remanent_flux_density,['0 T','0 T','1.2 T']);
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(a,'air','relative_permeability','2'),'air','relative_permeability','')),text(a));
 const unBh=V.setBhModel(a,'iron',{initial_relative_permeability:'',saturation_flux_density:''});
 assert.equal(unBh.materials.iron.bh_model,undefined);
 assert.equal(text(V.setBhModel(unBh,'iron',{initial_relative_permeability:'1000',saturation_flux_density:'1.5 T'})),text(a));
 assert.equal(text(V.setBhModel(V.setBhModel(a,'iron',{initial_relative_permeability:'500',saturation_flux_density:'2 T'}),
  'iron',{initial_relative_permeability:'1000',saturation_flux_density:'1.5 T'})),text(a));
 const b=example(EXAMPLE.eddy);
 assert.equal(text(V.removeCoil(V.addCoil(b,'coil1',{...coil,inner_radius:'3.2 mm',outer_radius:'3.5 mm'}),'coil1')),text(b));
 assert.equal(text(V.removeConductor(V.addConductor(b,'second',conductor),'second')),text(b));
 for(const [key,v] of [['region','gap'],['terminals','rod.top, rod.bottom'],['current','3 A']])
  assert.equal(text(V.setConductorValue(V.setConductorValue(b,'inner',key,v),'inner',key,key==='terminals'?'rod.bottom, rod.top':key==='region'?'rod':'10 A')),text(b),key);
 assert.equal(text(V.setFrequency(V.setFrequency(b,'1 kHz'),b.physics.line.frequency)),text(b));
 assert.equal(text(V.setFluxWalls(V.setFluxWalls(b,'z0'),'z0, z1, shell.side')),text(b));
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(b,'copper','electrical_conductivity','1 S/m'),'copper','electrical_conductivity','5.8e7 S/m')),text(b));
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(b,'copper','relative_permeability','3'),'copper','relative_permeability','')),text(b));
 const c=example(EXAMPLE.piezo_modes);
 assert.equal(text(V.setWaveModeCount(V.setWaveModeCount(c,'7'),'2')),text(c));
 assert.equal(text(V.setElementOrder(V.setElementOrder(c,'1'),'2')),text(c));
 assert.equal(text(V.setSupport(V.setSupport(c,'z0','fixed'),'z0','')),text(c));
 assert.equal(text(V.setSupport(V.setSupport(c,'left','fixed'),'left','roller')),text(c));
 assert.equal(text(V.setGroundElectrodes(V.setGroundElectrodes(c,'z0, left'),'z0')),text(c));
 assert.equal(text(V.setTerminalElectrode(V.setTerminalElectrode(c,'right'),'z1')),text(c));
 assert.equal(V.setTerminalElectrode(c,'right').physics.thickness.terminal_electrode,'right');
 assert.deepEqual(V.setTerminalElectrode(c,'right').physics.thickness.ground_electrodes,['z0']);
 assert.equal(text(V.setFloatingElectrodes(V.setFloatingElectrodes(c,'left'),'')),text(c));
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(c,'pzt4','mass_density','7600 kg/m^3'),'pzt4','mass_density','7500 kg/m^3')),text(c));
 const d=example(EXAMPLE.piezo_harmonic);
 assert.equal(text(V.setFrequency(V.setFrequency(d,'0, 2 MHz'),'0.5, 1, 1.5, 2.5, 3 MHz')),text(d));
 assert.equal(text(V.setElectrodePotential(V.setElectrodePotential(d,'z1','2 V'),'z1','1 V')),text(d));
 assert.equal(text(V.setElectrodePotential(V.setElectrodePotential(d,'left','0 V'),'left','')),text(d));
 assert.equal(text(V.setFloatingElectrodes(V.setFloatingElectrodes(d,'left'),'')),text(d));
 assert.equal(text(V.setSupport(V.setSupport(d,'right','fixed'),'right','roller')),text(d));
 assert.equal(text(V.setElementOrder(V.setElementOrder(d,''),'2')),text(d));
});

test('K2 (I1): the setters write the documents the route tests run',()=>{
 const want=read(FIXTURES,'model3d-magnetic-piezo-documents.json');
 const got={magnetostatics:V.setCoilValue(example(EXAMPLE.magnetostatics),'solenoid','current','5 A'),
  eddy:V.setFrequency(example(EXAMPLE.eddy),'10 kHz'),
  piezo_modes:V.setWaveModeCount(example(EXAMPLE.piezo_modes),'3'),
  piezo_harmonic:V.setFrequency(example(EXAMPLE.piezo_harmonic),'0.5, 1, 1.5 MHz')};
 assert.deepEqual(Object.keys(got).sort(),Object.keys(want).sort());
 for(const k of Object.keys(want)){
  const x=S.canonicalJson(got[k]),y=S.canonicalJson(want[k]);
  console.log(`I1 ${k}: ${sha(x)} ${sha(y)} equal ${x===y}`);
  assert.equal(x,y,k);
  assert.notEqual(S.canonicalJson(example(EXAMPLE[k])),y,`${k}: the registered key changes the example`);
 }
});

test('K2: tree rows show ports, flux walls, electrodes, supports, frequencies and materials; run rows name the kind',()=>{
 const want=read(FIXTURES,'model3d-magnetic-piezo-documents.json');
 const rows=d=>Object.fromEntries(M.treeRows(d,null,null,null,{runs:[]}).map(r=>[r.key,r]));
 const a=rows(want.magnetostatics);
 assert.equal(a.wave.label,'Magnetostatics (3D)');assert.match(a.wave.note,/^1 port · every other outer face is natural/);
 assert.equal(a['wave:coil:solenoid'].note,'1 turn · 5 A · r 1.5 mm to 2 mm');
 assert.equal(a['wave:material'].note,'air μr 1 · iron B-H μi 1000, B_s 1.5 T');
 assert.equal(a.heat,undefined);
 const b=rows(want.eddy);
 assert.equal(b.wave.label,'Eddy currents (3D)');assert.equal(b['wave:frequency'].note,'10 kHz');
 assert.equal(b['wave:conductor:inner'].note,'rod · rod.bottom → rod.top · 10 A');
 assert.equal(b['wave:flux_walls'].note,'z0, z1, shell.side');
 assert.equal(b['wave:material'].note,'air σ 0 S/m, μr 1 · copper σ 5.8e7 S/m, μr 1');
 const c=rows(want.piezo_modes);
 assert.equal(c.wave.label,'Piezoelectric modes (3D)');assert.equal(c.wave.problem,false);
 assert.equal(c['wave:mode_count'].note,'3');assert.equal(c['wave:element_order'].note,'2');
 for(const s of ['left','right','bottom','top'])assert.equal(c[`wave:support:${s}`].note,`${s} · roller`);
 assert.equal(c['wave:ground_electrodes'].note,'z0');assert.equal(c['wave:terminal_electrode'].note,'z1');
 assert.equal(c['wave:material'].note,'ρ, tensors kept as written');
 const d=rows(want.piezo_harmonic);
 assert.equal(d.wave.label,'Piezoelectric response (3D)');assert.equal(d['wave:frequency'].note,'0.5, 1, 1.5 MHz');
 assert.equal(d['wave:potential:z0'].note,'z0 · 0 V');assert.equal(d['wave:potential:z1'].note,'z1 · 1 V');
 // a kind without its drive is marked on its row
 assert.equal(rows(V.addWave(bare(EXAMPLE.piezo_modes),V.PIEZO_MODES).doc).wave.problem,true);
 assert.equal(rows(V.addWave(bare(EXAMPLE.eddy),V.EDDY).doc).wave.note,'not set: add a coil or a conductor');
 const words={magnetostatics:'Magnetostatics · |B|',eddy:'Eddy currents · Z · |B|',piezo_modes:'Piezoelectric modes · f_r, f_a',
  piezo_harmonic:'Piezoelectric response · Y'};
 for(const [k,name] of Object.entries(RECORDS)){
  const r=read(FIXTURES,name),tree=M.treeRows(r.document,null,null,null,{runs:[r]});
  assert.equal(tree.at(-1).label,`Run 1 · ${words[k]}`);
 }
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.line.conductors.inner.terminals'}}).has('wave:conductor:inner'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.thickness.supports.left'}}).has('wave:support:left'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.thickness.terminal_electrode'}}).has('wave:terminal_electrode'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.drive.electric_potential.z1'}}).has('wave:potential:z1'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'materials.iron.bh_model.saturation_flux_density'}}).has('wave:material'));
});

test('R2: the setters refuse values outside their form in named words before the document changes',()=>{
 const a=example(EXAMPLE.magnetostatics),b=example(EXAMPLE.eddy),c=example(EXAMPLE.piezo_modes),d=example(EXAMPLE.piezo_harmonic);
 const before=[a,b,c,d].map(text);
 const two=/^A conductor takes two distinct terminal boundaries/;
 assert.throws(()=>V.addConductor(b,'x',{region:'rod',terminals:'rod.bottom',current:'1 A'}),{message:two});
 assert.throws(()=>V.addConductor(b,'x',{region:'rod',terminals:'rod.top, rod.top',current:'1 A'}),{message:two});
 assert.throws(()=>V.setConductorValue(b,'inner','terminals','rod.bottom, rod.top, gap.top'),{message:two});
 assert.throws(()=>V.addConductor(b,'inner',{region:'rod',terminals:'rod.bottom, rod.top',current:'1 A'}),{message:'There is already a conductor inner.'});
 assert.throws(()=>V.setConductorValue(b,'inner','current','0 A'),{message:'Current (amplitude) must be positive.'});
 assert.throws(()=>V.setMaterialValue(a,'air','relative_permeability','soft'),{message:'Enter Relative permeability μr as a number, such as 1.'});
 assert.throws(()=>V.setMaterialValue(a,'air','relative_permeability','0'),{message:'Relative permeability μr must be positive.'});
 assert.throws(()=>V.setMaterialValue(b,'copper','relative_permeability','-2'),{message:'Relative permeability μr must be positive.'});
 assert.throws(()=>V.setMaterialValue(b,'copper','electrical_conductivity','-1 S/m'),{message:'Electrical conductivity σ must not be negative.'});
 assert.throws(()=>V.setBhModel(a,'iron',{initial_relative_permeability:'1000',saturation_flux_density:'-1.5 T'}),{message:'Saturation flux density B_s must be positive.'});
 assert.throws(()=>V.setBhModel(a,'iron',{initial_relative_permeability:'1',saturation_flux_density:'1.5 T'}),{message:'Initial relative permeability μi must be above 1.'});
 assert.throws(()=>V.setRemanence(a,'air','0 T, 1 T'),{message:'Enter B_r as three components x, y, z, such as 0 T, 0 T, 1.2 T.'});
 assert.throws(()=>V.setMaterialValue(a,'air','electrical_conductivity','1 S/m'),{message:'Add Induction heating (3D) or Eddy currents (3D) first (Electrical conductivity σ).'});
 assert.throws(()=>V.setFrequency(a,'1 kHz'),{message:/^Add Driven guide \(3D\), Induction heating \(3D\)|^Add .* first \(frequency\)\.$/});
 assert.throws(()=>V.setFrequency(b,'0 Hz'),{message:'A frequency must be positive.'});
 assert.throws(()=>V.setFrequency(b,'-10 kHz'),{message:'A frequency must be positive.'});
 assert.throws(()=>V.setFrequency(b,'1, 2 kHz'),{message:'Eddy currents (3D) takes one frequency.'});
 assert.throws(()=>V.setFrequency(d,'0.5, -1 MHz'),{message:'A frequency must not be negative.'});
 assert.equal(Object.values(V.setFrequency(d,'0 Hz').physics)[0].frequency,'0 Hz');   // the static solve
 assert.throws(()=>V.setGroundElectrodes(c,'z0, z0'),{message:'z0 is listed twice.'});
 assert.throws(()=>V.setFloatingElectrodes(d,'left, left'),{message:'left is listed twice.'});
 assert.throws(()=>V.setTerminalElectrode(c,'z0'),{message:'z0 is already a ground electrode; a boundary is one electrode.'});
 assert.throws(()=>V.setGroundElectrodes(c,'z0, z1'),{message:'z1 is already the terminal electrode; a boundary is one electrode.'});
 assert.throws(()=>V.setFloatingElectrodes(d,'z1'),{message:'z1 is already an electrode with a voltage; a boundary is one electrode.'});
 assert.throws(()=>V.setTerminalElectrode(c,'z1, left'),{message:'The terminal electrode is one boundary.'});
 assert.throws(()=>V.setWaveModeCount(c,'0'),{message:'The mode count is a whole number from 1 to 100.'});
 assert.throws(()=>V.setWaveModeCount(c,'101'),{message:'The mode count is a whole number from 1 to 100.'});
 assert.throws(()=>V.setElementOrder(c,'3'),{message:'The element order is 1 or 2.'});
 assert.throws(()=>V.setElementOrder(d,'0'),{message:'The element order is 1 or 2.'});
 assert.throws(()=>V.setMaterialValue(c,'pzt4','mass_density','-7500 kg/m^3'),{message:'Mass density ρ must be positive.'});
 assert.throws(()=>V.setSupport(c,'left','pinned'),{message:'A support is fixed or roller.'});
 assert.throws(()=>V.setElectrodePotential(d,'z1','1 A'),{message:'A is not a unit of electrode voltage (V, mV, kV, uV).'});
 assert.throws(()=>V.setGroundElectrodes(d,'z0'),{message:'Add Piezoelectric modes (3D) first (Ground electrodes).'});
 assert.deepEqual([a,b,c,d].map(text),before);
});

test('K5: version 2 digests; a Studio before this change refuses each new session in its own words',async()=>{
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const before=source.split('\n').filter(l=>!/^ \{kind:(MAGNETOSTATICS|EDDY|PIEZO_MODES|PIEZO_HARMONIC|TOPOLOGY|CONJUGATE|STOKES3D|NAVIER_STOKES3D|EXPLICIT|MOISTURE|HYGROTHERMAL|PRESTRESSED|CELL_STIFFNESS|CELL_CONDUCTIVITY|THERMO_STEADY|THERMO_TRANSIENT|ROTATING)_KIND,/.test(l)&&!/^ \/\/ (M2|R12|C1|3D flow|X1|thermoelectric): /.test(l)).join('\n')
  .replace(/^( \{kind:AMODES_KIND,.*\}),$/m,'$1]);')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(before,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,before);
  const Old=await import(pathToFileURL(file).href);
  assert.equal(Old.MODEL3D_KINDS.length,S.MODEL3D_KINDS.length-17);   // the four kinds of M2, since R12 topology and since C1 conjugate heat, the two flow kinds, X1 explicit dynamics, the two moisture, two cell and two thermoelectric kinds, and a spinning component
  for(const [k,name] of Object.entries(RECORDS)){
   const r=read(FIXTURES,name),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
   const again=S.writeModel3dSession(back.document,back.view,back.runs);
   console.log(`K5 ${k}: ${sha(t)} ${sha(again)} equal ${t===again}`);
   assert.equal(back.version,2);assert.equal(t,again);
   assert.equal(S.canonicalDigest(back.runs[0].values),S.canonicalDigest(r.values));
   assert.equal(S.canonicalDigest(back.runs[0].surface),S.canonicalDigest(r.surface));
   assert.equal(S.canonicalJson(back.document),S.canonicalJson(r.document));
   assert.equal(S.canonicalJson(back.runs[0].document),S.canonicalJson(r.document));
   const kind=Object.values(r.document.physics)[0].type;
   assert.throws(()=>Old.readModel3dSession(JSON.parse(t)),{message:new RegExp(`^This model3d session holds a ${kind.replace('.','\\.')} document, which this Studio does not run; it runs `)});
  }
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('K6: the drawn surface is the record\'s arrays for each field and menu entry',()=>{
 const tri=(r,values)=>{const ix=u32(r.surface.indices),n=ix.length/3,out=new Float32Array(3*n);
  for(let t=0;t<n;t++)for(let j=0;j<3;j++)out[3*t+j]=values[t];return out;};
 const same=(a,b)=>{assert.equal(a.length,b.length);for(let k=0;k<a.length;k++)assert.ok(Object.is(a[k],b[k])||a[k]===b[k],k);};
 for(const k of ['magnetostatics','eddy']){
  const r=read(FIXTURES,RECORDS[k]),qs=V.QUANTITIES[r.result];
  assert.equal(qs[0].field,'magnetic_flux_density_magnitude');assert.equal(V.menuOf(r).length,0);
  for(const q of qs){const s=V.waveSurface(r,q.field);same(f32(s.temperature),tri(r,f32(r.surface[q.field])));
   assert.equal(s.temperature_max.unit,q.unit);}
 }
 const units=Object.fromEntries(Object.values(V.QUANTITIES).flat().map(q=>[q.field,q.unit]));
 assert.equal(units.magnetic_field_magnitude,'A/m');assert.equal(units.current_density_magnitude,'A/m²');assert.equal(units.joule_power_density,'W/m³');
 // piezoelectric modes: each mode's shape, drawn deformed as a natural frequency is
 const c=read(FIXTURES,RECORDS.piezo_modes),shapes=f32(c.surface.mode_shapes),nm=c.values.modes.length,per=shapes.length/nm,rest=f32(c.surface.positions);
 assert.equal(V.menuOf(c).length,3);assert.equal(V.menuWord(c),'Mode');
 for(let j=1;j<=nm;j++){
  const phi=shapes.subarray((j-1)*per,j*per),scale=MO.modeScale(c,j);
  V.QUANTITIES[V.PIEZO_MODES_RECORD].forEach((q,k)=>{
   const s=V.waveSurface(c,q.field,j),want=new Float32Array(per/3);
   for(let i=0;i<want.length;i++)want[i]=k===0?Math.hypot(phi[3*i],phi[3*i+1],phi[3*i+2]):phi[3*i+k-1];
   same(f32(s.temperature),want);same(V.recordValues(c,q.field,j),want);
   same(f32(s.rest_positions),rest);
   same(f32(s.positions),Float32Array.from(rest,(x,i)=>x+scale*phi[i]));
   assert.equal(s.temperature_max.unit,'relative');
  });
 }
 assert.throws(()=>V.waveSurface(c,'mode_shape_magnitude',4),{message:'mode: 1 to 3'});
 // piezoelectric response: each frequency's |u|, |φ| and arg φ per surface node
 const d=read(FIXTURES,RECORDS.piezo_harmonic),ff=f32(d.surface.frequency_fields),nf=d.values.frequencies.length,pn=ff.length/nf/3;
 assert.equal(V.menuOf(d).length,3);assert.equal(V.menuWord(d),'Frequency');
 for(let j=1;j<=nf;j++)V.QUANTITIES[V.PIEZO_HARMONIC_RECORD].forEach((q,k)=>{
  const s=V.waveSurface(d,q.field,j);same(f32(s.temperature),ff.subarray(((j-1)*3+k)*pn,((j-1)*3+k+1)*pn));});
 assert.throws(()=>V.waveSurface(d,'displacement_magnitude',4),{message:'frequency: 1 to 3'});
 assert.throws(()=>V.waveSurface(d,'displacement_magnitude',0),{message:'frequency: 1 to 3'});
 // the values tables read the record's values
 const a=read(FIXTURES,RECORDS.magnetostatics),va=V.waveValueRows(a.values,a.result);
 assert.deepEqual(va[0],['Flux linkage, solenoid (5 A)',`${Number(a.values.ports[0].flux_linkage.value.toPrecision(6))} Wb`]);
 assert.ok(va.some(([l])=>l==='Magnetic coenergy'));assert.ok(!va.some(([l])=>/^L\[/.test(l)));   // nonlinear: no inductance matrix
 assert.ok(va.some(([l,v])=>l==='Newton iterations'&&v===String(a.values.newton.iterations)));
 const b=read(FIXTURES,RECORDS.eddy),vb=V.waveValueRows(b.values,b.result),z=b.values.impedance_matrix[0][0];
 assert.deepEqual(vb[0],['Frequency','10 kHz']);
 assert.deepEqual(vb[1],['Impedance Z[inner, inner]',`${Number(z.re.toPrecision(6))} − ${Number(Math.abs(z.im).toPrecision(6))}i Ω (|·| ${Number(z.magnitude.toPrecision(6))} Ω, ${Number(z.phase_degrees.toPrecision(5))}°)`]);
 assert.ok(vb.some(([l,v])=>l==='L[inner, inner]'&&v===`${Number(b.values.inductance_matrix.values[0][0].toPrecision(6))} H`));
 const vc=V.waveValueRows(c.values,c.result);
 assert.deepEqual(vc.slice(6,9).map(x=>x[0]),['Mode 2: Resonance f_r','Mode 2: Antiresonance f_a','Mode 2: k²']);
 assert.equal(vc[8][1],String(Number((c.values.modes[1].electromechanical_coupling_factor.value**2).toPrecision(6))));
 const vd=V.waveValueRows(d.values,d.result),y=d.values.frequencies[0].admittance;
 assert.deepEqual(vd[0],['Driven electrode','z1']);
 assert.deepEqual(vd[2],['Admittance Y at 500 kHz',`${Number(y.re.toPrecision(6))} − ${Number(Math.abs(y.im).toPrecision(6))}i S (|·| ${Number(y.magnitude.toPrecision(6))} S, -90°)`]);
});

test('K9: the English and Korean words have equal key sets, every Korean entry with Hangul',()=>{
 const en=Object.keys(V.STRINGS.en).sort(),ko=Object.keys(V.STRINGS.ko).sort();
 assert.deepEqual(en,ko);
 for(const [k,v] of Object.entries(V.STRINGS.ko))assert.match(v,/[\uac00-\ud7a3]/,k);
 for(const k of ['magnetostatics','eddy','piezo_modes','piezo_harmonic','conductor','ground_electrodes','terminal_electrode','admittance'])
  assert.ok(k in V.STRINGS.ko,k);
});
