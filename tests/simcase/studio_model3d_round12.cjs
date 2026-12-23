// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's round-twelve engines (R12): narrow ducts of Acoustic pressure and Topology optimization
// (mechanics.topology3d) in workspace-model3d-wave.mjs, the documents the setters write, the records in a session,
// their surfaces.
// Pre-registered (fixed before implementation, 2026-12-21; never loosened):
//  S1  the setters alone, from the shipped examples, write (n1) and (t1) of
//      studio_session_fixtures/model3d-round12-documents.json (canonical JSON, byte for byte);
//  K1  each new setter and its removal gives the document back byte for byte;
//  K2  the tree rows show the narrow ducts and the gas properties; the topology supports, tractions, body force,
//      volume fraction, filter radius and limits; the run rows name the kind;
//  K3  the setters refuse values outside their form in named words before the document changes;
//  K5  version 2 write → read → write digests equal for the topology record and an (n1) record; the session module
//      without the topology row refuses a topology session in its own words and reads the (n1) session;
//  K6  the drawn surface is the record's arrays for each topology field;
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
const example=name=>{
 const d=read(EXAMPLES,`${name}.json`);
 // the mesh and updates the example had when these checks were registered; it is shipped on 0.1 m with 60 updates
 if(name==='topology_cantilever3d'){d.mesh.element_size='0.125 m';d.physics.design.iteration_limit=100;}
 return d;
};
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
// a base64 field read within its own bytes (Buffer.from may hand back a view into a shared pool)
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const u32=b64=>{const b=Buffer.from(b64,'base64');return new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const text=d=>JSON.stringify(d);
const RECORDS={narrow:'model3d-narrow-duct-run-record.json',topology:'model3d-topology-run-record.json'};
const GAS=['dynamic_viscosity','thermal_conductivity','specific_heat_capacity'];

test('S1: the setters write the documents the route tests run',()=>{
 const want=read(FIXTURES,'model3d-round12-documents.json');
 const n0=example('acoustic_narrow_slit_duct');delete n0.physics.response.narrow_ducts;for(const k of GAS)delete n0.materials.vent_air[k];
 let n=V.setNarrowDuct(n0,'vent_air',{cross_section:'slit',size:'20 um',ambient_temperature:'293.15 K'});
 n=V.setMaterialValue(n,'vent_air','dynamic_viscosity','1.81e-5 Pa s');n=V.setMaterialValue(n,'vent_air','thermal_conductivity','0.0257 W/(m K)');
 n=V.setMaterialValue(n,'vent_air','specific_heat_capacity','1005 J/(kg K)');
 const t0=example('topology_cantilever3d');delete t0.physics;
 let t=V.addWave(t0,V.TOPOLOGY).doc;
 t=V.setSupport(t,'left','fixed');t=V.setTraction(t,'right','0 MPa, -1 MPa, 0 MPa');t=V.setTopologyValue(t,'volume_fraction','0.3');
 t=V.setTopologyValue(t,'filter_radius','0.15 m');t=V.setTopologyValue(t,'iteration_limit','100');
 const got={narrow:n,topology:t};
 assert.deepEqual(Object.keys(got).sort(),Object.keys(want).sort());
 for(const k of Object.keys(want)){
  const x=S.canonicalJson(got[k]),y=S.canonicalJson(want[k]);
  console.log(`S1 ${k}: ${sha(x)} ${sha(y)} equal ${x===y}`);
  assert.equal(x,y,k);
 }
});

test('K1: each setter and its removal gives the document back byte for byte',()=>{
 const n=example('acoustic_narrow_slit_duct');
 assert.equal(text(V.removeNarrowDuct(V.setNarrowDuct(n,'air',{cross_section:'circle',size:'0.2 mm',ambient_temperature:'300 K'}),'air')),text(n));
 assert.deepEqual(V.setNarrowDuct(n,'air',{cross_section:'circle',size:'0.2 mm',ambient_temperature:'300 K'}).physics.response.narrow_ducts.air,
  {cross_section:'circle',radius:'0.2 mm',ambient_temperature:'300 K'});
 assert.equal(text(V.setNarrowDuct(V.setNarrowDuct(n,'vent_air',{cross_section:'slit',size:'30 um',ambient_temperature:'293.15 K'}),'vent_air',
  {cross_section:'slit',size:'20 um',ambient_temperature:'293.15 K'})),text(n));
 for(const [k,v,back] of [['dynamic_viscosity','2e-5 Pa s','1.81e-5 Pa s'],['thermal_conductivity','0.03 W/(m K)','0.0257 W/(m K)'],['specific_heat_capacity','1000 J/(kg K)','1005 J/(kg K)']])
  assert.equal(text(V.setMaterialValue(V.setMaterialValue(n,'vent_air',k,v),'vent_air',k,back)),text(n),k);
 assert.equal(text(V.setMaterialValue(V.setMaterialValue(n,'air','dynamic_viscosity','1.8e-5 Pa s'),'air','dynamic_viscosity','')),text(n));
 const t=example('topology_cantilever3d'),bare=example('topology_cantilever3d');delete bare.physics;
 assert.equal(text(V.removeWave(V.addWave(bare,V.TOPOLOGY).doc).doc),text(bare));
 assert.equal(text(V.setSupport(V.setSupport(t,'bottom','fixed'),'bottom','')),text(t));
 assert.equal(text(V.setTraction(V.setTraction(t,'top','0 MPa, 0 MPa, 1 MPa'),'top','')),text(t));
 assert.equal(text(V.setTraction(V.setTraction(t,'right','0 MPa, -2 MPa, 0 MPa'),'right','0 MPa, -1 MPa, 0 MPa')),text(t));
 assert.equal(text(V.setBodyForce(V.setBodyForce(t,'0 N/m^3, 0 N/m^3, -77000 N/m^3'),'')),text(t));
 for(const [k,v] of [['penalization_exponent','2'],['minimum_stiffness_ratio','1e-6'],['move_limit','0.1'],['relative_tolerance','0.005']])
  assert.equal(text(V.setTopologyValue(V.setTopologyValue(t,k,v),k,'')),text(t),k);
 assert.equal(text(V.setTopologyValue(V.setTopologyValue(t,'volume_fraction','0.4'),'volume_fraction','0.3')),text(t));
 assert.equal(text(V.setTopologyValue(V.setTopologyValue(t,'filter_radius','0.2 m'),'filter_radius','0.15 m')),text(t));
 assert.equal(text(V.setTopologyValue(V.setTopologyValue(t,'iteration_limit','50'),'iteration_limit','100')),text(t));
});

test('K2: tree rows; run rows name the kind',()=>{
 const want=read(FIXTURES,'model3d-round12-documents.json');
 const rows=d=>Object.fromEntries(M.treeRows(d,null,null,null,{runs:[]}).map(r=>[r.key,r]));
 const n=rows(want.narrow);
 assert.equal(n['wave:narrow:vent_air'].note,'vent_air · slit 20 um · 293.15 K');
 assert.equal(n['wave:material'].note,'c, ρ, η, κ, c_p');
 const t=rows(want.topology);
 assert.equal(t.wave.label,'Topology optimization (3D)');assert.equal(t.wave.problem,false);
 assert.equal(t['wave:support:left'].note,'left · fixed');
 assert.equal(t['wave:traction:right'].note,'right · (0 MPa, -1 MPa, 0 MPa)');
 assert.equal(t['wave:volume_fraction'].note,'0.3');assert.equal(t['wave:filter_radius'].note,'0.15 m');
 assert.equal(t['wave:optimizer'].note,'p 3 · iteration limit 100');
 assert.equal(t['wave:material'].note,'E and ν from the material');
 const bare=example('topology_cantilever3d');delete bare.physics;
 const fresh=rows(V.addWave(bare,V.TOPOLOGY).doc);
 assert.equal(fresh.wave.note,'not set: add a fixed support');assert.equal(fresh.wave.problem,true);
 assert.equal(fresh['wave:filter_radius'].problem,true);
 const words={narrow:'Acoustic pressure · SPL',topology:'Topology optimization · ρ'};
 for(const [k,name] of Object.entries(RECORDS)){
  const r=read(FIXTURES,name),tree=M.treeRows(r.document,null,null,null,{runs:[r]});
  assert.equal(tree.at(-1).label,`Run 1 · ${words[k]}`);
 }
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.response.narrow_ducts.vent_air.gap'}}).has('wave:narrow:vent_air'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.design.traction.right'}}).has('wave:traction:right'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.design.volume_fraction'}}).has('wave:volume_fraction'));
 assert.ok(V.markedWaveRows({run:{ok:false,path:'physics.design.iteration_limit'}}).has('wave:optimizer'));
});

test('K3: the setters refuse values outside their form in named words before the document changes',()=>{
 const n=example('acoustic_narrow_slit_duct'),t=example('topology_cantilever3d'),before=[n,t].map(text);
 const duct=(v)=>V.setNarrowDuct(n,'vent_air',{cross_section:'slit',size:'20 um',ambient_temperature:'293.15 K',...v});
 assert.throws(()=>duct({cross_section:'square'}),{message:'A narrow duct\'s cross-section is circle or slit.'});
 assert.throws(()=>duct({size:'0 um'}),{message:'Gap (full width) must be positive.'});
 assert.throws(()=>duct({cross_section:'circle',size:'-1 mm'}),{message:'Radius must be positive.'});
 assert.throws(()=>duct({ambient_temperature:'0 K'}),{message:'Ambient temperature must be positive.'});
 assert.throws(()=>V.setMaterialValue(n,'vent_air','dynamic_viscosity','-1e-5 Pa s'),{message:'Dynamic viscosity η must be positive.'});
 assert.throws(()=>V.setMaterialValue(n,'vent_air','specific_heat_capacity','-1 J/(kg K)'),{message:'Specific heat capacity c_p must be positive.'});
 assert.throws(()=>V.setMaterialValue(n,'vent_air','thermal_conductivity','-1 W/(m K)'),{message:'Thermal conductivity k must be positive.'});
 assert.throws(()=>V.setSupport(t,'left','roller'),{message:/^Topology optimization \(3D\) takes fixed supports only/});
 for(const v of ['0','1','1.2','-0.1'])assert.throws(()=>V.setTopologyValue(t,'volume_fraction',v),{message:'Volume fraction is between 0 and 1 (both excluded).'});
 assert.throws(()=>V.setTopologyValue(t,'filter_radius','0 m'),{message:'Filter radius must be positive.'});
 assert.throws(()=>V.setTopologyValue(t,'penalization_exponent','0.5'),{message:'Penalization p is at least 1.'});
 assert.throws(()=>V.setTopologyValue(t,'iteration_limit','1001'),{message:'Iteration limit is a whole number from 0 to 1000.'});
 assert.throws(()=>V.setTopologyValue(t,'iteration_limit','2.5'),{message:'Iteration limit is a whole number from 0 to 1000.'});
 assert.throws(()=>V.setTopologyValue(t,'volume_fraction',''),{message:'Volume fraction is required.'});
 assert.throws(()=>V.setTraction(t,'right','0 MPa, -1 MPa'),{message:/^Enter traction as three components x, y, z/});
 assert.throws(()=>V.setNarrowDuct(t,'steel',{cross_section:'slit',size:'1 um',ambient_temperature:'300 K'}),{message:'Add Acoustic pressure (3D) first (Narrow duct).'});
 assert.deepEqual([n,t].map(text),before);
});

test('K5: version 2 digests; a Studio before this change refuses a topology session and reads a narrow-duct one',async()=>{
 const source=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-session.mjs'),'utf8');
 const before=source.split('\n').filter(l=>!/^ \{kind:(TOPOLOGY|CONJUGATE|STOKES3D|NAVIER_STOKES3D|EXPLICIT|MOVING|MOISTURE|HYGROTHERMAL|PRESTRESSED|CELL_STIFFNESS|CELL_CONDUCTIVITY|THERMO_STEADY|THERMO_TRANSIENT|ROTATING)_KIND,/.test(l)&&!/^ \/\/ (R12|C1|3D flow|X1|moving conductors|thermoelectric): /.test(l)).join('\n')
  .replace(/^( \{kind:PIEZO_HARMONIC_KIND,.*\}),$/m,'$1]);')
  .replace(/from '\.\//g,`from '${pathToFileURL(STATIC_DIR).href}/`);
 assert.notEqual(before,source);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'model3d-before-'));
 try{
  const file=path.join(dir,'session-before.mjs');fs.writeFileSync(file,before);
  const Old=await import(pathToFileURL(file).href);
  assert.equal(Old.MODEL3D_KINDS.length,S.MODEL3D_KINDS.length-13);   // topology and, since C1, conjugate heat, the two flow kinds, moving conductors and X1 explicit dynamics
  for(const [k,name] of Object.entries(RECORDS)){
   const r=read(FIXTURES,name),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
   const again=S.writeModel3dSession(back.document,back.view,back.runs);
   console.log(`K5 ${k}: ${sha(t)} ${sha(again)} equal ${t===again}`);
   assert.equal(back.version,2);assert.equal(t,again);
   assert.equal(S.canonicalDigest(back.runs[0].values),S.canonicalDigest(r.values));
   assert.equal(S.canonicalDigest(back.runs[0].surface),S.canonicalDigest(r.surface));
   assert.equal(S.canonicalJson(back.document),S.canonicalJson(r.document));
   if(k==='topology')assert.throws(()=>Old.readModel3dSession(JSON.parse(t)),{message:/^This model3d session holds a mechanics\.topology3d document, which this Studio does not run; it runs /});
   else assert.equal(S.canonicalJson(Old.readModel3dSession(JSON.parse(t)).document),S.canonicalJson(r.document));
  }
 }finally{fs.rmSync(dir,{recursive:true,force:true});}
});

test('K6: the drawn surface is the record\'s arrays for each topology field',()=>{
 const r=read(FIXTURES,RECORDS.topology);
 const tri=values=>{const ix=u32(r.surface.indices),n=ix.length/3,out=new Float32Array(3*n);
  for(let t=0;t<n;t++)for(let j=0;j<3;j++)out[3*t+j]=values[t];return out;};
 const same=(a,b)=>{assert.equal(a.length,b.length);for(let k=0;k<a.length;k++)assert.ok(Object.is(a[k],b[k])||a[k]===b[k],k);};
 assert.equal(V.QUANTITIES[V.TOPOLOGY_RECORD][0].field,'filtered_density');assert.equal(V.menuOf(r).length,0);
 for(const q of V.QUANTITIES[V.TOPOLOGY_RECORD]){
  const s=V.waveSurface(r,q.field),want=q.where==='triangles'?tri(f32(r.surface[q.field])):f32(r.surface[q.field]);
  same(f32(s.temperature),want);assert.equal(s.temperature_max.unit,q.unit);
 }
 const rows=V.waveValueRows(r.values,r.result);
 assert.deepEqual(rows[0],['Compliance at the start',`${Number(r.values.initial_compliance.value.toPrecision(6))} J`]);
 assert.deepEqual(rows[2],['Updates',`${r.values.iterations} (stopped: ${r.values.reason})`]);
 const n=read(FIXTURES,RECORDS.narrow),nrows=V.waveValueRows(n.values,n.result),x=n.values.narrow_ducts.vent_air.effective_fluid[0];
 assert.ok(nrows.some(([l,v])=>l==='Effective density ρ_eff, vent_air at 2 kHz'&&v.startsWith(`${Number(x.mass_density.re.toPrecision(6))} + ${Number(x.mass_density.im.toPrecision(6))}i kg/m³`)));
 assert.ok(nrows.some(([l])=>l==='Effective bulk modulus K_eff, vent_air at 2 kHz'));
});

test('K9: the English and Korean words have equal key sets, every Korean entry with Hangul',()=>{
 assert.deepEqual(Object.keys(V.STRINGS.en).sort(),Object.keys(V.STRINGS.ko).sort());
 for(const [k,v] of Object.entries(V.STRINGS.ko))assert.match(v,/[\uac00-\ud7a3]/,k);
 for(const k of ['topology','narrow_duct','filtered_density','volume_fraction','effective_density'])assert.ok(k in V.STRINGS.ko,k);
});
