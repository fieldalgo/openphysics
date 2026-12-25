// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A number typed as ".5" or "5." is written into the document as the reader takes it, "0.5" and "5", by every page that
// writes the typed text (workspace-number.mjs). The grammar is physmat.units'.
const {test,before}=require('node:test');const assert=require('node:assert/strict');const fs=require('node:fs');const path=require('node:path');
const STATIC=path.join(__dirname,'../../packages/simcase/src/simcase/studio/static');
const M={};
before(async()=>{for(const n of ['number','model3d','model3d-joule','model3d-modes','model3d-moisture-edit','model3d-nonlinear','model3d-stress','model3d-structure','model3d-transient','model3d-wave','model3d-explicit','magnetics2d','physics2d-flow','physics2d-conjugate','physics2d-porous','physics2d-semiconductor','physics2d-solids','physics2d-acoustics','physics2d-electrochem','shell'])
 M[n]=await import(require('node:url').pathToFileURL(path.join(STATIC,`workspace-${n}.mjs`)).href);});
const READER=/^[+-]?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)? \S/;                              // physmat.units._QTY
const doc=(type,entry={},key='s')=>({openphysics:'0.3',materials:{m:{youngs_modulus:'1 GPa',poisson_ratio:0.3}},geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',background:{material:'m'},
 domain:{xmin:0,xmax:1,ymin:0,ymax:1,zmin:0,zmax:1},features:[]}}},physics:{[key]:{type,...entry}}});

test('the written number',()=>{
 const w=M.number.writtenNumber,q=M.number.writtenQuantity;
 for(const [typed,want] of [['.5','0.5'],['5.','5'],['-.5e-3','-0.5e-3'],['1.e3','1e3'],['+5.','+5'],['0.5','0.5'],['12','12'],['1E3','1E3'],[' 7.25 ','7.25'],['.','.'],['a.b','a.b'],['1.2.3','1.2.3']])assert.equal(w(typed),want);
 for(const [typed,want] of [['.5 mm','0.5 mm'],['5. um','5 um'],['.5 * w','.5 * w'],['t_ox','t_ox'],['100 - .5','100 - .5'],['5 / 2','5 / 2']])assert.equal(q(typed),want);
});

test('every setter that writes typed text writes a number the reader takes',()=>{
 const heat=doc('thermal.steady3d',{},'heat'),stress=doc('mechanics.thermoelastic3d',{supports:{}},'heat'),joule=doc('joule.steady3d',{prescribed_electric_potential:{}},'heat');
 const solid=doc('mechanics.elasticity3d',{supports:{}}),modes=doc('mechanics.modes3d',{supports:{},mode_count:3}),contact=doc('mechanics.contact3d',{supports:{},contact:{}});
 const sound=doc('acoustics.pressure3d',{frequency:'1 Hz'}),warm=doc('thermal.transient3d',{},'heat');
 const cases=n=>[
  ['K',()=>M.model3d.setFixedTemperature(heat,'z0',`${n} K`).physics.heat.prescribed_temperature.z0],
  ['W/m^3',()=>M.model3d.setHeatSource(heat,'r',n).physics.heat.heat_source_density.r],
  ['W/(m K)',()=>M.model3d.setConductivity(heat,'m',n).materials.m.thermal_conductivity],
  ['um',()=>M.model3d.parseLength(`${n} um`,'mm').value],
  ['um',()=>M.model3d.addParameter(heat,'t',`${n} um`).geometry.parameters.t.value],
  ['um',()=>M.model3d.setParameter(M.model3d.addParameter(heat,'t','1 um'),'t',`${n} um`).geometry.parameters.t.value],
  ['V',()=>M['model3d-joule'].setPotential(joule,'z1',n).physics.heat.prescribed_electric_potential.z1],
  ['S/m',()=>M['model3d-joule'].setElectricalConductivity(joule,'m',n).materials.m.electrical_conductivity],
  ['GPa',()=>M['model3d-stress'].setYoungsModulus(stress,'m',`${n} GPa`).materials.m.youngs_modulus],
  ['ppm/K',()=>M['model3d-stress'].setExpansionCoefficient(stress,'m',`${n} ppm/K`).materials.m.linear_expansion_coefficient],
  ['MPa',()=>M['model3d-structure'].setGaugePressure(solid,'z1',`${n} MPa`).physics.s.gauge_pressure.z1],
  ['kg/m^3',()=>M['model3d-modes'].setMassDensity(modes,'m',n).materials.m.mass_density],
  ['mm',()=>M['model3d-nonlinear'].setPrescribedDisplacement(contact,'z1',{x:'',y:'',z:`${n} mm`}).physics.s.prescribed_displacement.z1],
  ['Hz',()=>M['model3d-wave'].setFrequency(sound,`${n} Hz`).physics.s.frequency],
  ['m/s',()=>M['model3d-wave'].setMaterialValue(sound,'m','speed_of_sound',n).materials.m.speed_of_sound]];
 for(const [typed,want] of [['5.','5'],['55.','55']])for(const [unit,run] of cases(typed)){
  const got=run(),text=typeof got==='object'?Object.values(got).find(v=>String(v).startsWith(want)):got;
  assert.equal(text,`${want} ${unit}`);assert.match(text,READER);
 }
 for(const [unit,run] of cases('.5').slice(1)){                                              // a fixed temperature starts at 1 K
  const got=run(),text=typeof got==='object'?Object.values(got).find(v=>String(v).startsWith('0.5')):got;
  assert.equal(text,`0.5 ${unit}`);
 }
 assert.equal(M['model3d-transient'].setInitialTemperature(warm,'300.').physics.heat.initial_temperature,'300 K');
 assert.equal(M['model3d-transient'].setHeatCapacity(warm,'m','.5e7 J/(m³ K)').materials.m.volumetric_heat_capacity,'0.5e7 J/(m^3 K)');
});

test('the 2D physics adapters write a quantity the reader takes',()=>{
 for(const [typed,want] of [['.5','0.5'],['5.','5']]){
  for(const n of ['conjugate','porous','semiconductor'])assert.equal(M[`physics2d-${n}`].quantity(`${typed} m`,'length','the size').text,`${want} m`,n);
  assert.equal(M['physics2d-acoustics'].quantity(`${typed} m`,'length','the size'),`${want} m`,'acoustics');
  assert.equal(M['physics2d-electrochem'].quantity(`${typed} m`,'length','the size'),`${want} m`,'electrochem');
  assert.equal(M['physics2d-solids'].quantity(`${typed} mm`,M['physics2d-solids'].UNITS.length,'the size'),`${want} mm`);
 }
});

test('no page module writes a matched number as it was typed',()=>{
 for(const file of fs.readdirSync(STATIC).filter(f=>/^workspace-(model3d.*|magnetics2d|physics2d.*|shell)\.mjs$/.test(f))){
  const source=fs.readFileSync(path.join(STATIC,file),'utf8');
  assert.doesNotMatch(source,/`\$\{(?:m|q)\[1\]\} (?:\$\{(?:unit|u|q\[2\]|m\[2\]\.trim\(\))\}|%)`/,file);
 }
});
