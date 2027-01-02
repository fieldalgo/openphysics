// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A layer whose region is its material, changed to another material while another layer keeps the old one, leaves
// the values that belong to the old material (porous_regions, narrow_ducts, material_axes) with it, and the notice
// says they no longer reach the layer (workspace-model3d.mjs layerRegionSplit). Given to the new material, the server
// refused each of the review's three shipped examples, all accepted before the split:
//  porous_impedance_tube, the foam sample in two layers, one changed to a new gas: porous_regions.gas2 E-CONTRACT;
//  acoustic_narrow_slit_duct, the vent in two layers, one changed to a gas of density and speed of sound:
//  narrow_ducts E-PROPERTY-MISSING; thermal_chip_stack3d, silicon with three conductivities and material_axes, the
//  chip in two layers, one changed to an isotropic material: material_axes E-CONTRACT. The heat source still splits.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const example=n=>JSON.parse(fs.readFileSync(path.join(__dirname,'..','..','examples','simcase',`${n}.json`),'utf8'));
const comp=d=>Object.values(d.geometry.components)[0];
const material=(d,j,m)=>M.editField(d,{key:`features[0].layers[${j}].material`,kind:'material'},m);

test('porous_impedance_tube: half of the foam made a new gas keeps porous_regions on foam',()=>{
 const d=example('porous_impedance_tube');
 comp(d).features[0].layers=[{name:'gas',thickness:36,material:'air'},{name:'s1',thickness:12,material:'foam'},{name:'s2',thickness:12,material:'foam'}];
 d.materials.gas2=JSON.parse(JSON.stringify(d.materials.air));
 const r=material(d,2,'gas2');
 assert.deepEqual(Object.keys(r.doc.physics.sound.porous_regions),['foam']);
 assert.match(r.notice,/ porous_regions of foam belongs to foam's material and no longer reaches the layer s2, which is gas2 now\.$/);
});

test('acoustic_narrow_slit_duct: half of the vent made a plain gas keeps narrow_ducts on vent_air',()=>{
 const d=example('acoustic_narrow_slit_duct');
 comp(d).features[0].layers=[{name:'v1',thickness:2.5,material:'vent_air'},{name:'v2',thickness:2.5,material:'vent_air'},{name:'open',thickness:5,material:'air'}];
 d.materials.plain={speed_of_sound:d.materials.air.speed_of_sound,mass_density:d.materials.air.mass_density};
 const r=material(d,1,'plain');
 assert.deepEqual(Object.keys(r.doc.physics.response.narrow_ducts),['vent_air']);
 assert.match(r.notice,/ narrow_ducts of vent_air belongs to vent_air's material and no longer reaches the layer v2, which is plain now\.$/);
});

test('thermal_chip_stack3d: half of an anisotropic chip made isotropic keeps material_axes on silicon; the heat splits',()=>{
 const d=example('thermal_chip_stack3d');
 comp(d).features[0].layers=[{name:'plate',thickness:3,material:'copper'},{name:'joint',thickness:0.1,material:'grease'},
  {name:'c1',thickness:0.25,material:'silicon'},{name:'c2',thickness:0.25,material:'silicon'}];
 d.materials.iso=JSON.parse(JSON.stringify(d.materials.silicon));
 d.materials.silicon.thermal_conductivity=['150 W/(m K)','150 W/(m K)','100 W/(m K)'];
 d.physics.heat.material_axes={silicon:{axis_1:[1,0,0],axis_2:[0,1,0]}};
 const r=material(d,3,'iso'),h=r.doc.physics.heat;
 assert.deepEqual(Object.keys(h.material_axes),['silicon']);
 assert.deepEqual(h.heat_source_density,{silicon:'4e8 W/m^3',iso:'4e8 W/m^3'});
 assert.match(r.notice,/ heat_source_density of silicon now also names iso, with the same value: .* material_axes of silicon belongs to silicon's material and no longer reaches the layer c2, which is iso now\.$/);
});
