// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The conjugate heat page: a blank dynamic viscosity turns a material into a solid, which the last fluid the regions use
// may not become (thermal.conjugate2d needs a fluid region). The setter refuses in named words before the document
// changes; with another fluid left the same edit is still made.
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),{join}=require('node:path');
const folder=join(__dirname,'../../packages/simcase/src/simcase/studio/static');
let C;
test.before(async()=>{C=await import(join(folder,'workspace-physics2d-conjugate.mjs'));});
const chip=()=>JSON.parse(fs.readFileSync(join(folder,'physics2d-conjugate-examples.json'),'utf8')).find(x=>x.name==='conjugate_chip_channel').document;
const solid={thermal_conductivity:'0.6 W/(m K)',dynamic_viscosity:'',mass_density:'',volumetric_heat_capacity:''};

test('blanking the viscosity of the only fluid is refused, naming the material, and the document is unchanged',()=>{
 const doc=chip(),before=JSON.stringify(doc);
 assert.throws(()=>C.setMaterial(doc,'water',solid),e=>/water is the only fluid/.test(e.message)&&/thermal\.conjugate2d needs a fluid region/.test(e.message)&&/dynamic viscosity/.test(e.message));
 assert.equal(JSON.stringify(doc),before);
});

test('with another fluid the regions use, the same edit still makes the material a solid',()=>{
 const doc=chip();
 doc.materials.oil={dynamic_viscosity:'0.1 Pa s',mass_density:'900 kg/m^3',thermal_conductivity:'0.15 W/(m K)',volumetric_heat_capacity:'1.7e6 J/(m^3 K)'};
 const c=Object.values(doc.geometry.components)[0];c.features.push({...c.features[0],name:'film',x:12,material:'oil'});
 const out=C.setMaterial(doc,'water',solid);
 assert.deepEqual(Object.keys(out.materials.water).sort(),['source','thermal_conductivity']);
});

test('a solid stays a solid, and the fluid keeps its viscosity when it is given',()=>{
 const doc=chip();
 assert.equal(C.setMaterial(doc,'silicon',{thermal_conductivity:'148 W/(m K)'}).materials.silicon.thermal_conductivity,'148 W/(m K)');
 assert.equal(C.setMaterial(doc,'water',{...solid,dynamic_viscosity:'2e-3 Pa s',mass_density:'1000 kg/m^3',volumetric_heat_capacity:'4.18e6 J/(m^3 K)'}).materials.water.dynamic_viscosity,'2e-3 Pa s');
});

test('the English and Korean words have the same keys, the new one in Hangul',()=>{
 assert.deepEqual(Object.keys(C.STRINGS.en).sort(),Object.keys(C.STRINGS.ko).sort());
 assert.match(C.STRINGS.ko.only_fluid,/[\uac00-\ud7a3]/);
 assert.equal(C.STRINGS.ko.only_fluid.includes('{material}'),true);
});
