// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The conjugate heat page: a steady document needs a prescribed temperature or a positive convection somewhere. The
// heat condition of the only such boundary (the inlet temperature of the shipped chip channel) cannot be changed to
// one that anchors nothing: the setter refuses in named words before the document changes. With another anchor left
// the same edit is still made.
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),{join}=require('node:path');
const folder=join(__dirname,'../../packages/simcase/src/simcase/studio/static');
let C;
test.before(async()=>{C=await import(join(folder,'workspace-physics2d-conjugate.mjs'));});
const chip=()=>JSON.parse(fs.readFileSync(join(folder,'physics2d-conjugate-examples.json'),'utf8')).find(x=>x.name==='conjugate_chip_channel').document;
const reason=e=>/left holds the only prescribed temperature or positive convection/.test(e.message)&&/that inlet needs its temperature/.test(e.message);

test('the only prescribed temperature made insulated, or an inward flux, is refused and the document is unchanged',()=>{
 const doc=chip(),before=JSON.stringify(doc);
 assert.throws(()=>C.setHeatBoundary(doc,'left',{condition:'insulated'}),reason);
 assert.throws(()=>C.setHeatBoundary(doc,'left',{condition:'flux',value:'10 W/m^2'}),reason);
 assert.equal(JSON.stringify(doc),before);
});

test('with a convection elsewhere, the same edit is made; the anchor itself may still change its value',()=>{
 // left a wall (no fluid enters there) and top a convection: left may be insulated (the reader accepts both documents)
 const doc=C.setHeatBoundary(C.setFlowBoundary(chip(),'left',{condition:'velocity',value:['0 m/s','0 m/s']}),'top',{condition:'convection',h:'20 W/(m^2 K)',ambient:'295 K'});
 const out=C.setHeatBoundary(doc,'left',{condition:'insulated'});
 assert.equal(out.physics.cooling.prescribed_temperature,undefined);
 // the other anchor may go while left keeps its temperature
 assert.equal(C.setHeatBoundary(doc,'top',{condition:'insulated'}).physics.cooling.convection,undefined);
 assert.equal(C.setHeatBoundary(chip(),'left',{condition:'temperature',value:'305 K'}).physics.cooling.prescribed_temperature.left,'305 K');
 assert.deepEqual(Object.keys(C.setHeatBoundary(chip(),'left',{condition:'convection',h:'50 W/(m^2 K)',ambient:'300 K'}).physics.cooling.convection),['left']);
 // the same condition as shown is the document as it is
 assert.equal(JSON.stringify(C.setHeatBoundary(chip(),'left',{condition:'temperature',value:'300 K'})),JSON.stringify(chip()));
});

test('the English and Korean words have the same keys, the new one in Hangul',()=>{
 assert.deepEqual(Object.keys(C.STRINGS.en).sort(),Object.keys(C.STRINGS.ko).sort());
 assert.match(C.STRINGS.ko.only_anchor,/[\uac00-\ud7a3]/);
 assert.equal(C.STRINGS.ko.only_anchor.includes('{boundary}'),true);
});
