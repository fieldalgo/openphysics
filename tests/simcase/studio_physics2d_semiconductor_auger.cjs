// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The semiconductor page: ticking a recombination mechanism whose material values a semiconductor material does not
// give (Auger on the shipped examples, whose silicon gives no Auger coefficients) is refused in named words before the
// document changes: the material form edits only the values a material gives, so the keys are added in the document.
// A material that gives them takes the same edit.
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),{join}=require('node:path');
const folder=join(__dirname,'../../packages/simcase/src/simcase/studio/static');
let S;
test.before(async()=>{S=await import(join(folder,'workspace-physics2d-semiconductor.mjs'));});
const examples=()=>JSON.parse(fs.readFileSync(join(folder,'physics2d-semiconductor-examples.json'),'utf8'));
const entry=doc=>Object.values(doc.physics)[0];

test('Auger ticked without the coefficients is refused, naming the material and the keys, on every shipped example',()=>{
 for(const {name,document:doc} of examples()){
  const before=JSON.stringify(doc);
  assert.throws(()=>S.setRecombination(doc,['srh','auger']),
   e=>/Auger reads electron_auger_coefficient and hole_auger_coefficient/.test(e.message)&&/si gives no electron_auger_coefficient and hole_auger_coefficient/.test(e.message)&&/materials\.si/.test(e.message),name);
  assert.equal(JSON.stringify(doc),before,name);
 }
});

test('with the coefficients given (the oxide, an insulator, gives none), Auger is ticked',()=>{
 for(const {name,document:doc} of examples()){
  Object.assign(doc.materials.si,{electron_auger_coefficient:'2.8e-31 cm^6/s',hole_auger_coefficient:'9.9e-32 cm^6/s'});
  assert.deepEqual(entry(S.setRecombination(doc,['auger','srh'])).recombination,['srh','auger'],name);
 }
});

test('the list the document already gives is still applied as it is',()=>{
 for(const {name,document:doc} of examples())assert.equal(JSON.stringify(S.setRecombination(doc,['srh'])),JSON.stringify(doc),name);
});

test('the English and Korean words have the same keys, the new one in Hangul',()=>{
 assert.deepEqual(Object.keys(S.STRINGS.en).sort(),Object.keys(S.STRINGS.ko).sort());
 assert.match(S.STRINGS.ko.mechanism_needs,/[\uac00-\ud7a3]/);
 for(const k of ['{mechanism}','{keys}','{material}','{missing}'])assert.equal(S.STRINGS.ko.mechanism_needs.includes(k),true,k);
});
