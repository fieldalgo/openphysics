// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The physmat picker of the CAD materials panel: each value is shown with its source and the
// temperature it stands for; only the properties the document version holds are added; a property
// physmat lacks is named and left unset. The entries are those GET /api/model3d/cad/materials gives
// (test_studio_cad_material_library.py checks the route against physmat).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let L;
test.before(async()=>{L=await import(base+'workspace-cad-library.mjs');});

const hust='J. G. Hust and A. B. Lankford, "Thermal conductivity of aluminum, copper, iron, and tungsten"';
const al={name:'physmat:Al',source:'x',properties:{
 thermal_conductivity:{value:233.8719583963453,unit:'W/(m·K)',source:hust,temperature_k:300,temperature_basis:'law'},
 density:{value:2700,unit:'kg/m³',source:'handbook value',temperature_k:null,temperature_basis:null},
 electrical_conductivity:{value:3.5e7,unit:'S/m',source:'handbook value, 300 K',temperature_k:300,temperature_basis:'source'}},
 missing:{specific_heat:'not in physmat',young_modulus:'not in physmat',poisson_ratio:'not in physmat',thermal_expansion:'not in physmat'}};
const sio2={name:'physmat:SiO2',source:'x',properties:{
 thermal_conductivity:{value:1.38,unit:'W/(m·K)',source:'handbook value, 300 K',temperature_k:300,temperature_basis:'source'},
 density:{value:2203,unit:'kg/m³',source:'handbook value, fused silica',temperature_k:null,temperature_basis:null},
 young_modulus:{value:7.2e10,unit:'Pa',source:'handbook value',temperature_k:null,temperature_basis:null},
 poisson_ratio:{value:0.17,unit:'',source:'handbook value',temperature_k:null,temperature_basis:null},
 thermal_expansion:{value:5.5e-7,unit:'1/K',source:'handbook value, 300 K',temperature_k:300,temperature_basis:'source'}},
 missing:{electrical_conductivity:'not in physmat',specific_heat:'not in physmat'}};

test('each value reads with its temperature: a law at the asked temperature, a stated one, or none',()=>{
 const rows=L.valueRows(al);
 assert.deepEqual(rows.map(r=>[r.key,r.value,r.unit]),[['thermal_conductivity','233.872','W/(m·K)'],['density','2700','kg/m³'],['electrical_conductivity','35000000','S/m']]);
 assert.deepEqual(rows[0].temperature,{en:"at 300 K, from physmat's temperature law",ko:'300 K에서, physmat 온도 식으로 계산'});
 assert.deepEqual(rows[2].temperature,{en:'stated at 300 K',ko:'300 K 기준 값'});
 assert.deepEqual(rows[1].temperature,{en:'no temperature stated',ko:'온도가 밝혀져 있지 않음'});
 assert.equal(rows[0].source,hust,'the source is shown as physmat gives it');
});

test('what an add sets follows the document version; the conductivity is the add itself',()=>{
 assert.deepEqual(L.libraryProperties(sio2,11),{set:[['density',2203],['young_modulus',7.2e10],['poisson_ratio',0.17],['thermal_expansion',5.5e-7]],later:[]});
 assert.deepEqual(L.libraryProperties(sio2,10),{set:[['density',2203]],later:['young_modulus','poisson_ratio','thermal_expansion']});
 assert.deepEqual(L.libraryProperties(sio2,9),{set:[],later:['density','young_modulus','poisson_ratio','thermal_expansion']});
 assert.deepEqual(L.libraryProperties(al,16).set,[['density',2700],['electrical_conductivity',3.5e7]]);
});

test('the properties physmat lacks are named in panel order',()=>{
 assert.deepEqual(L.missingKeys(al),['specific_heat','young_modulus','poisson_ratio','thermal_expansion']);
 assert.deepEqual(L.missingKeys(sio2),['specific_heat','electrical_conductivity']);
});

test('the values physmat lacks are named with where to type them, and a structural study\'s two when either is missing',()=>{
 assert.deepEqual(L.missingText(al),{
  en:"Not in physmat, left unset: specific heat, Young's modulus, Poisson's ratio, thermal expansion coefficient. Type them in this material's row under Materials after Add material; a structural study needs Young's modulus and Poisson's ratio.",
  ko:'physmat에 없어 비워 둠: 비열, 영률, 푸아송 비, 열팽창 계수. 재료 추가 뒤 재료 목록의 이 재료 줄에 넣으세요. 구조 스터디에는 영률과 푸아송 비가 필요합니다.'});
 assert.deepEqual(L.missingText(sio2),{
  en:"Not in physmat, left unset: specific heat, electrical conductivity. Type them in this material's row under Materials after Add material.",
  ko:'physmat에 없어 비워 둠: 비열, 전기 전도율. 재료 추가 뒤 재료 목록의 이 재료 줄에 넣으세요.'});
 assert.equal(L.missingText({...sio2,missing:{}}),null);
});
