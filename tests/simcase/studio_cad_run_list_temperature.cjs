// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The run list under Settings offers "Show temperature field" only for a run whose record holds a temperature field,
// judged from the record's content: a record of every kind, from the fixtures of this directory, and the same records
// saved without their maps.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const read=name=>JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8'));
let H;
test.before(async()=>{H=await import(root+'workspace-cad-heat-record.mjs');});

test('every kind: a run with a temperature field offers it, one without does not',()=>{
 const studies=read('cad_study_records.json').records,structures=read('cad_structure_records.json').records,twins=read('cad_sweep_twins.json');
 const modes={result:'cad-modes-v1',maps:'kept',field:{nodes_m:'',tetrahedra:'',mode_shapes:['']},surface:{positions:'',mode_shapes:['']},
  values:{modes:[{frequency_hz:2039.4,effective_mass_kg:[0,0,0.004]}],mass_kg:0.007536,unused_loads:[]}};
 const cases=[
  ['steady heat',twins.summaries[0].record,true],
  ['steady heat saved without its maps',read('cad_heat_enclosure_record.json'),true],
  ['transient heat',studies.transient_heat,true],
  ['Joule heating',studies.joule,true],
  ['thermo-structural, steady heat',structures.thermo_steady_clamped,true],
  ['thermo-structural, transient heat',structures.thermo_transient_free,true],
  ['electric conduction',studies.electric,false],
  ['structural',structures.structural_tension,false],
  ['structural with listed bodies',read('cad9_study_bodies_record.json').records.two_blocks,false],
  ['natural frequencies',modes,false],
  ['parameter sweep',twins.sweep_csv[0].record,false],
 ];
 for(const [name,record,expected] of cases)assert.equal(H.holdsTemperature(record),expected,name);
 // saved without maps (values only): the values say whether there was a temperature
 const bare=r=>{const {field,surface,...rest}=r;return {...rest,maps:'not kept'};};
 assert.equal(H.holdsTemperature(bare(studies.transient_heat)),true,'transient heat, values only');
 assert.equal(H.holdsTemperature(bare(structures.thermo_steady_clamped)),true,'thermo-structural, values only');
 assert.equal(H.holdsTemperature(bare(studies.electric)),false,'electric, values only');
 assert.equal(H.holdsTemperature(bare(structures.structural_tension)),false,'structural, values only');
 assert.equal(H.holdsTemperature(bare(modes)),false,'natural frequencies, values only: mass_kg is not kelvin');
 assert.equal(H.holdsTemperature(null),false);
});

test('the run list asks the record, not a list of kinds',()=>{
 const src=fs.readFileSync(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/workspace-cad-heat.mjs'),'utf8');
 assert.ok(src.includes('article.append(...holdsTemperature(r)?[map]:[],again);'));
});
