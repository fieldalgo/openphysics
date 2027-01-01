// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Species transport on the 2D physics page, the adapter's page part (workspace-physics2d-species.mjs), registered
// before the code: K the setters write the shipped tubular reactor from its geometry byte for byte; each setter and its
// removal give the document back; the setters refuse in named words before the document changes; Arrhenius records,
// a flow block and per-region diffusion coefficients are kept as written through Save and Open; the English and Korean
// words have equal keys; a session writes, reads and writes again equal. The units against the reader, SP3 (the
// species choice) and an older Studio's refusal are in test_studio_physics2d_species_page.py.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'../../examples/simcase',name+'.json'),'utf8'));
const pageExample=name=>JSON.parse(JSON.stringify(JSON.parse(fs.readFileSync(path.join(__dirname,root,'physics2d-species-examples.json'),'utf8')).find(x=>x.name===name).document));
let C,P,S;
test.before(async()=>{
 await import(root+'workspace-physics2d-view.mjs');                    // registers the adapters, as the app does
 C=await import(root+'workspace-physics2d-species.mjs');P=await import(root+'workspace-physics2d.mjs');
 S=await import(root+'workspace-physics2d-session.mjs');
});
const text=d=>JSON.stringify(d);

test('K: the setters write the shipped tubular reactor from its geometry, byte for byte', ()=>{
 const shipped=load('species_tubular_reactor');
 // its geometry, materials, results and the species list and stoichiometry (which the page shows and keeps)
 const start=JSON.parse(JSON.stringify(shipped)),e=start.physics.reactor;
 start.physics.reactor={type:e.type,species:{A:{},B:{},C:{}},reactions:e.reactions.map(r=>({stoichiometry:r.stoichiometry}))};
 start.mesh={element_size:'5 mm'};start.study={type:'single'};
 let d=start;
 for(const nm of ['A','B','C'])d=C.setDiffusion(d,nm,'1 cm^2/s');
 d=C.setRate(d,0,'forward','0.6 1/min');d=C.setRate(d,1,'forward','0.3 1/min');
 d=C.setVelocity(d,['1 mm/s','0 mm/s']);
 for(const [nm,c] of [['A','1 mol/m^3'],['B','0 mol/m^3'],['C','0 mol/m^3']])
  d=C.setCondition(d,'left',nm,{mass_transfer:{k_m:'1 mm/s',c_b:c}});
 d=C.setStabilization(d,'none');d=C.setElementSize(d,'1 mm');
 assert.equal(text(d),text(shipped));
});

test('K: each setter and its removal give the document back', ()=>{
 const tube=load('species_tubular_reactor'),t=text(tube);
 assert.equal(text(C.setTemperature(C.setTemperature(tube,'300 K'),'')),t);
 assert.equal(text(C.setRate(C.setRate(tube,0,'reverse','0.1 1/min'),0,'reverse','')),t);
 const still=C.setVelocity(tube,null),s0=text(still);assert.equal(still.physics.reactor.advection_velocity,undefined);
 assert.equal(text(C.setVelocity(C.setVelocity(still,['1 mm/s','0 mm/s']),['',''])),s0);
 assert.equal(text(C.setStabilization(C.setStabilization(tube,'supg'),'none')),t);
 assert.equal(text(C.setCondition(C.setCondition(tube,'right','A',{concentration:'0 mol/m^3'}),'right','A',{})),t);
 assert.equal(text(C.setStudy(C.setStudy(tube,'transient'),'single')),t);
 // a pair that keeps its map keeps its place; one moved to another map leaves the first
 const moved=C.setCondition(tube,'left','B',{concentration:'0 mol/m^3'});
 assert.deepEqual(Object.keys(moved.physics.reactor.mass_transfer.left),['A','C']);
 assert.deepEqual(moved.physics.reactor.prescribed_concentration,{left:{B:'0 mol/m^3'}});
 const kept=C.setCondition(tube,'left','A',{mass_transfer:{k_m:'2 mm/s',c_b:'1 mol/m^3'}});
 assert.deepEqual(Object.keys(kept.physics.reactor.mass_transfer.left),['A','B','C']);
 const channel=load('species_channel_stokes_reactor'),c=text(channel);
 assert.equal(text(C.setStabilization(C.setStabilization(channel,'none'),'supg')),c);
 const fill=pageExample('species_tube_filling'),f=text(fill);
 const g=C.evenTimes(fill);assert.deepEqual(g,{end:'120 s',count:12});
 assert.equal(text(C.setStudyTimes(fill,g.end,g.count)),f);
 assert.equal(text(C.setTimeStepping(C.setTimeStepping(fill,'fixed'),'adaptive')),f);
 assert.equal(text(C.setInitial(C.setInitial(fill,'B','1 mol/m^3'),'B','0 mol/m^3')),f);
 const transient=C.setStudy(tube,'transient');
 assert.deepEqual(transient.physics.reactor.initial_concentration,{A:'0 mol/m^3',B:'0 mol/m^3',C:'0 mol/m^3'});
 assert.deepEqual(C.evenTimes(transient),{end:'10 s',count:10});
});

test('K: the setters refuse in named words before the document changes', ()=>{
 const tube=load('species_tubular_reactor'),before=text(tube);
 assert.throws(()=>C.setDiffusion(tube,'A','0 m^2/s'),/The diffusion coefficient must be above 0\./);
 assert.throws(()=>C.setDiffusion(tube,'A','-1 cm^2/s'),/The diffusion coefficient must be above 0\./);
 assert.throws(()=>C.setDiffusion(tube,'A','1 mm^2/s'),/mm\^2\/s is not a unit of the diffusion coefficient \(m\^2\/s, cm\^2\/s\)/);
 assert.throws(()=>C.setCondition(tube,'left','A',{mass_transfer:{k_m:'-1 mm/s',c_b:'1 mol/m^3'}}),/The mass transfer coefficient must be 0 or above\./);
 assert.throws(()=>C.setCondition(tube,'left','A',{concentration:'1 mol/m^3',flux:'1 mol/(m^2 s)'}),
  /Species A on left takes one condition: a prescribed concentration, an inward flux or a mass transfer, not 2\./);
 assert.throws(()=>C.setCondition(tube,'left','D',{concentration:'1 mol/m^3'}),/No species named D\./);
 assert.throws(()=>C.setRate(tube,0,'forward',''),/A reaction has a forward rate constant\./);
 assert.throws(()=>C.setRate(tube,0,'forward','0 1/s'),/A rate constant must be above 0/);
 assert.throws(()=>C.setRate(tube,0,'forward','0.6'),/Enter the forward rate constant as a number and a unit/);
 assert.throws(()=>C.setRate(tube,5,'forward','1 1/s'),/No reaction 5\./);
 assert.throws(()=>C.setInitial(tube,'A','1 mol/m^3'),/A steady study has no initial concentration\./);
 const fill=pageExample('species_tube_filling'),f=text(fill);
 assert.throws(()=>C.setStudyTimes(fill,'120 s',0),/The study intervals are a whole number from 1 to 20000\./);
 assert.throws(()=>C.setStudyTimes(fill,'120 s',2.5),/whole number/);
 assert.throws(()=>C.setStudyTimes(fill,'0 s',10),/The end time must be above 0\./);
 assert.throws(()=>C.setTimeStepping(fill,'implicit'),/adaptive or fixed/);
 assert.throws(()=>C.setVelocity(load('species_channel_stokes_reactor'),['1 mm/s','0 mm/s']),/the flow block \(flow\.stokes2d\)/);
 assert.equal(text(tube),before);assert.equal(text(fill),f);
});

function keptCase(){
 // the channel with its flow block, an Arrhenius reverse rate, per-region diffusion coefficients and elements
 const d=load('species_channel_stokes_reactor'),e=d.physics.reactor;
 e.temperature='300 K';
 e.reactions[0].reverse_arrhenius={pre_exponential_factor:'1e3 1/s',activation_energy:'50 kJ/mol'};
 e.species.C={diffusion_coefficient_per_region:{background:'1e-8 m^2/s'}};
 return d;
}

test('K: the temperature\'s sign is judged on the absolute temperature, as the reader judges it', ()=>{
 const tube=load('species_tubular_reactor');
 for(const [typed,kelvin] of [['0 degC',273.15],['-10 degC',263.15],['25 degC',298.15],['300 K',300]]){
  assert.equal(C.setTemperature(tube,typed).physics.reactor.temperature,typed);
  assert.equal(C.quantity(typed,'temperature','the temperature',{sign:'positive'}).si,kelvin);
 }
 assert.throws(()=>C.setTemperature(tube,'-300 degC'),{message:'The temperature must be above 0 K: -300 degC is -26.85 K.'});
 assert.throws(()=>C.setTemperature(tube,'-273.15 degC'),{message:'The temperature must be above 0 K: -273.15 degC is 0 K.'});
 assert.throws(()=>C.setTemperature(tube,'0 K'),{message:'The temperature must be above 0 K.'});
 assert.throws(()=>C.setTemperature(tube,'-1 K'),{message:'The temperature must be above 0 K.'});
 // the reader takes no degF for a temperature (physmat: "write K or degC"); the page names its own units
 assert.throws(()=>C.setTemperature(tube,'50 degF'),{message:'degF is not a unit of the temperature (K, degC).'});
 // other kinds keep their words
 assert.throws(()=>C.setDiffusion(tube,'A','0 m^2/s'),{message:'The diffusion coefficient must be above 0.'});
});

test('K: Arrhenius records, a flow block and per-region diffusion coefficients are kept as written through Save and Open', ()=>{
 const d=keptCase(),t=text(d);
 const rows=Object.fromEntries(C.treeRows(d).map(r=>[r[0],r[2]]));
 assert.match(rows['reactions.0'],/kr Arrhenius \(A 1e3 1\/s, Ea 50 kJ\/mol\), kept as written/);
 assert.match(rows['species.C'],/one value per region, kept as written/);
 assert.match(rows.velocity,/the flow block \(flow\.stokes2d\) solved before the species, kept as written/);
 assert.throws(()=>C.setRate(d,0,'reverse','1 1/s'),/reverse rate is an Arrhenius record, kept as written/);
 assert.throws(()=>C.setDiffusion(d,'C','1e-9 m^2/s'),/one value per region, kept as written/);
 // an edit elsewhere keeps them as written
 const edited=C.setElementSize(C.setRate(d,0,'forward','0.3 m^3/(mol s)'),'0.5 mm');
 assert.deepEqual(edited.physics.reactor.reactions[0].reverse_arrhenius,d.physics.reactor.reactions[0].reverse_arrhenius);
 assert.deepEqual(edited.physics.reactor.flow,d.physics.reactor.flow);
 assert.deepEqual(edited.physics.reactor.species.C,d.physics.reactor.species.C);
 // Save and Open
 const saved=S.writePhysics2dSession(d,[]),opened=S.readPhysics2dSession(JSON.parse(saved));
 assert.equal(text(opened.document),t);
 assert.equal(S.writePhysics2dSession(opened.document,[]),saved);
});

test('K: uneven times are shown and kept as written', ()=>{
 const fill=pageExample('species_tube_filling');fill.study.time.values=[0,1,5,20];
 assert.equal(C.evenTimes(fill),null);
 assert.match(Object.fromEntries(C.treeRows(fill).map(r=>[r[0],r[2]])).times,/uneven times \(4\), kept as written/);
 assert.deepEqual(C.setElementSize(fill,'2 mm').study,fill.study);
});

test('K: the English and Korean words have the same keys, the Korean in Hangul', ()=>{
 assert.deepEqual(Object.keys(C.STRINGS.en).sort(),Object.keys(C.STRINGS.ko).sort());
 for(const [k,v] of Object.entries(C.STRINGS.ko))if(!['stab_supg'].includes(k))assert.match(v,/[\uac00-\ud7a3]/,k);
 assert.equal(C.kindWords(C.KIND),'Species transport');
 assert.equal(C.SPECIES_ADAPTER.confirmAboveSeconds,120);
});

test('K: the rows of a refusal or a warning name the row of its path', ()=>{
 const tube=load('species_tubular_reactor'),fill=pageExample('species_tube_filling');
 assert.equal(C.rowOfPath(tube,'physics.reactor.reactions[1].forward_rate_constant'),'reactions.1');
 assert.equal(C.rowOfPath(tube,'physics.reactor.species.B.diffusion_coefficient'),'species.B');
 assert.equal(C.rowOfPath(tube,'physics.reactor.mass_transfer.left.C'),'boundaries.left.C');
 assert.equal(C.rowOfPath(tube,'physics.reactor.prescribed_concentration.left'),'boundaries.left.A');
 assert.equal(C.rowOfPath(tube,'physics.reactor.advection_velocity'),'velocity');
 assert.equal(C.rowOfPath(tube,'physics.reactor.initial_concentration'),'type');
 assert.equal(C.rowOfPath(fill,'physics.reactor.initial_concentration'),'initial');
 assert.equal(C.rowOfPath(fill,'study.time.values'),'times');
 assert.equal(C.rowOfPath(tube,'mesh.element_size'),'element_size');
 assert.equal(C.rowOfPath(tube,'geometry.components.tube.dimension'),'type');
 const keys=C.treeRows(tube).map(r=>r[0]);
 // every (boundary, species) pair has its row, the boundaries sorted and the species in the document's order
 assert.deepEqual(keys.filter(k=>k.startsWith('boundaries.')).slice(0,3),['boundaries.bottom.A','boundaries.bottom.B','boundaries.bottom.C']);
 assert.equal(keys.filter(k=>k.startsWith('boundaries.')).length,12);
});

test('K: the check\'s line says that the estimate in time is its fast end', ()=>{
 assert.deepEqual(C.checkLines({ok:true,estimated_seconds:1}),[]);
 assert.match(C.checkLines({estimate_basis:'fast_end',study_intervals:12,least_steps:96,time_stepping:'adaptive'})[0],/its fast end, the engine's least 96 steps \(8 for each of the 12 study intervals\)/);
 assert.match(C.checkLines({estimate_basis:'fast_end',study_intervals:3,time_stepping:'fixed'})[0],/Fixed steps: one step for each of the 3 study intervals/);
});

test('K: the page routes a species document to its adapter', ()=>{
 assert.equal(P.adapterFor(load('species_tubular_reactor')).id,'species2d');
 assert.ok(P.typesOf().includes('species.transport2d'));
});
