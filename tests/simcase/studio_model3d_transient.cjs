// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's time-dependent study (T1, UI): the study model (workspace-model3d-transient.mjs) and the
// results at a time (workspace-model3d-time.mjs); session version 2 is in studio_model3d_session_v2.cjs.
// Pre-registered (never loosened): TH10, the balance line against the server's values through the page's
// formatter. Also tested: the study switch and its notice, the times and the guards in the run route's words,
// the source window (one for all heat sources, A4), the tree rows, the slider's states over a record's
// kept frames, the colour ranges and the values at a time, and Compare's kind guard.
// model3d-transient-run-record.json is a record written by an older engine (before the residual redefinition),
// kept to show that such a file still opens. It is the /record?frames=2 of card 1 (thermal.transient3d, the window
// 0.1–0.5 ms, times 0, 0.1, 0.2, 0.5, 1 ms) through POST /api/model3d/run, its run id set to h3d-00000000a001.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let T,TM,S,M,R,C,MS;
before(async()=>{
 T=await import(STATIC+'workspace-model3d-transient.mjs');TM=await import(STATIC+'workspace-model3d-time.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');M=await import(STATIC+'workspace-model3d.mjs');
 R=await import(STATIC+'workspace-model3d-recovery.mjs');C=await import(STATIC+'workspace-model3d-compare.mjs');
 MS=await import(STATIC+'workspace-multiphysics-session.mjs');
});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const steadyRecord=()=>JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-run-record.json'),'utf8'));
const transientRecord=()=>JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-transient-run-record.json'),'utf8'));
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const throwsWords=(fn,words)=>assert.throws(fn,{message:words});

test('the study switch: Time dependent and back is the document it was; keys the steady kind refuses go with a notice',()=>{
 const doc=card(),out=T.switchStudy(doc,'transient');
 assert.equal(out.notice,null);
 assert.equal(out.doc.physics.heat.type,'thermal.transient3d');
 assert.equal(out.doc.physics.heat.initial_temperature,'300 K');      // the one fixed temperature
 assert.deepEqual(out.doc.study,{type:'transient',time:{unit:'s',values:[0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1]}});
 assert.deepEqual(T.studyRow(out.doc),{label:'Study 1 · Time dependent',note:'0–1 s · 10 steps'});
 assert.deepEqual(T.studyRow(doc),{label:'Study 1 · Steady',note:''});
 const back=T.switchStudy(out.doc,'steady');
 assert.equal(back.notice,'Time settings removed; Undo restores them.');
 assert.deepEqual(back.doc,doc);
 const windowed=T.setSourceWindow(out.doc,'0 s','0.5 s');
 assert.deepEqual(T.switchStudy(windowed,'steady').doc,doc);
 assert.equal(T.switchStudy(doc,'steady').doc,doc);                      // already steady: no edit
 throwsWords(()=>T.switchStudy({...doc,physics:{}},'transient'),'Add Heat transfer (3D) first: add a fixed temperature.');
});

test('times: a range or a list, at most 200, increasing, in the run route\'s words',()=>{
 const doc=T.switchStudy(card(),'transient').doc;
 const ranged=T.setTimesRange(doc,'0','20 ms','40');
 assert.equal(ranged.study.time.values.length,41);
 assert.equal(ranged.study.time.values[40],0.02);
 assert.deepEqual(T.studyRow(ranged),{label:'Study 1 · Time dependent',note:'0–20 ms · 40 steps'});
 assert.deepEqual(T.setTimesList(doc,'0, 1 ms, 2.5 ms').study.time.values,[0,0.001,0.0025]);
 throwsWords(()=>T.setTimesList(doc,'0, 1 ms, 3 ms, 2 ms'),'Study times must increase; 2 ms comes after 3 ms.');
 throwsWords(()=>T.setTimesRange(doc,'0','1 s','200'),'The study has 201 times; the 3D transient run takes at most 200 times.');
 assert.equal(T.setTimesRange(doc,'0','1 s','199').study.time.values.length,200);
});

test('guards: heat capacity 1e3 to 1e8 J/(m³ K) and an initial temperature of 1 to 2000 K, in the run route\'s words',()=>{
 const doc=T.switchStudy(card(),'transient').doc;
 throwsWords(()=>T.setHeatCapacity(doc,'Cu','5e9'),'Heat capacity of Cu is 5e9 J/(m³ K); Studio takes 1e3 to 1e8.');
 assert.equal(T.setHeatCapacity(doc,'Cu','3.45e6 J/(m^3 K)').materials.Cu.volumetric_heat_capacity,'3.45e6 J/(m^3 K)');
 throwsWords(()=>T.setInitialTemperature(doc,'0.5 K'),'Initial temperature 0.5 K is outside 1 to 2000 K.');
 assert.equal(T.setInitialTemperature(doc,'310').physics.heat.initial_temperature,'310 K');
 assert.deepEqual(T.capacityMissing(doc),['Si','Si (top)','SiO2','Cu']);
});

test('the source window: both ends are study times, and every heat source shares the one window (A4)',()=>{
 const doc=T.setTimesList(T.switchStudy(card(),'transient').doc,'0, 1 ms, 2 ms');
 throwsWords(()=>T.setSourceWindow(doc,'0','1.5 ms'),'Heat source 1 turns off at 1.5 ms, which is not a study time; add it to the times.');
 const on=T.setSourceWindow(doc,'0','1 ms');
 assert.deepEqual(on.physics.heat.heat_source_window,['0 s','0.001 s']);
 assert.equal(T.windowNote(on),'on 0–1 ms');
 assert.equal(T.setSourceWindow(on,'always').physics.heat.heat_source_window,undefined);
 assert.equal(T.windowsProblem({'Si (top)':[0,1e-3],Si:[0,2e-3]}),
  'Heat sources 1 and 2 have different on times; the 3D transient run takes one window for all heat sources.');
 assert.equal(T.windowsProblem({'Si (top)':[0,1e-3],Si:[0,1e-3]}),null);
});

test('the times are read in every unit of the engine\'s menu: the study row, the form\'s seconds and the source window',()=>{
 const units=[['fs',1e-15],['ps',1e-12],['ns',1e-9],['us',1e-6],['\u00b5s',1e-6],['\u03bcs',1e-6],['ms',1e-3],['s',1],['min',60],['h',3600]];
 for(const [unit,scale] of units){
  const doc=T.switchStudy(card(),'transient').doc;doc.study.time={unit,values:[0,0.3,0.6]};
  assert.deepEqual(T.timesOf(doc),[0,0.3*scale,0.6*scale].map(v=>Number(v.toPrecision(12))),unit);
  assert.equal(T.parseTime(`0.3 ${unit}`),T.timesOf(doc)[1],unit);
  doc.physics.heat.heat_source_window=[`0 ${unit}`,`0.3 ${unit}`];
  assert.deepEqual(T.sourceWindow(doc),T.timesOf(doc).slice(0,2),unit);
  assert.deepEqual(T.setTimesList(doc,`0, 0.3 ${unit} 0.6 ${unit}`).study.time.values,T.timesOf(doc),unit);
 }
 const doc=T.switchStudy(card(),'transient').doc;doc.study.time={unit:'min',values:[0,1,2]};
 assert.deepEqual(T.studyRow(doc),{label:'Study 1 · Time dependent',note:'0–120 s · 2 steps'});
 assert.deepEqual(T.setSourceWindow(doc,'0 s','1 min').physics.heat.heat_source_window,['0 min','1 min']);      // as the study writes them
 const third=JSON.parse(JSON.stringify(doc));third.study.time={unit:'min',values:[0,1/3,1]};
 assert.deepEqual(T.setSourceWindow(third,'20 s','60 s').physics.heat.heat_source_window,['0.3333333333333333 min','1 min']);      // 20 s is not that time to the engine
 throwsWords(()=>T.parseTime('2 days'),'Enter a time such as 2 ms or 0.5 s; "2 days" is not one.');
});

test('a source window the page cannot read is shown as it is written, and the tree is still drawn',()=>{
 const doc=T.switchStudy(card(),'transient').doc;doc.physics.heat.heat_source_window=['0 s','2 days'];
 assert.equal(T.sourceWindow(doc),null);
 assert.equal(T.windowNote(doc),'on 0 s–2 days');
});

test('Set times on the times the form shows leaves the document as it is, with all their digits',()=>{
 const doc=T.switchStudy(card(),'transient').doc;doc.study.time={unit:'min',values:[0,1,2]};
 assert.equal(T.setTimesRange(doc,'0 s','120 s','2'),doc);
 const long=structuredClone(doc);long.study.time={unit:'s',values:[0,0.617283945,1.23456789]};
 const shown=T.showTime(1.23456789,T.timesOf(long));assert.equal(shown,'1.23457 s');
 assert.equal(T.setTimesRange(long,'0 s',shown,'2'),long);
 assert.deepEqual(T.setTimesRange(long,'0 s',shown,'3').study.time.values,[0,0.41152263,0.82304526,1.23456789]);
 long.physics.heat.heat_source_window=['0 s','1.23456789 s'];
 assert.deepEqual(T.setSourceWindow(long,'0 s',shown).physics.heat.heat_source_window,['0 s','1.23456789 s']);
 const uneven=T.setTimesList(doc,'0, 1, 5');
 assert.deepEqual(T.setTimesRange(uneven,'0 s','5 s','2').study.time.values,[0,2.5,5]);      // a range asks for equal steps
});

test('the times are read in every unit of the engine\'s menu: the study row, the form\'s seconds and the source window',()=>{
 const units=[['fs',1e-15],['ps',1e-12],['ns',1e-9],['us',1e-6],['\u00b5s',1e-6],['\u03bcs',1e-6],['ms',1e-3],['s',1],['min',60],['h',3600]];
 for(const [unit,scale] of units){
  const doc=T.switchStudy(card(),'transient').doc;doc.study.time={unit,values:[0,0.3,0.6]};
  assert.deepEqual(T.timesOf(doc),[0,0.3*scale,0.6*scale].map(v=>Number(v.toPrecision(12))),unit);
  assert.equal(T.parseTime(`0.3 ${unit}`),T.timesOf(doc)[1],unit);
  doc.physics.heat.heat_source_window=[`0 ${unit}`,`0.3 ${unit}`];
  assert.deepEqual(T.sourceWindow(doc),T.timesOf(doc).slice(0,2),unit);
  assert.deepEqual(T.setTimesList(doc,`0, 0.3 ${unit} 0.6 ${unit}`).study.time.values,T.timesOf(doc),unit);
 }
 const doc=T.switchStudy(card(),'transient').doc;doc.study.time={unit:'min',values:[0,1,2]};
 assert.deepEqual(T.studyRow(doc),{label:'Study 1 · Time dependent',note:'0–120 s · 2 steps'});
 assert.deepEqual(T.setSourceWindow(doc,'0 s','1 min').physics.heat.heat_source_window,['0 s','60 s']);
 throwsWords(()=>T.parseTime('2 days'),'Enter a time such as 2 ms or 0.5 s; "2 days" is not one.');
});

test('a source window the page cannot read is shown as it is written, and the tree is still drawn',()=>{
 const doc=T.switchStudy(card(),'transient').doc;doc.physics.heat.heat_source_window=['0 s','2 days'];
 assert.equal(T.sourceWindow(doc),null);
 assert.equal(T.windowNote(doc),'on 0 s–2 days');
});

test('Set times on the times the form shows leaves the document as it is, with all their digits',()=>{
 const doc=T.switchStudy(card(),'transient').doc;doc.study.time={unit:'min',values:[0,1,2]};
 assert.equal(T.setTimesRange(doc,'0 s','120 s','2'),doc);
 const long=structuredClone(doc);long.study.time={unit:'s',values:[0,0.617283945,1.23456789]};
 const shown=T.showTime(1.23456789,T.timesOf(long));assert.equal(shown,'1.23457 s');
 assert.equal(T.setTimesRange(long,'0 s',shown,'2'),long);
 assert.deepEqual(T.setTimesRange(long,'0 s',shown,'3').study.time.values,[0,0.41152263,0.82304526,1.23456789]);
 long.physics.heat.heat_source_window=['0 s','1.23456789 s'];
 assert.deepEqual(T.setSourceWindow(long,'0 s',shown).physics.heat.heat_source_window,['0 s','1.23456789 s']);
 const uneven=T.setTimesList(doc,'0, 1, 5');
 assert.deepEqual(T.setTimesRange(uneven,'0 s','5 s','2').study.time.values,[0,2.5,5]);      // a range asks for equal steps
});

test('the tree: heat capacity and initial temperature rows, the window on each heat source and the study row',()=>{
 const doc=T.setSourceWindow(T.setTimesList(T.switchStudy(card(),'transient').doc,'0, 2 ms, 20 ms'),'0','2 ms');
 const rows=M.treeRows(doc);
 const byKey=k=>rows.find(r=>r.key===k);
 assert.deepEqual(byKey('heat:c'),{key:'heat:c',label:'Heat capacity',level:3,note:'missing for Si, Si (top), SiO2, Cu',problem:true});
 assert.equal(byKey('heat:initial').note,'300 K');
 assert.equal(byKey('heat:source:Si (top)').note,'Si (top) · 1e12 W/m³ · on 0–2 ms');
 assert.deepEqual([byKey('study').label,byKey('study').note],['Study 1 · Time dependent','0–20 ms · 2 steps']);
 assert.ok(M.heatOf(doc));
 const steadyRows=M.treeRows(card());
 assert.equal(steadyRows.find(r=>r.key==='heat:c'),undefined);
 assert.equal(steadyRows.find(r=>r.key==='heat:source:Si (top)').note,'Si (top) · 1e12 W/m³');
});

test('the slider over a record: kept frames show, the others ask for a recompute; a held run shows any time',()=>{
 const r=transientRecord();
 assert.deepEqual(r.frames,[0,2,4]);
 assert.deepEqual(TM.sliderState(r,2),{index:2,count:5,label:'t = 0.2 ms (3 of 5)',kept:true,shown:true,stale:false,text:''});
 assert.deepEqual(TM.sliderState(r,1),{index:1,count:5,label:'t = 0.1 ms (2 of 5)',kept:false,shown:false,stale:false,
  text:'Recompute this run to show t = 0.1 ms.'});
 assert.equal(TM.sliderState(r,1,{live:true}).shown,true);
 assert.equal(TM.sliderState(r,4,{stale:true}).text,'Run inputs changed since this run; it shows t = 1 ms as run.');
 assert.equal(TM.frameSurface(r,1),null);
 const f=TM.frameSurface(r,4),all=new Float32Array(Uint8Array.from(Buffer.from(r.surface.temperature,'base64')).buffer);   // its own bytes, not the shared pool
 const n=all.length/3,got=new Float32Array(Uint8Array.from(Buffer.from(f.temperature,'base64')).buffer);
 assert.deepEqual([...got],[...all.slice(2*n,3*n)]);
 const run=TM.colourRange(r.values,'run',4),now=TM.colourRange(r.values,'time',2);
 assert.deepEqual([f.temperature_min.value,f.temperature_max.value],[run.min,run.max]);
 assert.equal(run.min,Math.min(...r.values.minimum_temperature.values));
 assert.deepEqual(now,{min:r.values.minimum_temperature.values[2],max:r.values.maximum_temperature.values[2]});
});

test('the values at a time are the record\'s values at that index, nothing interpolated',()=>{
 const r=TM.recordTimes(transientRecord()),v=transientRecord().values;
 const rows=Object.fromEntries(TM.valuesRowsAt(v,2,'um',1e-6));
 assert.equal(rows.Time,'0.2 ms (3 of 5)');
 assert.ok(rows['Temperature, max (whole model)'].startsWith(`${Number(v.maximum_temperature.values[2].toPrecision(6))} K `));
 assert.equal(rows['Stored heat'],`${Number(v.stored_heat.values[2].toPrecision(6))} J (zero at 0 K)`);
 assert.equal(rows['Heat source'],`${Number(v.generated_heat_rate.values[1].toPrecision(6))} W over 0.1 ms–0.2 ms`);
 assert.equal(rows['Heat rate out through z0'],`${Number(v.outward_heat_rate_by_boundary.z0.values[1].toPrecision(6))} W`);
 assert.equal(Object.fromEntries(TM.valuesRowsAt(v,0,'um',1e-6))['Heat rates'],'from the first step on (each step\'s rates are at its end)');
 assert.equal(TM.tmaxSeries(v).length,r.length);
 assert.deepEqual(Object.keys(TM.heatRateSeries(v)),['z0']);
 assert.ok(TM.lineGraph({'T max':TM.tmaxSeries(v)},{title:'T max',yUnit:'K',times:r}).startsWith('<svg class="m3-graph"'));
 assert.match(TM.transientCompleteText(0,transientRecord()),/^Run 1 complete: maximum [0-9.]+ K in Si \(top\) at t = 0\.5 ms \(5 times\)\./);
});

test('Compare pairs steady runs only; a kept transient run is found',()=>{
 const r=transientRecord();
 assert.deepEqual(C.comparable([steadyRecord(),r,steadyRecord()]),[0,2]);
 assert.equal(M.keptRunFor(r.document,[steadyRecord(),r]),1);
});

test('TH10: the balance line shows the key over D, the server\'s largest gross heat rate, through the page\'s formatter',()=>{
 const v=JSON.parse(JSON.stringify(transientRecord().values)),sig=(x,n=6)=>Number(Number(x).toPrecision(n));
 const old=Object.fromEntries(TM.valuesRowsAt(v,2,'um',1e-6))['Energy balance residual'];
 assert.equal(old,`${sig(v.heat_rate_imbalance.values[1],3)} W (${sig(v.relative_conservation_residual.values[1],3)} of the summed heat rates)`);
 v.largest_gross_heat_rate={value:8.024400000000004,unit:'W'};
 const row=Object.fromEntries(TM.valuesRowsAt(v,2,'um',1e-6))['Energy balance residual'];
 assert.equal(row,`${sig(v.heat_rate_imbalance.values[1],3)} W (${sig(v.relative_conservation_residual.values[1],3)} of 8.0244 W, the largest gross heat rate of the run)`);
 assert.ok(TM.BALANCE_NOTE.startsWith('Gross means every node'));
});
