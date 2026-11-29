// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's time-dependent study (T1): the study model (workspace-model3d-transient.mjs), the
// results at a time (workspace-model3d-time.mjs) and session version 2 (workspace-model3d-session.mjs).
// Pre-registered (Studio 3D physics draft §5; never loosened):
// - PX3 (PR): every thermal-steady3d-run-v1 fixture (studio_session_fixtures/model3d-run-record.json)
//   is written in a session of version 1, byte for byte as version 1 writes it; a steady-only model
//   is written as version 1.
// - PX4 (PR half): a version 2 session with each new record (and a transient document) reads back with
//   digests equal after Save and Open; version 1 refuses the new record and document in its words.
// Also tested: the study switch and its notice, the times and the guards in the run route's words,
// the source window (one for all heat sources, A4), the tree rows, the slider's states over a record's
// kept frames, the colour ranges and the values at a time, the recovery form and Compare's kind guard.
// model3d-transient-run-record.json is the /record?frames=2 of card 1 (thermal.transient3d, the window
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

test('PX3: every steady record is written in a version 1 session, byte for byte as version 1 writes it',()=>{
 const doc=card(),record=steadyRecord(),view={camera:'iso'};
 for(const [runs,v] of [[[],null],[[record],null],[[record],view]]){
  const text=S.writeModel3dSession(doc,v,runs);
  const out={format:'openphysics-studio-session',version:1,application:'model3d',document:doc};
  if(v!==null)out.view=v;if(runs.length)out.runs=runs;
  assert.equal(text,MS.sessionJson(out));
  assert.equal(JSON.parse(text).version,1);
  assert.equal(S.sessionVersion(doc,runs),1);
 }
 console.log(`PX3: steady session sha256 ${sha(S.writeModel3dSession(doc,null,[record]))}`);
});

test('PX4: a version 2 session with each new record and a transient document reads back with equal digests',()=>{
 const tdoc=transientRecord().document,record=transientRecord(),values=R.valuesOnlyRecord(record);
 for(const [doc,runs] of [[tdoc,[]],[tdoc,[record]],[tdoc,[values]],[card(),[steadyRecord(),record]]]){
  const text=S.writeModel3dSession(doc,null,runs),parsed=JSON.parse(text);
  assert.equal(parsed.version,2);
  const read=S.readModel3dSession(parsed);
  const again=S.writeModel3dSession(read.document,read.view,read.runs);
  assert.equal(sha(again),sha(text));
 }
 console.log(`PX4: v2 session with the transient record sha256 ${sha(S.writeModel3dSession(tdoc,null,[record]))}`);
});

test('PX4: version 1 holds neither the new record nor a transient document; version 3 is newer',()=>{
 const v1=(document,runs)=>({format:'openphysics-studio-session',version:1,application:'model3d',document,...(runs?{runs}:{})});
 throwsWords(()=>S.readModel3dSession(v1(card(),[transientRecord()])),'Run 1 of the model3d session is not a thermal-steady3d-run-v1 record.');
 throwsWords(()=>S.readModel3dSession(v1(transientRecord().document)),'A version 1 model3d session holds no thermal.transient3d document.');
 throwsWords(()=>S.readModel3dSession({...v1(card()),version:3}),'This model3d session is version 3, newer than this Studio reads (version 2). Open it in a newer Studio.');
 const bad=transientRecord();bad.surface.frames=[0,4];
 throwsWords(()=>S.readModel3dSession({...v1(card(),[bad]),version:2}),'Run 1 of the model3d session is not a thermal-steady3d-run-v1, thermal-transient3d-run-v1, joule-steady3d-run-v1 or mechanics-thermoelastic3d-run-v1 record.');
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
 const f=TM.frameSurface(r,4),all=new Float32Array(Buffer.from(r.surface.temperature,'base64').buffer.slice(0));
 const n=all.length/3,got=new Float32Array(Buffer.from(f.temperature,'base64').buffer.slice(0));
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

test('recovery keeps a transient record values-only; Compare pairs steady runs only; a kept transient run is found',()=>{
 const r=transientRecord(),v=R.valuesOnlyRecord(r);
 assert.equal(v.maps,'not kept');assert.deepEqual(v.frames,[]);
 assert.equal(v.counts.surface_nodes,Buffer.from(r.surface.temperature,'base64').length/4/3);
 assert.ok(S.isRecord(v,2)&&S.isRecord(r,2)&&!S.isRecord(r,1));
 assert.deepEqual(C.comparable([steadyRecord(),r,steadyRecord()]),[0,2]);
 assert.equal(M.keptRunFor(r.document,[steadyRecord(),r]),1);
});
