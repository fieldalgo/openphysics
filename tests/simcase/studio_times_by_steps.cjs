// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A document whose study.time is {unit, start, stop, steps}: the pages show the times of the same list, an edit of something
// else keeps the form as written, and new times replace it.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const example=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'../../examples/simcase',name+'.json'),'utf8'));
const listed=(doc,time)=>({...doc,study:{...doc.study,time}});
const LIST={unit:'ms',values:[0,0.5,1,1.5,2]},STEPS={unit:'ms',start:0,stop:2,steps:4};
let N,M,T,H,ME,MO,P,X;
before(async()=>{
 N=await import(STATIC+'workspace-number.mjs');M=await import(STATIC+'workspace-magnetics2d.mjs');T=await import(STATIC+'workspace-model3d-transient.mjs');
 H=await import(STATIC+'workspace-model3d-thermoelectric.mjs');MO=await import(STATIC+'workspace-model3d-moisture.mjs');
 ME=await import(STATIC+'workspace-model3d-moisture-edit.mjs');P=await import(STATIC+'workspace-physics2d-porous.mjs');X=await import(STATIC+'workspace-model3d-explicit.mjs');
});

test('the times of either form, and none for a form that gives none',()=>{
 assert.deepEqual(N.listedTimes(STEPS),LIST.values);
 assert.deepEqual(N.listedTimes({unit:'s',start:0.1,stop:0.4,steps:3}),[0.1,0.2,0.3,0.4]);
 assert.deepEqual(N.listedTimes(LIST),LIST.values);
 for(const bad of [undefined,null,{},{unit:'s',start:0,stop:1},{...STEPS,steps:1.5},{...STEPS,steps:0},{...STEPS,steps:1e9},{...STEPS,stop:0},{...STEPS,stop:'x'}])assert.deepEqual(N.listedTimes(bad),[]);
});

test('2D magnetics: the same words; setting the same end and steps keeps the form, others write a list',()=>{
 const doc=example('transient_eddy_coil_over_plate'),a=listed(doc,LIST),b=listed(doc,STEPS);
 assert.equal(M.stopText(b),M.stopText(a));assert.equal(M.stopText(b),'2 ms');
 assert.deepEqual(M.setTimes(b,'2 ms','4').study.time,STEPS);
 assert.deepEqual(M.setTimes(b,'4 ms','2').study.time,{unit:'ms',values:[0,2,4]});
});

test('3D heat, moisture, thermoelectric, porous and explicit pages read the steps as the list',()=>{
 const heat=example('transient_plate'),both=[listed(heat,LIST),listed(heat,STEPS)];
 assert.deepEqual(T.timesOf(both[1]),T.timesOf(both[0]));assert.equal(T.timesOf(both[1]).length,5);assert.equal(T.unevenTimesText(both[1]),'');
 assert.equal(MO.storedTimesWords({time:STEPS}),MO.storedTimesWords({time:LIST}));
 const pulse=example('thermoelectric_pulse_cooling');
 assert.deepEqual(H.thermoStudyRow(listed(pulse,STEPS)),H.thermoStudyRow(listed(pulse,LIST)));
 assert.deepEqual(P.evenTimes(listed({},STEPS)),P.evenTimes(listed({},LIST)));
 assert.deepEqual(X.studyRowOf(listed({},STEPS)),X.studyRowOf(listed({},LIST)));assert.match(X.studyRowOf(listed({},STEPS)).note,/5 outputs/);
 assert.deepEqual(X.addExplicit({study:{type:'transient',time:STEPS}}).doc.study.time,STEPS);
});

test('new stored times replace the steps and keep the longest step',()=>{
 const doc=listed(example('moisture_compound3d'),{unit:'h',start:0,stop:4,steps:2,maximum_step:'0.5 h'});
 assert.deepEqual(ME.setLongestStep(doc,'0.25 h').study.time,{unit:'h',start:0,stop:4,steps:2,maximum_step:'0.25 h'});
 assert.deepEqual(ME.setStoredRange(doc,'0 h','6 h','3').study.time,{maximum_step:'0.5 h',unit:'h',values:[0,2,4,6]});
});

test('no page reads the written list of the study times past listedTimes',()=>{
 const dir=path.join(__dirname,'../../packages/simcase/src/simcase/studio/static');
 for(const file of fs.readdirSync(dir).filter(f=>f.endsWith('.mjs')&&f!=='workspace-number.mjs')){
  const found=fs.readFileSync(path.join(dir,file),'utf8').match(/(?<!r\.values\.)study\??\.time\??\.values/g);
  assert.equal(found,null,`${file} reads study.time.values`);
 }
});

test('the porous page keeps the form when its end and steps are set again',()=>{
 const doc=listed(example('porous_drained_layer_step'),{unit:'s',start:0,stop:2,steps:4});
 assert.deepEqual(P.setStudyTimes(doc,'2 s','4').study.time,doc.study.time);
 assert.deepEqual(P.setStudyTimes(doc,'2 s','2').study.time,{unit:'s',values:[0,1,2]});
 const minutes={unit:'min',start:0,stop:2,steps:4};
 assert.deepEqual(P.setStudyTimes(listed(doc,minutes),'120 s','4').study.time,minutes);          // the same times
 assert.deepEqual(P.setStudyTimes(listed(doc,minutes),'60 s','2').study.time,{unit:'s',values:[0,30,60]});
});
