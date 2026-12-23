// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, the run in time (the electrochemistry page's registration, 2026-12-23, added at
// approval, point 2): at an instant without fields (steps.fields_at) the empty map keeps the colour range, the zoom
// and pan and the selected field of the last shown map, so that stepping back to an instant with fields does not jump.
// The view runs on a stubbed server, with the colour range at this instant (where the range would otherwise follow
// the record's top-level values) and over all instants. A warning may name the instant it belongs to: it is listed
// there as well as in the run's list, and the record check refuses an instant the record does not have.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let V,P;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
const MESH={nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}};
const doc=()=>({openphysics:'0.3',name:'cell',physics:{cell:{type:'electrochemistry.tertiary2d'}}});
function record(){
 // fields at instants 0 and 3 of 4; p and q differ at each, and the top level holds instant 3's
 const p=[[1,2,3],[7,8,9]],q=[[10,20,30],[-5,0,5]];
 return {result:P.RECORD,run:'p2d-1',adapter:'electrochem2d',kind:'electrochemistry.tertiary2d',document:doc(),mesh:MESH,
  fields:[{name:'p',title:'p',unit:'V',where:'nodes',values:b64(Float32Array,p[1]),scale:9},{name:'q',title:'q',unit:'V',where:'nodes',values:b64(Float32Array,q[1]),scale:30}],
  default_field:'p',vector:null,values:[['n',3,null]],balance:null,time:{values:[0,1,2,3],unit:'s'},
  steps:{fields:{p:p.map(v=>b64(Float32Array,v)),q:q.map(v=>b64(Float32Array,v))},values:[0,1,2,3].map(k=>[['n',k,null]]),fields_at:[0,3]},
  warnings:[{code:'I-FIRST-STEP-RESTARTED',path:'physics.cell',message:'restarted',instant:1},{code:'W-OTHER',path:null,message:'of the run'}]};
}
function harness(rec){
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url){if(url==='/api/physics2d/check')return {ok:true,adapter:'electrochem2d'};if(url==='/api/physics2d/run')return {run:'p2d-1',status:'running'};return {};},
  async get(url){return url.endsWith('/record')?rec:{run:'p2d-1',status:'done',seconds:1};}};
 return V.createPhysics2dView(ctx);
}
const tick=()=>new Promise(r=>setTimeout(r,0));
const kept=m=>({field:m.field,range:m.range,zoom:m.zoom,center:m.center,min:m.min,max:m.max,rangeNote:m.rangeNote});

for(const range of ['instant','all']){
 test(`an instant without fields keeps the last map's colour range, view and field (range: ${range})`,async()=>{
  const rec=record(),view=harness(rec);view.open(doc());await tick();await view.run();
  assert.equal(view.records().length,1);
  view.showField('q');view.showRange(range);view.showView(4,[0.3,0.4]);
  for(const [from,through] of [[0,1],[3,2],[0,2],[3,1]]){
   view.showInstant(from);const before=view.map();
   assert.equal(before.absent,false);
   if(range==='instant')assert.deepEqual([before.min,before.max],from===0?[10,30]:[-5,5]);
   else assert.deepEqual([before.min,before.max],[-5,30]);
   view.showInstant(through);const empty=view.map();
   assert.equal(empty.absent,true);
   // the range, the view and the field; a range of one instant names the instant it is held from (E2)
   const held=range==='instant'?`Colour range of instant ${from+1}, t = ${from} s, the last shown with fields: ${before.min} to ${before.max} V`:before.rangeNote;
   assert.deepEqual(kept(empty),{...kept(before),rangeNote:held},`${from} -> ${through}`);
   if(range==='all')assert.equal(before.rangeNote,'Colour range over the 2 kept instants: -5 to 30 V');   // E1
   view.showInstant(from);assert.deepEqual(kept(view.map()),kept(before),`back to ${from}`);
  }
 });
}

test('a held range is of the same run, field and range choice only',()=>{
 const m={name:'q',absent:true,range:'instant',min:Infinity,max:-Infinity,absentNote:'not kept'};
 const last={name:'q',range:'instant',min:1,max:2,flat:false,zero:false,rangeNote:'Colour range at this instant: 1 to 2 V'};
 assert.deepEqual([P.heldModel(m,last).min,P.heldModel(m,last).max,P.heldModel(m,last).held],[1,2,true]);
 assert.equal(P.heldModel(m,{...last,name:'p'}),m);
 assert.equal(P.heldModel(m,{...last,range:'all'}),m);
 assert.equal(P.heldModel(m,null),m);
 const shown={...m,absent:undefined};assert.equal(P.heldModel(shown,last),shown);
});

test('a warning that names an instant is listed there as well as in the run\'s list',()=>{
 const rec=record();
 assert.ok(P.checkRecord(rec));
 assert.deepEqual(P.warningsAt(P.atInstant(rec,1)).map(w=>w.code),['I-FIRST-STEP-RESTARTED']);
 for(const k of [0,2,3])assert.deepEqual(P.warningsAt(P.atInstant(rec,k)),[]);
 for(const k of [0,1,2,3])assert.deepEqual(P.warningsOf(P.atInstant(rec,k)).map(w=>w.code),['I-FIRST-STEP-RESTARTED','W-OTHER']);
 assert.deepEqual(P.warningsAt({...rec,time:undefined,steps:undefined}),[]);     // a record without time: none
 const bad=record();bad.warnings[0].instant=4;
 assert.throws(()=>P.checkRecord(bad),/The record's warning I-FIRST-STEP-RESTARTED names an instant that is not one of its instants\./);
});

// review fixes E1-E3 (post hoc, after the review of the electrochemistry page's run in time)
const ko=(key,vars)=>P.STRINGS.ko[key].replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));

test('E1: with steps.fields_at the colour range is over the kept instants, and says so; without it, over all',()=>{
 const rec=record(),m=P.fieldModel(P.atInstant(rec,3),'q');
 assert.deepEqual([m.min,m.max],[-5,30]);
 assert.equal(m.rangeNote,'Colour range over the 2 kept instants: -5 to 30 V');
 assert.equal(ko('range_note_kept',{n:2,min:-5,max:30,unit:'V'}),'남긴 2개 순간 전체의 색 범위: -5–30 V');
 const all=record();delete all.steps.fields_at;all.time.values=[0,3];all.steps.values=all.steps.values.slice(0,2);
 assert.equal(P.fieldModel(P.atInstant(all,1),'q').rangeNote,'Colour range over all 2 instants: -5 to 30 V');
 // a sweep and a load path say points and steps
 const sweep={...record(),time:undefined,sweep:{points:[0,1,2,3].map(i=>({index:i,voltages:{a:i}}))}};
 assert.equal(P.fieldModel(P.atInstant(sweep,3),'q').rangeNote,'Colour range over the 2 kept points: -5 to 30 V');
});

test('E2: the held range of one instant names that instant, in English and Korean',()=>{
 const rec=record();
 const last=P.fieldModel(P.atInstant(rec,3),'q',{range:'instant'}),empty=P.fieldModel(P.atInstant(rec,1),'q',{range:'instant'});
 const held=P.heldModel(empty,last);
 assert.deepEqual([held.min,held.max,held.held],[-5,5,true]);
 assert.equal(held.rangeNote,'Colour range of instant 4, t = 3 s, the last shown with fields: -5 to 5 V');
 assert.equal(ko('range_note_held',{at:ko('held_instant',{k:4,t:3,unit:'s'}),min:-5,max:5,unit:'V'}),
  '장이 있는 마지막으로 보인 4번째 순간(t = 3 s)의 색 범위: -5–5 V');
 // over the kept instants the held line is the same line (the range is the same at every instant)
 const lastAll=P.fieldModel(P.atInstant(rec,3),'q'),heldAll=P.heldModel(P.fieldModel(P.atInstant(rec,1),'q'),lastAll);
 assert.equal(heldAll.rangeNote,lastAll.rangeNote);
});

test('E3: a field without a value at the shown instant has no colour range there, and the line says so',()=>{
 const rec=record();rec.fields[0].no_value_at=[0];rec.fields[0].no_value_note='at t = 0 the potential is the solver\'s start, not a solution';
 const at0=P.fieldModel(P.atInstant(rec,0),'p',{range:'instant'});
 assert.equal(at0.none,true);
 assert.equal(at0.rangeNote,'Colour range at this instant: none (p has no value at this instant)');
 assert.doesNotMatch(at0.rangeNote,/Infinity/);
 assert.equal(ko('range_note_none',{field:'p'}),'이 순간의 색 범위: 없음(p: 이 순간에는 값이 없음)');
 // over the kept instants the instant without a value is left out, as before
 const all=P.fieldModel(P.atInstant(rec,0),'p');
 assert.deepEqual([all.min,all.max,all.none],[7,9,false]);
 assert.equal(all.rangeNote,'Colour range over the 2 kept instants: 7 to 9 V');
 // a range held from it says there was no value there
 const held=P.heldModel(P.fieldModel(P.atInstant(rec,1),'p',{range:'instant'}),at0);
 assert.equal(held.rangeNote,'Colour range of instant 1, t = 0 s, the last shown with fields: none (p has no value there)');
 // and through the view: at t = 0 at this instant, then at an instant without fields
 const view=harness(rec);view.open(doc());
 return tick().then(()=>view.run()).then(()=>{view.showField('p');view.showRange('instant');view.showInstant(0);
  assert.equal(view.map().rangeNote,'Colour range at this instant: none (p has no value at this instant)');
  view.showInstant(1);assert.equal(view.map().rangeNote,'Colour range of instant 1, t = 0 s, the last shown with fields: none (p has no value there)');});
});

// review fix S5 (post hoc): at an instant without fields, switching the colour range never claims numbers "at this
// instant"; the range over the kept instants is the same at every instant and keeps its line
test('S5: switching the colour range at an instant without fields holds a range of one instant, or the kept range',async()=>{
 const KEPT='Colour range over the 2 kept instants: -5 to 30 V';
 const line=m=>[m.rangeNote,m.min,m.max,m.field,m.zoom,m.center];
 const view=harness(record());view.open(doc());await tick();await view.run();
 view.showField('q');view.showView(4,[0.3,0.4]);
 // no map was ever shown at "at this instant": the range of the last instant with fields before this one (instant 1)
 view.showInstant(3);assert.equal(view.map().rangeNote,KEPT);
 view.showInstant(2);assert.equal(view.map().absent,true);
 assert.deepEqual(line(view.map()),[KEPT,-5,30,'q',4,[0.3,0.4]]);
 view.showRange('instant');
 assert.deepEqual(line(view.map()),['Colour range of instant 1, t = 0 s, the last with fields before this one: 10 to 30 V',10,30,'q',4,[0.3,0.4]]);
 assert.doesNotMatch(view.map().rangeNote,/at this instant/);
 view.showRange('all');assert.deepEqual(line(view.map()),[KEPT,-5,30,'q',4,[0.3,0.4]]);
 // a map shown at "at this instant" (instant 4): its range is held, with its words
 view.showRange('instant');view.showInstant(3);assert.deepEqual([view.map().min,view.map().max],[-5,5]);
 view.showRange('all');view.showInstant(1);assert.deepEqual(line(view.map()),[KEPT,-5,30,'q',4,[0.3,0.4]]);
 view.showRange('instant');
 assert.deepEqual(line(view.map()),['Colour range of instant 4, t = 3 s, the last shown with fields: -5 to 5 V',-5,5,'q',4,[0.3,0.4]]);
 view.showRange('all');assert.deepEqual(line(view.map()),[KEPT,-5,30,'q',4,[0.3,0.4]]);
});

test('S5: with no fields kept at or before the instant there is no range at this instant, in English and Korean',()=>{
 const rec=record();rec.steps.fields_at=[2,3];
 const m=P.fieldModel(P.atInstant(rec,1),'q',{range:'instant'});
 assert.deepEqual([m.none,m.min,m.max],[true,Infinity,-Infinity]);
 assert.equal(m.rangeNote,'Colour range at this instant: none (no fields are kept at or before this instant)');
 assert.equal(ko('range_note_unkept',{}),'이 순간의 색 범위: 없음(이 순간까지 남긴 장이 없음)');
 assert.equal(ko('range_note_held_before',{at:ko('held_instant',{k:1,t:0,unit:'s'}),min:10,max:30,unit:'V'}),
  '이 앞에서 장이 있는 마지막 1번째 순간(t = 0 s)의 색 범위: 10–30 V');
 // over the kept instants: the kept range and its line
 assert.equal(P.fieldModel(P.atInstant(rec,1),'q').rangeNote,'Colour range over the 2 kept instants: -5 to 30 V');
});
