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
   assert.deepEqual(kept(empty),kept(before),`${from} -> ${through}`);        // the range, the view and the field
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
