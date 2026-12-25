// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, a transient run's record (pre-registered 2026-12-22, S4): `time` and per-instant
// `steps`. atInstant gives the fields, the vector, the boundary rows and the values at an instant, shares the mesh,
// computes a field given `of_vector` from the instant's vector, and the last instant is the record's own arrays; the
// record check refuses a step list of the wrong length; the history gives each series against time.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
function record(extra={}){
 const steps={fields:{p:[[0,0,0],[1,2,3],[2,4,6]].map(v=>b64(Float32Array,v))},vector:[[0,0],[1,0],[0,-3]].map(v=>b64(Float32Array,v)),
  boundary_rows:[[{name:'top',flow_rate:0}],[{name:'top',flow_rate:-1}],[{name:'top',flow_rate:-2}]],values:[[['k',0,null]],[['k',1,null]],[['k',2,null]]]};
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}},
  fields:[{name:'p',title:'p',unit:'Pa',where:'nodes',values:steps.fields.p[2]},
   {name:'q',title:'|q|',unit:'m/s',where:'triangles',of_vector:'magnitude',values:b64(Float32Array,[3])},
   {name:'qy',title:'q_y',unit:'m/s',where:'triangles',of_vector:'y',values:b64(Float32Array,[-3])}],default_field:'p',
  vector:{name:'q',title:'q',unit:'m/s',interpolation:'p0',values:steps.vector[2]},
  boundary:{columns:[{key:'flow_rate',title:'flow',unit:'m^2/s'}],rows:steps.boundary_rows[2]},values:steps.values[2],
  time:{values:[0,0.5,1],unit:'s',of:5},steps,
  history:{title:'outward flow rate',unit:'m^2/s',x:{values:[0,0.5,1],unit:'s'},series:[{name:'top',values:[0,-1,-2]}]},...extra};
}

test('S4: each instant gives its fields, vector, rows and values; the mesh is shared',()=>{
 const r=record();
 assert.equal(P.instantsOf(r),3);
 const a=P.atInstant(r,1);
 assert.deepEqual(Array.from(P.fieldValues(a,'p')),[1,2,3]);
 assert.deepEqual(Array.from(P.fieldValues(a,'q')),[1]);
 assert.deepEqual(P.vectorAt(a,[0.2,0.2]),[1,0]);
 assert.deepEqual(a.boundary.rows,[{name:'top',flow_rate:-1}]);
 assert.deepEqual(P.valueRows(a),[['k','1']]);
 assert.equal(P.meshOf(a),P.meshOf(r));
 assert.equal(P.atInstant(r,1),a);                        // built once
 const last=P.atInstant(r,2);
 assert.deepEqual(Array.from(P.fieldValues(last,'p')),Array.from(P.fieldValues(r,'p')));
 assert.deepEqual(Array.from(P.fieldValues(last,'qy')),[-3]);
 assert.match(P.probeText(P.atInstant(r,0),'p',[0.25,0.25]),/^p = 0 Pa; q = \(0, 0\) m\/s/);
 assert.equal(P.instantText(r,1),'t = 0.5 s (instant 2 of 3)');
 assert.throws(()=>P.atInstant(r,3),/An instant is a whole number from 0 to 2\./);
});

test('S4: a record without time is itself at every call',()=>{
 const r=record({time:undefined,steps:undefined});
 assert.equal(P.instantsOf(r),0);
 assert.equal(P.atInstant(r,0),r);
});

test('S4: the record check refuses a step list of the wrong length or an unknown field',()=>{
 assert.ok(P.checkRecord(record()));
 const short=record();short.steps.vector=short.steps.vector.slice(1);
 assert.throws(()=>P.checkRecord(short),/vector has 2 instants, not 3\./);
 const stray=record();stray.steps.fields.zz=stray.steps.fields.p;
 assert.throws(()=>P.checkRecord(stray),/steps name a field zz it does not have\./);
 assert.throws(()=>P.checkRecord(record({time:{values:[],unit:'s'}})),/time gives its instants/);
 const bad=record();bad.fields[1].of_vector='z';
 assert.throws(()=>P.checkRecord(bad),/is of the vector's magnitude, x or y\./);
});

test('S4: the history gives each series against time; an iteration history reads as before',()=>{
 const h=P.historyOf(record());
 assert.deepEqual(h.series,[{name:'top',points:[[0,0],[0.5,-1],[1,-2]]}]);
 assert.equal(h.x.unit,'s');
 assert.deepEqual(P.historyOf(record({history:{title:'r',values:[1,0.1],log:true}})),{title:'r',log:true,points:[[1,1],[2,0.1]]});
});

test('S4: the colour range is over all kept instants by default, or the instant\'s own; the legend says which',()=>{
 const r=record(),a=P.atInstant(r,1);
 const all=P.fieldModel(a,'p'),one=P.fieldModel(a,'p',{range:'instant'});
 assert.deepEqual([all.min,all.max,all.range],[0,6,'all']);
 assert.deepEqual([one.min,one.max,one.range],[1,3,'instant']);
 assert.equal(all.rangeNote,'Colour range over all 3 instants: 0 to 6 Pa');
 assert.equal(one.rangeNote,'Colour range at this instant: 1 to 3 Pa');
 const q=P.fieldModel(a,'q');assert.deepEqual([q.min,q.max],[0,3]);   // |q| over the instants' vectors
 const plain=record({time:undefined,steps:undefined});
 assert.equal(P.fieldModel(plain,'p').rangeNote,undefined);
});

test('S4: the kept instants are said when the run had more',()=>{
 assert.equal(P.keptText(record()),'fields, boundary rows and values kept at 3 of 5 instants (evenly spaced); the Over time history has every instant');
 assert.equal(P.keptText(record({time:{values:[0,0.5,1],unit:'s',of:3}})),'');
 assert.equal(P.keptText(record({time:undefined,steps:undefined})),'');
});

test("the record check refuses a history whose x.at does not mark every kept instant", ()=>{
 const h=at=>({title:'curve',unit:'N/m',x:{values:[0,1,2],unit:'m',...(at===undefined?{}:{at})},series:[{name:'y',values:[0,1,2]}]});
 P.checkRecord(record({history:h([0,1,2])}));P.checkRecord(record({history:[h(undefined),h([0,1,2])]}));
 for(const bad of [[0,1],[0,1,2,3],[0,NaN,2],'0,1,2'])
  assert.throws(()=>P.checkRecord(record({history:[h(bad)]})),/The record's history "curve" marks (\d+|no) instants, not 3\./);
});
