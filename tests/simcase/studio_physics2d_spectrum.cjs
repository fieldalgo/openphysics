// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, S18 (pre-registered 2026-12-23, the boundary-layer acoustics page): a history over
// frequency (history.form 'spectrum'): x the frequencies (a log axis when they span more than one decade), one series
// per row with its own unit, a null a gap (no line through it, a grey mark, said in words). The record check refuses
// a malformed spectrum; the other histories read as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,V;
test.before(async()=>{
 globalThis.ResizeObserver=class{observe(){}disconnect(){}};
 P=await import(root+'workspace-physics2d.mjs');V=await import(root+'workspace-physics2d-view.mjs');
});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
const HISTORY={form:'spectrum',title:'Over frequency',x:{values:[250,500,1000,2000],unit:'Hz'},
 series:[{name:'Transmission loss',unit:'dB',values:[2.15,4.37,10.4,18.9]},{name:'Absorption coefficient',unit:'1',values:[0.2,null,0.6,0.8]}]};
function record(history=HISTORY){
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}},
  fields:[{name:'p',title:'p',unit:'Pa',where:'nodes',values:b64(Float32Array,[0,1,2])}],default_field:'p',vector:null,values:[],history};
}

test('S18: each series against frequency, a null a gap, the axis log past a decade',()=>{
 const r=record();assert.ok(P.checkRecord(r));
 const h=P.historyOf(r);
 assert.equal(h.form,'spectrum');assert.equal(h.x.log,false);   // 250 to 2000 Hz: 8 times, not a decade
 assert.deepEqual(h.series[1].points,[[250,0.2],[500,null],[1000,0.6],[2000,0.8]]);
 assert.equal(h.series[0].unit,'dB');
 assert.equal(P.historyOf(record({...HISTORY,x:{values:[100,1000,5000],unit:'Hz'},series:[{name:'a',unit:'1',values:[1,2,3]}]})).x.log,true);
 const svg=V.spectrumSvg(h,{at:1000});
 assert.equal((svg.match(/data-p2d-spectrum="/g)||[]).length,2);
 const second=svg.split('data-p2d-spectrum="Absorption coefficient"')[1];
 assert.equal((second.match(/<polyline/g)||[]).length,2);       // the line is broken at the gap
 assert.match(second,/data-p2d-spectrum-gap="1"/);
 assert.match(second,/no value at 500 Hz/);
 assert.match(svg,/data-p2d-history-at/);
});

test('S18: a malformed spectrum is refused; an older history reads as before',()=>{
 for(const bad of [{...HISTORY,x:{values:[0,500],unit:'Hz'}},{...HISTORY,series:[{name:'a',values:[1,2]}]},{...HISTORY,series:[{name:'a',values:[1,'x',3,4]}]}])
  assert.throws(()=>P.checkRecord(record(bad)),/spectrum gives its frequencies \(above 0\) and, per series, a name and one number or null per frequency\./);
 const old=P.historyOf(record({title:'residual',log:true,values:[1,0.1,0.01]}));
 assert.deepEqual(old,{title:'residual',log:true,points:[[1,1],[2,0.1],[3,0.01]]});
});
