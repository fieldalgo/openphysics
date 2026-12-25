// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 2D page's histories against time (S20): a record's history may be a list (each drawn with its own title and
// unit), a record with one history reads as before, and the plot can start at the shown instant (`from`).
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,V;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');V=await import(root+'workspace-physics2d-view.mjs');});
const t=[0,0.5,1,1.5,2];
const rates={title:'Outward flow rate',unit:'m²/s',x:{values:t,unit:'s'},series:[{name:'left',values:[0,-1,-2,-3,-4]},{name:'right',values:[0,1,2,3,4]}]};
const forces={title:'Wall force',unit:'N/m',x:{values:t.slice(1),unit:'s'},series:[{name:'bottom x',values:[1,2,3,4]}]};
const newton={title:'Newton residual',unit:'1',log:true,x:{values:t.slice(1),unit:'s'},series:[{name:'end of step',values:[1e-12,1e-13,1e-11,1e-12]}]};
const polylines=svg=>[...svg.matchAll(/<polyline[^>]*points="([^"]*)"/g)].map(m=>m[1].trim().split(' ').length);

test('S20: one history reads as before; a list gives every history, in order', ()=>{
 assert.equal(P.historiesOf({history:rates}).length,1);
 assert.deepEqual(P.historyOf({history:rates}),P.historiesOf({history:rates})[0]);
 const all=P.historiesOf({history:[rates,forces,newton]});
 assert.deepEqual(all.map(h=>[h.title,h.unit]),[['Outward flow rate','m²/s'],['Wall force','N/m'],['Newton residual','1']]);
 assert.deepEqual(P.historyOf({history:[rates,forces]}),all[0]);
 assert.deepEqual(P.historiesOf({history:null}),[]);assert.deepEqual(P.historiesOf({history:[]}),[]);
 assert.deepEqual(all[1].series[0].points,[[0.5,1],[1,2],[1.5,3],[2,4]]);
});

test('S20: the plot from the shown instant keeps the points at or after it', ()=>{
 const h=P.historiesOf({history:rates})[0];
 assert.deepEqual(polylines(V.seriesSvg(h)),[5,5]);
 assert.deepEqual(polylines(V.seriesSvg(h,{from:1})),[3,3]);
 assert.deepEqual(polylines(V.seriesSvg(h,{from:2})),[1,1]);
 assert.equal(V.seriesSvg(h,{from:3}),'');
 assert.match(V.seriesSvg(h,{from:1,at:1.5}),/t \(s\), 1 to 2; m²\/s/);
 assert.match(V.seriesSvg(h,{at:1.5}),/data-p2d-history-at/);
});

test('S20: a logarithmic history is drawn on log10 of its values', ()=>{
 const h=P.historiesOf({history:newton})[0];
 const svg=V.seriesSvg(h);
 assert.match(svg,/log10 1/);assert.match(svg,/>-11</);assert.match(svg,/>-13</);
});

test('S20: the words are in English and Korean', ()=>{
 for(const k of ['history_range','history_all','history_from','history_from_note'])assert.ok(P.STRINGS.en[k]&&/[\uac00-\ud7a3]/.test(P.STRINGS.ko[k]),k);
});

test("S20: the shown instant's place on the axis comes from the record's axis, not from its time alone", ()=>{
 const r={time:{values:[0,0.5,1],unit:'s'}};
 assert.deepEqual(P.axisAt(r,1),{value:0.5,unit:'s'});
 assert.equal(P.axisAt(r,3),null);assert.equal(P.axisAt(r,-1),null);assert.equal(P.axisAt(r,null),null);
 assert.equal(P.axisAt({},0),null);
 assert.deepEqual(P.axisAt({path:{points:[{index:1,load_factor:0.25},{index:2,load_factor:0.5}]}},1),{value:0.5,unit:'1'});
 assert.deepEqual(P.axisAt({frequency:{values:[100,200],unit:'Hz'}},0),{value:100,unit:'Hz'});
 assert.equal(P.axisAt({sweep:{points:[{index:0}]}},0),null);
 assert.equal(P.words('history_from_note',{at:'t = 0.5 s (instant 2 of 3)'}),'from t = 0.5 s (instant 2 of 3)');
});

test('a history the adapter collapses starts closed and stays open once opened; other adapters keep a plain title', ()=>{
 const h=P.historiesOf({history:newton})[0],svg=V.seriesSvg(h),flow={collapsedHistory:x=>x.log===true};
 assert.equal(V.historyBlock(h,svg,{}),`<p class="note" data-p2d-history-title>Newton residual</p>${svg}`);
 assert.equal(V.historyBlock(h,svg,undefined),`<p class="note" data-p2d-history-title>Newton residual</p>${svg}`);
 const closed=V.historyBlock(h,svg,flow);
 assert.match(closed,/^<details data-p2d-history-details="Newton residual"><summary class="note" data-p2d-history-title>Newton residual<\/summary><svg/);
 assert.match(V.historyBlock(h,svg,flow,new Set(['Newton residual'])),/^<details data-p2d-history-details="Newton residual" open>/);
 const rateBlock=V.historyBlock(P.historiesOf({history:rates})[0],'',flow);
 assert.equal(rateBlock,'<p class="note" data-p2d-history-title>Outward flow rate</p>');
});

test('the flow adapter collapses its log histories only', async()=>{
 const {FLOW_ADAPTER}=await import(root+'workspace-physics2d-flow.mjs');
 assert.equal(FLOW_ADAPTER.collapsedHistory(newton),true);
 assert.equal(FLOW_ADAPTER.collapsedHistory(rates),false);
 const {CONJUGATE_ADAPTER}=await import(root+'workspace-physics2d-conjugate.mjs');
 assert.equal(CONJUGATE_ADAPTER.collapsedHistory,undefined);
});

test("the streamline controls use the adapter's label when it gives one; other kinds keep the shell's words", async()=>{
 const {FLOW_ADAPTER}=await import(root+'workspace-physics2d-flow.mjs');
 const {POROUS_ADAPTER}=await import(root+'workspace-physics2d-porous.mjs');
 const flow=t=>({openphysics:'0.3',physics:{f:{type:t}}});
 assert.deepEqual(P.streamlineWords(FLOW_ADAPTER,flow('flow.transient_navier_stokes2d')),
  {seed:'places a seed of instantaneous streamlines',clear:'Clear instantaneous streamlines'});
 const own={seed:P.W.click_seed,clear:P.W.clear_streamlines};
 assert.deepEqual(P.streamlineWords(FLOW_ADAPTER,flow('flow.navier_stokes2d')),own);
 assert.deepEqual(P.streamlineWords(FLOW_ADAPTER,flow('flow.stokes2d')),own);
 assert.deepEqual(P.streamlineWords(POROUS_ADAPTER,{physics:{d:{type:'flow.darcy2d'}}}),own);
 assert.deepEqual(P.streamlineWords(undefined,null),own);
 assert.deepEqual(P.streamlineWords(FLOW_ADAPTER,null),own);
 assert.deepEqual(own,{seed:'places a streamline seed',clear:'Clear streamlines'});
 for(const k of ['click_seed_label','clear_label'])assert.ok(/[\uac00-\ud7a3]/.test(P.STRINGS.ko[k]),k);
});

test('a history that gives its own x of each instant (x.at) is marked there, titled by its x; others as before', ()=>{
 const curve={title:'Reaction of top, y',unit:'N/m',x:{values:[0,1e-3,2e-3,3e-3],unit:'m',title:'top u_y',at:[1e-3,3e-3]},
  series:[{name:'top y',values:[0,10,20,15]}]};
 const r={time:{values:[0.4,0.8],unit:'1'},history:[curve]};
 const h=P.historiesOf(r)[0];
 assert.deepEqual(h.x,{unit:'m',title:'top u_y',at:[1e-3,3e-3]});
 assert.equal(P.historyMarkAt(h,r,0),1e-3);assert.equal(P.historyMarkAt(h,r,1),3e-3);
 assert.equal(P.historyMarkAt(h,r,2),null);assert.equal(P.historyMarkAt(h,r,null),null);
 const plain=P.historiesOf({history:rates})[0];
 assert.deepEqual(plain.x,{unit:'s'});
 assert.equal(P.historyMarkAt(plain,{time:{values:t,unit:'s'}},3),1.5);
 assert.equal(P.historyMarkAt(plain,{},3),null);
 const svg=V.seriesSvg(h,{at:P.historyMarkAt(h,r,1)});
 assert.match(svg,/top u_y \(m\), 0 to 0\.003; N\/m/);
 const at=Number(svg.match(/data-p2d-history-at x1="([^"]+)"/)[1]),x0=Number(V.seriesSvg(h,{at:0}).match(/data-p2d-history-at x1="([^"]+)"/)[1]);
 assert.ok(at>x0);                                                         // the marker at u = 3 mm, right of u = 0
 assert.match(V.seriesSvg(plain,{at:1}),/t \(s\), 0 to 2; m²\/s/);         // a time history keeps its axis words
});
