// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page: every plot carries its values as a table (its text equivalent), in a closed <details>
// under it: a history against time (the values as given, not their log10), the convergence history, the
// current–voltage curve (a point under its rounding scale says so), the spectrum (a gap is "—") and a contact profile.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let V,P;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});
const rows=html=>[...html.matchAll(/<tr>(.*?)<\/tr>/g)].map(m=>[...m[1].matchAll(/<t[hd][^>]*>(.*?)<\/t[hd]>/g)].map(c=>c[1]));
const tables=html=>[...html.matchAll(/<details class="p2d-plot-table"[^>]*>.*?<\/details>/g)].map(m=>m[0]);

test('a history against time: one row per instant, one column per series, the values as given (a log history too)',()=>{
 const h=P.historyOf({history:{title:'Residual',log:true,unit:'1',x:{values:[0,0.5,1],unit:'s'},series:[{name:'r',values:[1e-3,1e-6,1e-9]},{name:'q',values:[2,3,4]}]}});
 const html=V.seriesSvg(h),[t]=tables(html);
 assert.ok(t&&!/ open/.test(t.slice(0,60)),'one closed table');
 assert.match(t,/<summary>Table of the values: Residual<\/summary>/);
 assert.deepEqual(rows(t),[['t (s)','r','q'],['0','0.001','2'],['0.5','0.000001','3'],['1','1e-9','4']]);
});

test('the convergence history, the I–V curve, the spectrum and a profile each carry their table',()=>{
 const conv=V.historySvg({title:'Newton residual',log:true,points:[[1,1e-2],[2,1e-8]]});
 assert.deepEqual(rows(tables(conv)[0]),[['Step','Newton residual'],['1','0.01'],['2','1e-8']]);
 const iv={title:'I–V',x:{values:[0,0.5],unit:'V',label:'V_a'},unit:'A',range:{lo:-12,hi:-3},zeros:[],none:false,
  series:[{name:'anode',zero:false,points:[{i:0,x:0,current:1e-20,scale:1e-15,below:true},{i:1,x:0.5,current:-2e-4,scale:1e-15,below:false}]}]};
 assert.deepEqual(rows(tables(V.ivSvg(iv))[0]),[['V_a (V)','anode (A)'],['0','below rounding'],['0.5','-0.0002']]);
 const sp={title:'Over frequency',x:{values:[100,200],unit:'Hz',label:'f',log:false},series:[{name:'TL',unit:'dB',points:[[100,3.5],[200,null]]}]};
 assert.deepEqual(rows(tables(V.spectrumSvg(sp))[0]),[['f (Hz)','TL (dB)'],['100','3.5'],['200','—']]);
 const pr={name:'top',friction:false,maxPressure:5,chains:[{points:[{s:0,pressure:0,gap:1e-4,mark:'open'},{s:0.01,pressure:5,gap:0,mark:'contact'}]}]};
 assert.deepEqual(rows(tables(V.profileSvg(pr))[0]),[['Chain','s (m)','contact pressure (Pa)','gap (m)','Mark'],['1','0','0','0.0001','open'],['1','0.01','5','0','in contact']]);
});

test('the table words are in English and Korean',()=>{
 for(const k of ['plot_table','table_chain','table_mark','step','below_rounding_short'])assert.ok(P.STRINGS.en[k]&&/[\uac00-\ud7a3]/.test(P.STRINGS.ko[k]),k);
});

// E9: each graph's "CSV of this graph" holds the plotted numbers exactly, headers "name [unit]"
const unesc=s=>s.replace(/&quot;/g,'"').replace(/&#39;/g,"'").replace(/&lt;/g,'<').replace(/&gt;/g,'>').replace(/&amp;/g,'&');
const csvOf=html=>{const m=/data-p2d-graph-csv="([^"]*)"/.exec(html);assert.ok(m,'a CSV button');
 return unesc(m[1]).trimEnd().split('\n').map(line=>line.split(','));};
const exact=(cell,v)=>v===null?cell==='':Object.is(Number(cell),v)||(Number.isNaN(v)&&cell==='NaN');

test('E9: a history against time, the convergence history, the I–V curve, the spectrum and a profile: their CSV is exact',()=>{
 const values=[0.1+0.2,-0,1e-300,Math.PI],t=[0,1/3,2/3,1];
 const h=P.historyOf({history:{title:'Flow',unit:'m²/s',x:{values:t,unit:'s'},series:[{name:'left',values}]}});
 const rows=csvOf(V.seriesSvg(h));
 assert.deepEqual(rows[0],['t [s]','left [m²/s]']);
 rows.slice(1).forEach((r,i)=>{assert.ok(exact(r[0],t[i])&&exact(r[1],values[i]),r.join());});
 const conv=csvOf(V.historySvg({title:'Newton residual',log:true,points:[[1,1e-2],[2,1.2345678901234567e-9]]}));
 assert.deepEqual(conv,[['Step','Newton residual'],['1','0.01'],['2',String(1.2345678901234567e-9)]]);
 const iv={title:'I–V',x:{values:[0,0.05],unit:'V',label:'V_a'},unit:'A',range:{lo:-12,hi:-3},zeros:[],none:false,
  series:[{name:'anode',zero:false,points:[{i:0,x:0,current:1e-20,scale:1e-15,below:true},{i:1,x:0.05,current:-2.0000000000000004e-4,scale:1e-15,below:false}]}]};
 assert.deepEqual(csvOf(V.ivSvg(iv)),[['V_a [V]','anode [A]'],['0','below rounding'],['0.05','-0.00020000000000000004']]);
 const sp={title:'Over frequency',x:{values:[100,200],unit:'Hz',label:'f',log:false},series:[{name:'TL',unit:'dB',points:[[100,3.5],[200,null]]}]};
 assert.deepEqual(csvOf(V.spectrumSvg(sp)),[['f [Hz]','TL [dB]'],['100','3.5'],['200','']]);
 const pr={name:'top, pair 1',friction:false,maxPressure:5,chains:[{points:[{s:0,pressure:0,gap:1e-4,mark:'open'}]}]};
 assert.deepEqual(csvOf(V.profileSvg(pr)),[['Chain','s [m]','contact pressure [Pa]','gap [m]','Mark'],['1','0','0','0.0001','open']]);
 assert.equal(V.csvName('Load–displacement: the reaction of top'),'load-displacement-the-reaction-of-top.csv');
});
