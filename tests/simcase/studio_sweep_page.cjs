// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The sweep page's module (sweep-model.mjs) without a server: its words, the values as they are typed, the state of a run
// and of its points, which numbers are offered, and the graph.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'sweep-model.mjs');});
test.afterEach(()=>M.setLanguage('en'));

test('every text is in both languages, with the same places for values',()=>{
 const {en,ko}=M.STRINGS,places=t=>[...t.matchAll(/\{(\w+)\}/g)].map(m=>m[1]).sort();
 assert.deepEqual(Object.keys(ko),Object.keys(en));
 for(const key of Object.keys(en)){assert.deepEqual(places(ko[key]),places(en[key]),key);assert.match(ko[key].replace(/\{\w+\}/g,''),/[가-힣]/,key);assert.doesNotMatch(en[key],/[가-힣]/,key);}
 assert.throws(()=>M.words('nothing'));
});
test('a number is taken as typed, and what is none is named',()=>{
 for(const [typed,text] of [['.5','0.5'],['5.','5'],['-1E-3','-1E-3'],['+2','2'],['0.10','0.10'],['\u22123','-3']])assert.equal(M.numberText(typed),text);
 for(const typed of ['','abc','1,5','1e','0x10','Infinity','1 2'])assert.equal(M.numberText(typed),null,typed);
 assert.deepEqual(M.typedList(' 1, 2;3\n4 '),{values:['1','2','3','4']});
 assert.deepEqual(M.typedList('1, 2V'),{problem:['bad_value',{text:'2V'}]});
 assert.deepEqual(M.typedList(' , '),{problem:['empty']});
 assert.deepEqual(M.typedRange('0','1','5',200),{from:'0',to:'1',count:5});
 assert.equal(M.typedRange('0','','5',200).problem[0],'bad_end');
 for(const count of ['1','201','2.5','x'])assert.equal(M.typedRange('0','1',count,200).problem[0],'bad_count');
});
const run=(status,points,now=null,values=['1 V','2 V','3 V'])=>({status,values,now,seconds:75,points:points.map(s=>({status:s,seconds:1}))});
test('the state of each point, and what the run says of itself',()=>{
 const going=run('running',['done','cancelled','cancelled'],{point:1,physics:['heat'],iteration:3,stopping:false});
 assert.deepEqual(M.pointStates(going),['done','solving','waiting']);
 assert.equal(M.runLine(going),'Point 2 of 3 (2 V): solving heat, step 3 of its loop');
 assert.deepEqual(M.progressOf(going),{max:3,value:1});
 assert.equal(M.runLine(run('running',[],{point:null,physics:[],stopping:false})),'Reading the document…');
 assert.equal(M.runLine({...going,now:null}),'Another Studio on this computer is solving this sweep.');
 assert.deepEqual(M.pointStates(run('stopped',['done','refused','cancelled'])),['done','refused','cancelled']);
 assert.equal(M.runLine(run('done',['done','refused','done'])),'Finished: 2 of 3 points solved in 1 min 15 s; 1 could not be solved.');
 assert.match(M.runLine(run('interrupted',['done'])),/^Studio was closed while this sweep was running\. 1 of 3/);
 M.setLanguage('ko');assert.match(M.runLine(run('stopped',['done'])),/점 3개 중 푼 1개는 남아/);
});
const result={parameter:'physics.dc.v',unit:'V',solve_order:[['dc'],['heat']],values:['2 V','1 V','3 V'],
 columns:[['dc/balance/current_imbalance','A'],['dc/power','W'],['heat/maximum_temperature','K'],['heat/area','m^2']],
 rows:[{value:2,status:'done',numbers:[1e-17,4,304,1]},{value:1,status:'done',numbers:[2e-17,1,301,1]},{value:3,status:'refused',numbers:[null,null,null,null]}]};
test('the numbers offered are those that change, and the first is the last physics\' largest value',()=>{
 assert.deepEqual(M.shownColumns(result),[1,2]);assert.deepEqual(M.shownColumns(result,true),[0,1,2,3]);
 assert.equal(M.firstColumn(result,[1,2]),2);assert.equal(M.columnLabel(result.columns[2]),'heat › maximum temperature [K]');
 const one={...result,rows:result.rows.slice(0,1)};assert.deepEqual(M.shownColumns(one),[0,1,2,3]);assert.equal(M.firstColumn(one,[0,1,2,3]),2);
 assert.equal(M.firstColumn({...result,columns:[]},[]),null);
});
test('the graph has the points in the order of their values and a cross for a refused one, and no inline style',()=>{
 const svg=M.graphSvg(result,2,{chosen:0});
 assert.deepEqual([...svg.matchAll(/data-sweep-dot="(\d)"/g)].map(m=>m[1]),['1','0']);
 assert.match(svg,/data-sweep-missing="2"/);assert.match(svg,/dot chosen" data-sweep-dot="0"/);assert.doesNotMatch(svg,/style=|NaN/);
 const [[,a],[,b]]=[...svg.match(/points="([^"]+)"/)[1].split(' ')].map(p=>p.split(',').map(Number));assert.ok(a>b);       // 301 K stands below 304 K
 assert.match(M.graphSvg({...result,parameter:'<b>'},2),/&lt;b&gt;/);assert.match(M.graphSvg({...result,rows:result.rows.slice(2)},2),/No solved point/);
});
test('numbers, times and file names',()=>{
 assert.deepEqual([0,302.5123456,1.5e-9,1234567,-0.25,null].map(M.formatNumber),['0','302.512','1.5e-9','1.23457e6','-0.25','—']);
 assert.deepEqual([0.123,9.96,59.4,75,3700,null].map(M.formatTime),['0.12 s','10 s','59 s','1 min 15 s','1 h 1 min','']);
 assert.equal(M.documentName('열과 빛 / 1'),'열과-빛-1.json');assert.equal(M.documentName('','mine.json'),'mine.json');
});
test('several points at once, and what a run that ended has left',()=>{
 const going=run('running',['done','cancelled','cancelled'],{point:2,points:[1,2],workers:2,physics:[],stopping:false});
 assert.deepEqual(M.pointStates(going),['done','solving','solving']);
 assert.equal(M.runLine(going),'1 of 3 points have ended; solving points 2, 3');assert.equal(M.leftOf(going),0);
 const one=run('running',['cancelled','cancelled','cancelled'],{point:0,points:[0],workers:2,physics:[],stopping:false});
 assert.equal(M.runLine(one),'Point 1 of 3 (1 V)');
 assert.equal(M.leftOf(run('stopped',['done','refused','cancelled'])),1);assert.equal(M.leftOf(run('interrupted',[])),3);assert.equal(M.leftOf(run('done',['done','done','done'])),0);
});
test('the values of a physics and of a material of the same name are apart',()=>{
 assert.equal(M.groupLabel({part:'physics',of:'copper'}),'copper');assert.equal(M.groupLabel({part:'materials',of:'copper'}),'Material copper');
});
test('what is drawn: the quantity asked for where a point has it, its name, and the solved points beside one',()=>{
 const f=(name,component=null,unit='Pa')=>({id:component?`${name}.${component}`:name,name,component,unit});
 const maps={dc:[f('electric_potential',null,'V')],structure:[f('temperature',null,'K'),f('von_mises_stress'),f('stress','stress_xy')]},order=[['dc'],['structure']];
 assert.equal(M.fieldToShow(maps,order,null).field.id,'von_mises_stress');
 assert.equal(M.fieldToShow(maps,order,{physics:'structure',id:'stress.stress_xy'}).field.id,'stress.stress_xy');
 assert.deepEqual([M.fieldToShow(maps,order,{physics:'dc',id:'nothing'})].map(x=>[x.physics,x.field.id,x.names]),[['dc','electric_potential',['dc','structure']]]);
 assert.equal(M.fieldToShow({},order,null),null);
 assert.equal(M.fieldLabel(maps.structure[2]),'Stress, xy [Pa]');assert.equal(M.fieldLabel(f('heat_flux','magnitude','W/m^2')),'Heat flux, size [W/m^2]');assert.equal(M.fieldLabel(f('refractive_index',null,'1')),'Refractive index');
 M.setLanguage('ko');assert.equal(M.fieldLabel(f('displacement','x','m')),'변위, x [m]');
 const r=run('done',['done','refused','done']);assert.equal(M.solvedBeside(r,0,1),2);assert.equal(M.solvedBeside(r,2,-1),0);assert.equal(M.solvedBeside(r,2,1),null);
 assert.deepEqual([512,3.14e6,145e6,59e9,null].map(M.formatBytes),['0.51 kB','3.1 MB','145 MB','59 GB','']);
});
