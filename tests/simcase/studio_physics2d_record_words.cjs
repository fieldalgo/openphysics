// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, two additive record keys (pre-registered 2026-12-22, S1 and S2):
//  S1  a record's warnings ({code, path or null, message}) are read as they are; an older record has none; the record
//      check refuses a malformed warning in named words.
//  S2  the balance line reads the record's balance of energy (balance.what 'energy'); a flow balance, or one without
//      `what` (every older record), reads as before; any other kind of balance is refused by the record check.
//  A dimensionless field (unit '') shows no unit in the probe. A flow balance may give a fluid source (the porous
//  adapter's): the line reads the sum, the source and their difference.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
function record(extra={}){
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}},
  fields:[{name:'f',title:'f',unit:'K',where:'nodes',values:b64(Float32Array,[1,2,3])},
   {name:'pe',title:'Cell Peclet number',unit:'',where:'triangles',values:b64(Float32Array,[4.5])}],
  default_field:'f',values:[],...extra};
}

test('S1: warnings are read as the record gives them; an older record has none',()=>{
 assert.deepEqual(P.warningsOf(record()),[]);
 const w=[{code:'W-CELL-PECLET-P1-SUPG',path:'physics.c.element_order',message:'use P2'},{code:'W-X',path:null,message:'m'}];
 assert.deepEqual(P.warningsOf(record({warnings:w})),w);
 assert.equal(P.checkRecord(record({warnings:w})).warnings,w);
});

test('S1: the record check refuses a malformed warning in named words',()=>{
 for(const bad of [{warnings:{}},{warnings:[{code:'W-X',message:'m'}]},{warnings:[{code:1,path:null,message:'m'}]},{warnings:['W-X']}])
  assert.throws(()=>P.checkRecord(record(bad)),/The record's warnings (are a list|each give a code, a path \(or null\) and a message)\./);
});

test('S2: an energy balance reads source, conduction, enthalpy, their sum and its share',()=>{
 const r=record({balance:{what:'energy',source:30,conductive_in:-6e-21,enthalpy_outflow:30.0668689944,sum:-0.0668689944,ratio:0.002224009,unit:'W/m'}});
 assert.equal(P.balanceText(r),'source 30 W/m + heat in by conduction -6e-21 W/m − enthalpy out 30.0669 W/m = -0.066869 W/m; 0.00222 of the largest term');
 assert.equal(P.STRINGS.ko.balance_energy.includes('{ratio}'),true);
});

test('S2: a flow balance, with or without `what`, reads as before; another kind is refused',()=>{
 const flow={sum:1e-12,largest_inflow:2,ratio:5e-13,unit:'m^2/s'};
 const before='sum of the outward flow rates 1e-12 m²/s; 5e-13 of the largest inflow (2 m²/s)';
 assert.equal(P.balanceText(record({balance:flow})),before);
 assert.equal(P.balanceText(record({balance:{...flow,what:'flow'}})),before);
 assert.throws(()=>P.checkRecord(record({balance:{...flow,what:'momentum'}})),/The record's balance is of flow or energy, not "momentum"\./);
});

test('a dimensionless field shows no unit in the probe',()=>{
 assert.match(P.probeText(record(),'pe',[0.2,0.2]),/^Cell Peclet number = 4\.5 at x = 0\.2 m, y = 0\.2 m$/);
 assert.match(P.probeText(record(),'f',[0.2,0.2]),/^f = 1\.6 K at/);
});

test('a flow balance with a fluid source reads the sum, the source and the net against the largest inflow',()=>{
 const r=record({balance:{what:'flow',sum:3e-4,source:1e-4,net:2e-4,largest_inflow:4e-4,ratio:0.5,unit:'m^2/s'}});
 assert.equal(P.balanceText(r),'sum of the outward flow rates 0.0003 m²/s − source 0.0001 m²/s = 0.0002 m²/s; 0.5 of the largest inflow (0.0004 m²/s)');
});

test("a stopped sweep's next step follows the sweep's direction (towards negative voltages: at or above)",async()=>{
 const P=await import(root+'workspace-physics2d.mjs');
 const st=(last,failed)=>({failed_index:4,last_index:3,points:10,contact:'drain',gate:false,failed:{drain:failed,source:0},last:{drain:last,source:0}});
 assert.equal(P.stoppedLines(st(0.6,0.8))[2],'Next step: end the sweep of drain at or below 0.6 V, its last converged voltage.');
 assert.equal(P.stoppedLines(st(-0.6,-0.8))[2],'Next step: end the sweep of drain at or above -0.6 V, its last converged voltage.');
});

test("a force balance (the contact page's, per metre of depth) reads the record's three vectors as they are",async()=>{
 const P=await import(root+'workspace-physics2d.mjs');
 const line=P.balanceText({balance:{what:'force',unit:'N/m',applied:[0,0],reaction:[1.5,-2.25],imbalance:[-1.23456789e-9,3e-12]}});
 assert.equal(line,'applied (0, 0) N/m, reaction (1.5, -2.25) N/m, imbalance (-1.23457e-9, 3e-12) N/m');
});

test('S19: a power balance reads input = viscous + thermal + absorbed (+ porous), its closure and whether it balances',async()=>{
 const P=await import(root+'workspace-physics2d.mjs');
 const b={what:'power',unit:'W/m',input:4.7792e-5,viscous:0,thermal:0,absorbed:3.5662e-5,porous:1.21296e-5,ratio:4.7e-14,bound:1e-9};
 assert.equal(P.balanceText({balance:b}),'input 0.000047792 W/m = viscous 0 + thermal 0 + absorbed at the impedances 0.000035662 + porous 0.0000121296 W/m; closure 4.7e-14: balances (at most 1e-9)');
 assert.equal(P.balanceText({balance:{...b,porous:null,ratio:2e-9}}),'input 0.000047792 W/m = viscous 0 + thermal 0 + absorbed at the impedances 0.000035662 W/m; closure 2e-9, above 1e-9: it does not balance');
 assert.equal(P.balanceText({balance:{...b,bound:undefined}}).endsWith('closure 4.7e-14'),true);
});

test('S19: a power balance with perforated plates adds their dissipation; without them the words are unchanged',async()=>{
 const P=await import(root+'workspace-physics2d.mjs');
 const b={what:'power',unit:'W/m',input:4.65536e-5,viscous:0,thermal:0,absorbed:3.34716e-5,porous:1.09524e-5,plates:2.12966e-6,ratio:3e-14,bound:1e-9};
 assert.equal(P.balanceText({balance:b}),'input 0.0000465536 W/m = viscous 0 + thermal 0 + absorbed at the impedances 0.0000334716 + porous 0.0000109524 + perforated plates 0.00000212966 W/m; closure 3e-14: balances (at most 1e-9)');
 const {plates,...without}=b;
 assert.equal(P.balanceText({balance:without}).includes('perforated'),false);
});
