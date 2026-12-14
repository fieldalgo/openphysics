// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7b temperature tables in Studio (cad_document_v14.md sections 3 and 4), the pure part: the
// editor's rows of a table or a number, the table the rows make (empty rows left out, a cell that is not
// a number named by its row), and the plot of a table. The table's own rules are the reader's (track A).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let T;
test.before(async()=>{T=await import(base+'workspace-cad-tables.mjs');});

test('the three properties that take a table, and what a table is',()=>{
 assert.deepEqual(Object.keys(T.TABLE_UNITS),['electrical_conductivity','young_modulus','thermal_expansion']);
 assert.equal(T.isTable({kelvin:[250,500],values:[1,2]}),true);
 for(const v of [1000,null,undefined,{kelvin:[1]},'x'])assert.equal(T.isTable(v),false,String(v));
});

test('rows of a table, of a number and of nothing',()=>{
 assert.deepEqual(T.tableRows({kelvin:[250,300,400],values:[1200,1000,760]}),[['250','1200'],['300','1000'],['400','760']]);
 // a number becomes a flat table the user can then edit: two points holding it
 assert.deepEqual(T.tableRows(2e11),[['293.15','200000000000'],['393.15','200000000000']]);
 assert.deepEqual(T.tableRows(undefined),[['',''],['','']]);
});

test('the table of the rows: empty rows left out, the first cell that is not a number named',()=>{
 assert.deepEqual(T.rowsTable([['250','1200'],['',''],[' 300 ','1e3'],['400','760']]),{table:{kelvin:[250,300,400],values:[1200,1000,760]}});
 const v=T.rowsTable([['250','1200'],['300','x']]);
 assert.deepEqual(v.problem,{en:'Row 2: the value is not a number.',ko:'2행: 값이(가) 수가 아닙니다.'});
 assert.equal(T.rowsTable([['250','1200'],['','760']]).problem.en,'Row 2: the temperature is not a number.');
 assert.equal(T.rowsTable([['Infinity','1']]).problem.en,'Row 1: the temperature is not a number.');
 // order, count and ranges are not judged here: the reader refuses them with its code and path
 assert.deepEqual(T.rowsTable([['500','1'],['250','2']]),{table:{kelvin:[500,250],values:[1,2]}});
 assert.deepEqual(T.rowsTable([['',''],['','']]),{table:{kelvin:[],values:[]}});
});

test('the plot of a table: temperature across, value up, a flat table at mid-height',()=>{
 const p=T.tablePlot({kelvin:[250,300,500],values:[1200,1000,600]},240,120,8);
 assert.deepEqual(p.kelvin,[250,500]);assert.deepEqual(p.values,[600,1200]);
 assert.deepEqual(p.points[0],[8,8]);assert.deepEqual(p.points[2],[232,112]);
 assert.ok(Math.abs(p.points[1][0]-(8+50/250*224))<1e-12);
 assert.deepEqual(T.tablePlot({kelvin:[250,500],values:[3,3]},240,120,8).points.map(q=>q[1]),[60,60]);
 assert.equal(T.tablePlot({kelvin:[250],values:[3]}),null);
 assert.equal(T.tablePlot(5),null);
});

test('a study\'s coupling as written: the kind\'s keys in order, defaults and empty fields left out',async()=>{
 const S=await import(base+'workspace-cad-studies.mjs');
 assert.deepEqual(S.couplingOf('joule',{thermoelastic:true,tolerance_k:1e-8,iterations:50,relaxation:0.5}),{tolerance_k:1e-8,relaxation:0.5},'thermoelastic is not a Joule key; 50 is the default');
 assert.deepEqual(Object.keys(S.couplingOf('thermo_structural',{relaxation:0.7,iterations:20,thermoelastic:true})),['thermoelastic','iterations','relaxation']);
 assert.equal(S.couplingOf('thermo_structural',{thermoelastic:false,tolerance_k:undefined,iterations:NaN,relaxation:1}),null,'all at default: not written');
 assert.equal(S.couplingOf('electric',{iterations:10}),null,'a kind that takes no coupling');
});

test('Studio checks a coupling as the reader words it, the first field in the written order',async()=>{
 const S=await import(base+'workspace-cad-studies.mjs');
 assert.equal(S.couplingProblem(null,0),null);
 assert.equal(S.couplingProblem({tolerance_k:1e-6,iterations:200,relaxation:1},2),null);
 assert.deepEqual(S.couplingProblem({tolerance_k:2},2),{code:'CAD_RANGE',path:'/studies/2/coupling/tolerance_k',params:{}});
 assert.deepEqual(S.couplingProblem({iterations:2.5},0),{code:'CAD_SCHEMA',path:'/studies/0/coupling/iterations',params:{}});
 assert.deepEqual(S.couplingProblem({iterations:0},0),{code:'CAD_RANGE',path:'/studies/0/coupling/iterations',params:{}});
 assert.deepEqual(S.couplingProblem({relaxation:0},1),{code:'CAD_RANGE',path:'/studies/1/coupling/relaxation',params:{}});
 assert.equal(S.couplingProblem({tolerance_k:1e-12,relaxation:1e-9},1),null);
});

test('where a coupling has no effect: no conductivity table in use, thermoelastic heat over a steady heat',async()=>{
 const S=await import(base+'workspace-cad-studies.mjs');
 const table={kelvin:[250,500],values:[1000,600]};
 const doc={version:14,materials:[{id:'mat1',electrical_conductivity:1000},{id:'mat2',electrical_conductivity:table}],bodies:[{body:'body3',material:'mat1'}],
  studies:[{id:'s1',kind:'joule',coupling:{iterations:20}},{id:'s2',kind:'transient_heat',initial_kelvin:300,time:{end_s:4,steps:4}},
   {id:'s3',kind:'thermo_structural',reference_kelvin:293.15,coupling:{thermoelastic:true}},{id:'s4',kind:'thermo_structural',reference_kelvin:293.15,heat:'s2',coupling:{thermoelastic:true}}]};
 const [joule,,steady,transient]=doc.studies;
 assert.match(S.couplingNotices(doc,joule)[0].en,/^No material in use has a conductivity table, so this coupling has no effect/);
 const used={...doc,bodies:[{body:'body3',material:'mat2'}]};
 assert.deepEqual(S.couplingNotices(used,joule),[],'the table is in use');
 assert.match(S.couplingNotices(doc,steady)[0].en,/^The thermoelastic heat needs a transient heat study/);
 assert.deepEqual(S.couplingNotices(doc,transient),[]);
 assert.deepEqual(S.couplingNotices({...doc,version:13},steady),[],'version 13 has no coupling');
 for(const n of [...S.couplingNotices(doc,joule),...S.couplingNotices(doc,steady)])assert.match(n.ko,/[가-힣]/);
});
