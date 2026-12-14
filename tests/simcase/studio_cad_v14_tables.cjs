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
