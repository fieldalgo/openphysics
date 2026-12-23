// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's parameter-fit page module (fit-model.mjs) without a server: the line of the points the reader left out
// (M9 b, f), from a record built here: which points, how many of all the rows given, why, in English and Korean; the
// rows of a CSV the page lists to leave out; the spec the page sends with them. The checks on records the server
// writes are in test_studio_fit_left_out.py through studio_fit_runner.mjs.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'fit-model.mjs');});

function record(left){
 const fit={status:'converged',message:'',parameters:[],residuals:[{name:'T0'},{name:'T2'},{name:'T4'}],level:0.95};
 if(left)fit.left_out=left;
 return {result:M.RECORD,run:'fit-test',kind:'thermal.steady2d',document:{},spec:{parameters:[],data:{}},csv_text:'',fit};
}

test('the line names each point left out with its line and reason, and counts every row given',()=>{
 const r=record([{curve:'data',name:'T1',line:3,reason:'the probe came loose'},{curve:'data',name:'T3',line:null,reason:'outlier'}]);
 M.setLanguage('en');
 assert.equal(M.leftOutLine(r),'Points left out (not in the fit): 2 of 5 — T1 (line 3): the probe came loose; T3: outlier');
 M.setLanguage('ko');
 assert.equal(M.leftOutLine(r),'제외한 점 (맞춤에 쓰지 않음): 5개 중 2개 — T1 (3행): the probe came loose; T3: outlier');
 M.setLanguage('en');
});

test('a fit with nothing left out, or saved before (no left_out), says none',()=>{
 M.setLanguage('en');
 assert.equal(M.leftOutLine(record([])),'Points left out: none of 3');
 assert.equal(M.leftOutLine(record(null)),'Points left out: none of 3');
 M.setLanguage('ko');
 assert.equal(M.leftOutLine(record(null)),'제외한 점: 3개 중 없음');
 M.setLanguage('en');
});

test('every word of the left-out line has a Korean entry',()=>{
 for(const k of ['left_out_heading','left_out_hint','leave_out','reason','reason_needed','left_out_some','left_out_none',
  'left_out_item','left_out_item_no_line','left_out_marker'])assert.ok(k in M.STRINGS.ko&&M.STRINGS.ko[k],k);
 assert.deepEqual(M.missingKeys('ko'),[]);
});

test('the CSV rows the page lists, and the spec it sends with the points left out',()=>{
 assert.deepEqual(M.csvNames('\ufeffname,value,unit\nT0,1,K\n\n"T,1",2,K\n'),[{name:'T0',line:2},{name:'T,1',line:4}]);
 const spec=M.specOf({parameters:[],leftOut:[{row:'T1',reason:'outlier'}]});
 assert.deepEqual(spec.left_out,[{row:'T1',reason:'outlier'}]);
 assert.equal('left_out' in M.specOf({parameters:[]}),false);
});
