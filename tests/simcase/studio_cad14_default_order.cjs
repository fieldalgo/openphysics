// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The element order a new structural study starts with (cad_document_v16.md section 29): born at second order on a part
// of version 16 only; the first estimate chooses once, by the table of section 29.2; the words name which of the five
// reasons set first order, with the figures, and no measured share; the Undo label; a kind change before the choice.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let O,T;
test.before(async()=>{O=await import(root+'workspace-cad-default-order.mjs');T=await import(root+'workspace-cad-task.mjs');});
const fits={answer:{ok:true,memory_mb:300,time_s:20},words:{en:'e',ko:'k'}};
const limit=(reason,estimate,lim)=>({refusal:{code:'CAD_MESH_LIMIT',params:{reason,estimate,limit:lim}},words:{en:'r',ko:'r'}});

test('born at second order only for a structural study on a part of version 16',()=>{
 const part={version:16},asm={version:16,kind:'assembly'},v15={version:15};
 assert.deepEqual(O.bornOrder(part,'structural'),{element_order:2});
 for(const [d,k] of [[part,'thermo_structural'],[part,'steady_heat'],[asm,'structural'],[v15,'structural']])assert.deepEqual(O.bornOrder(d,k),{},`${k} ${JSON.stringify(d)}`);
});

test('the choice of the first estimate, row by row of section 29.2',()=>{
 assert.deepEqual(O.orderChoice(fits),{order:2},'order 2 fits: stays 2');
 const over={...fits,warning:{key:'time_over_limit',params:{time_s:1200,limit_s:900}}};
 assert.deepEqual(O.orderChoice({...over,first:fits}),{order:1,reason:{key:'time',params:{time_s:1200,limit_s:900}}});
 assert.deepEqual(O.orderChoice({...limit('unknowns',2.1e6,1.5e6),first:fits}).reason.key,'unknowns');
 assert.deepEqual(O.orderChoice({...limit('memory',9000,8192),first:fits}).reason.key,'memory');
 assert.deepEqual(O.orderChoice({...limit('elements',700000,600000),first:fits}).reason.key,'elements');
 const study={refusal:{code:'CAD_ELEMENT_ORDER',params:{}},words:{en:'Study study9 cannot be solved at second order: its Young\'s modulus is a table.',ko:'…'},first:fits};
 assert.equal(O.orderChoice(study).reason.key,'study');
 // both refused: nothing chosen; another refusal: nothing chosen, order 1 not asked
 assert.equal(O.orderChoice({...limit('unknowns',2.1e6,1.5e6),first:limit('elements',1e6,6e5)}),null);
 assert.equal(O.orderChoice({refusal:{code:'CAD_STRUCTURE_SUPPORT',params:{}},words:{en:'x',ko:'x'}}),null);
 assert.equal(O.orderChoice({refusal:{code:'CAD_CANCELLED',params:{}},words:{en:'x',ko:'x'}}),null,'a stopped estimate chooses nothing');
 assert.equal(O.orderChoice(null),null);
});

test('the words name the reason with its figures, say first order is too stiff, and quote no measured share',()=>{
 const t=O.firstOrderReasonText({key:'unknowns',params:{estimate:2100000,limit:1500000}});
 assert.equal(t.en,'Set to first order: second-order elements would need about 2,100,000 unknowns, more than the 1,500,000 the solver takes. First-order results can be much too stiff in bending, and their stresses too low.');
 assert.equal(t.ko,'1차로 정했습니다: 2차 요소로는 미지수가 약 2,100,000개로 풀이기가 받는 1,500,000개를 넘습니다. 1차 결과는 굽힘에서 크게 뻣뻣할 수 있고, 응력이 낮게 나올 수 있습니다.');
 assert.match(O.firstOrderReasonText({key:'time',params:{time_s:1200,limit_s:900}}).en,/would take about 1,200 s, over the 900 s at which a run is stopped/);
 assert.match(O.firstOrderReasonText({key:'memory',params:{estimate:9000,limit:8192}}).en,/about 9,000 MB, more than the 8,192 MB limit/);
 assert.match(O.firstOrderReasonText({key:'elements',params:{estimate:700000,limit:600000}}).en,/about 700,000 tetrahedra, more than the 600,000 it may have/);
 assert.match(O.firstOrderReasonText({key:'study',params:{},words:{en:'Its Young\'s modulus is a table.',ko:'영률이 표입니다.'}}).en,/this study cannot be solved at second order \(Its Young's modulus is a table\)\./);
 for(const key of ['elements','unknowns','memory','time','study'])assert.doesNotMatch(O.firstOrderReasonText({key,params:{}}).en,/%/);
 assert.match(O.PENDING_ORDER_TEXT.en,/^Second order, if it fits/);
});

test('the Undo label names the study and the reason; a kind change before the choice starts it anew',()=>{
 const l=O.firstOrderLabel({name:'Plate'},{key:'unknowns'});
 assert.equal(l.en,"Study Plate at first order (second order over the unknowns' limit)");
 assert.equal(l.ko,'스터디 Plate을(를) 1차로 (2차가 미지수 한도를 넘음)');
 assert.deepEqual(O.kindChangeOrder({version:16},'thermo_structural',true),{element_order:1});
 assert.deepEqual(O.kindChangeOrder({version:16},'structural',true),{element_order:2});
 assert.equal(O.kindChangeOrder({version:16},'steady_heat',true),null);
 assert.equal(O.kindChangeOrder({version:16},'thermo_structural',false),null,'after the choice the order is kept');
});

test('the estimate waits on the worker with its own words and Stop, as a count does',()=>{
 assert.equal(T.cadTaskKind('/api/model3d/cad/estimate'),'estimate');
 assert.deepEqual(T.cadTaskWords('estimate',{}),{en:'Estimating the run',ko:'실행을 추정하는 중'});
 assert.equal(T.cadTaskLimit('estimate',0),T.cadTaskLimit('count',0));
});
