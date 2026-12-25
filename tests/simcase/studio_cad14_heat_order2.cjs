// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The steady heat run's element order on screen (cad_document_v16.md section 28): the run settings carry
// element_order 2 only at order 2; the panel's words say what order 2 does and does not do (section 28.6), recommend it
// where the model has air, and never promise that it removes temperatures below the ambient; the refusal of a second-
// order heat system that was not solved (section 28.3) in English and Korean.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let H,K;
test.before(async()=>{H=await import(root+'workspace-cad-heat-order.mjs');K=await import(root+'workspace-cad-ko.mjs');});

test('the run settings carry element_order 2 only at order 2',()=>{
 assert.deepEqual(H.withHeatOrder({h_mm:4},2),{h_mm:4,element_order:2});
 const s={h_mm:4,curve_tolerance_mm:0.1};
 assert.equal(H.withHeatOrder(s,1),s,'order 1 sends nothing new: the run is today\'s to the bit');
});

test('the words: order 2 near with air, little alone, no promise about temperatures below the ambient',()=>{
 const two=H.heatOrderText(2,false);
 assert.match(two.en,/much nearer where air or another poor conductor surrounds it; on a part alone it changes little/);
 assert.match(two.en,/does not keep every temperature within its bounds: on a coarse convection face some may still fall below the ambient, and a finer mesh on those faces is the remedy/);
 assert.match(two.ko,/주변 온도보다 낮은 값이 남을 수 있으며/);
 assert.deepEqual(H.heatOrderText(2,true),two,'the same at order 2 with or without air');
 const air=H.heatOrderText(1,true);
 assert.equal(air.en,'This model has air around a part: second order brings the part\'s temperature much nearer there.');
 assert.equal(H.heatOrderText(1,false),null,'nothing at order 1 without air');
 for(const t of [two,air]){assert.doesNotMatch(t.en,/remov|no longer|never below|exact|\d/,'no promise and no number');
  assert.doesNotMatch(t.ko,/사라|없앱|없어집|정확/);}
});

test('CAD_HEAT unsolved: the system, the preconditioner, the factorization against the memory limit, the advice',()=>{
 const say=p=>K.cadRefusal({code:'CAD_HEAT',params:{reason:'unsolved',element_order:2,...p}},null);
 const n2=say({unknowns:723685,factor_mb:9100.4,limit_mb:14000,preconditioner:'diagonal',factor_check:'n2'});
 assert.equal(n2.en,'The heat system of 723,685 second-order unknowns was not solved: its iteration (diagonal preconditioner) was not accepted, and factoring it would need about 9,100 MB, over the 14,000 MB memory limit. Use a larger mesh size or element order 1.');
 // the contract's Korean (section 28.3)
 assert.equal(n2.ko,'2차 미지수 723,685개의 열 방정식을 풀지 못했습니다. 반복 풀이(대각 전처리)는 받아들여지지 않았고, 직접 풀려면 메모리가 약 9,100 MB 들어 한도 14,000 MB를 넘습니다. 메시 크기를 키우거나 요소 차수를 1로 하세요.');
 assert.match(say({unknowns:10,factor_mb:9100,limit_mb:14000,preconditioner:'amg',factor_check:'referee_capped'}).en,/would need more than 9,100 MB, over the 14,000 MB memory limit/);
 // the preconditioner in the record line's words: AMG in both languages, another as the server writes it
 const amg=say({unknowns:10,factor_mb:9100,limit_mb:14000,preconditioner:'amg',factor_check:'n2'});
 assert.match(amg.en,/its iteration \(AMG preconditioner\) was not accepted/);
 assert.match(amg.ko,/반복 풀이\(AMG 전처리\)는 받아들여지지 않았고/);
 const other=say({unknowns:10,factor_mb:9100,limit_mb:14000,preconditioner:'ilu0',factor_check:'n2'});
 assert.match(other.en,/\(ilu0 preconditioner\)/);assert.match(other.ko,/\(ilu0 전처리\)/);
 assert.match(say({unknowns:10,factor_mb:9100,limit_mb:14000,preconditioner:'amg',factor_check:'referee_capped'}).ko,/직접 풀려면 메모리가 9,100 MB보다 더 들어 한도 14,000 MB를 넘습니다/);
 assert.match(say({unknowns:10,limit_mb:14000,preconditioner:'amg',factor_check:'referee_failed'}).ko,/반복 풀이\(AMG 전처리\)는 받아들여지지 않았고, 직접 풀이의 크기를 메모리 한도 14,000 MB 안에서 셀 수 없었습니다\. 메시 크기를 키우거나 요소 차수를 1로 하세요\.$/);
 assert.match(say({unknowns:10,limit_mb:14000,preconditioner:'amg',factor_check:'referee_failed'}).en,/and its factorization's size could not be counted within the 14,000 MB memory limit\. Use a larger mesh size or element order 1\.$/);
 // the balance refusal is as before
 assert.match(K.cadRefusal({code:'CAD_HEAT',params:{reason:'balance',error_rel:1e-6}},null).en,/^The solution failed its heat balance check/);
});

test('the estimate of a steady heat run at order 2 names its edge nodes; a study at order 2 keeps its unknowns',async()=>{
 const R=await import(root+'workspace-cad-run.mjs');
 const reply={ok:true,tetrahedra:1424,nodes:499,memory_mb:200,memory_advice_mb:200,time_s:3.2,counted:766,margin:1.86,time_margin:1.2,
  element_order:2,quadratic_nodes:2701,limits:{tetrahedra:900000,memory_mb:8192,time_s:900}};
 const t=R.estimateText(reply);
 assert.match(t.en,/ Second-order elements: about 2,701 edge nodes besides the vertices\.$/);
 assert.match(t.ko,/ 2차 요소: 꼭짓점 말고 모서리 절점 약 2,701개\.$/);
 const {element_order,quadratic_nodes,...first}=reply;
 assert.doesNotMatch(R.estimateText(first).en,/Second-order/);
 assert.match(R.estimateText({...reply,unknowns:8103,limits:{...reply.limits,unknowns:1500000}}).en,/Second-order elements: about 8,103 unknowns, with about 2,701 edge nodes besides the vertices \(limit 1,500,000\)\./);
});
