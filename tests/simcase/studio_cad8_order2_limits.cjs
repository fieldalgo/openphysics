// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v16.md section 15.6, the server's order 2 limits: the estimate names a second-order study's unknowns
// against their limit; the unknowns' refusals before and after meshing, and the solve whose iteration was not
// accepted above the direct solver's bound, are worded in English and Korean.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let R,K;
test.before(async()=>{R=await import(root+'workspace-cad-run.mjs');K=await import(root+'workspace-cad-ko.mjs');});
const base={tetrahedra:16891,nodes:3834,memory_mb:900,time_s:34,limits:{tetrahedra:600000,memory_mb:6000,time_s:600}};

test('an order 2 estimate adds its unknowns and their limit; order 1 reads as before',()=>{
 const one=R.estimateText(base);
 assert.equal(one.en,'Up to about 16,891 tetrahedra, 3,834 nodes, 900 MB and 34 s (limits 600,000 tetrahedra, 6,000 MB, 600 s). These are upper figures, set so that a run is not refused late; a run usually needs less.');
 const two=R.estimateText({...base,element_order:2,quadratic_nodes:24725,unknowns:74175,limits:{...base.limits,unknowns:820000}});
 assert.equal(two.en,`${one.en} Second-order elements: about 74,175 unknowns, with about 24,725 edge nodes besides the vertices (limit 820,000).`);
 assert.equal(two.ko,`${one.ko} 2차 요소: 미지수 약 74,175개(꼭짓점 말고 모서리 절점 약 24,725개), 한도 820,000개.`);
 assert.equal(R.estimateText({...base,element_order:2}).en,one.en,'an order 2 answer without its counts adds nothing');
});

test('the unknowns\' refusals before and after meshing, and an unsolved order 2 solve',()=>{
 const say=(code,params)=>K.cadRefusal({code,params,path:null},null);
 const before=say('CAD_MESH_LIMIT',{reason:'unknowns',estimate:1234567,limit:820000,element_order:2});
 assert.equal(before.en,'Second-order elements would need about 1,234,567 unknowns, more than the 820,000 the solver takes. Use a larger mesh size or element order 1.');
 assert.equal(before.ko,'2차 요소로는 미지수가 약 1,234,567개로, 풀이기가 받는 820,000개를 넘습니다. 메시 크기를 키우거나 요소 차수를 1로 하세요.');
 const after=say('CAD_RESULT_LIMIT',{reason:'unknowns',values:900000,limit:820000,element_order:2});
 assert.equal(after.en,'The mesh is made, but second-order elements on it have 900,000 unknowns, more than the 820,000 the solver takes. Use a larger mesh size or element order 1.');
 assert.match(after.ko,/^메시는 만들었지만 그 위의 2차 요소는 미지수가 900,000개로, 풀이기가 받는 820,000개를 넘습니다\./);
 const unsolved=say('CAD_STRUCTURE',{reason:'unsolved',unknowns:79353,factored_limit:76000,element_order:2});
 assert.equal(unsolved.en,'The second-order structural solve did not converge: its 79,353 unknowns are more than the 76,000 solved directly, and the iterative solve was not accepted. Use a larger mesh size or element order 1.');
 assert.equal(unsolved.ko,'2차 구조 해석이 수렴하지 않았습니다. 미지수 79,353개가 직접 푸는 한도 76,000개를 넘고, 반복 풀이는 받아들여지지 않았습니다. 메시 크기를 키우거나 요소 차수를 1로 하세요.');
 // the server's fallback rule: the factorization's memory against the limit
 const over=say('CAD_STRUCTURE',{reason:'unsolved',unknowns:514227,factor_mb:23456.7,limit_mb:8192,element_order:2});
 assert.equal(over.en,'The second-order structural solve did not converge on its 514,227 unknowns: its iteration was not accepted, and factoring it would need about 23,457 MB, over the 8,192 MB limit. Use a larger mesh size or element order 1.');
 assert.equal(over.ko,'2차 구조 해석이 미지수 514,227개에서 수렴하지 않았습니다. 반복 풀이는 받아들여지지 않았고, 직접 풀려면 메모리가 약 23,457 MB 들어 한도 8,192 MB를 넘습니다. 메시 크기를 키우거나 요소 차수를 1로 하세요.');
 // without numbers, a short sentence; the other reasons are unchanged
 assert.equal(say('CAD_STRUCTURE',{reason:'unsolved'}).en,'The second-order structural solve did not converge. Use a larger mesh size or element order 1.');
 assert.match(say('CAD_MESH_LIMIT',{reason:'memory',estimate:7000,limit:6000}).en,/^Solving this model would need more memory/);
});
