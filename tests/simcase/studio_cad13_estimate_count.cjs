// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The size estimate names the count its figures scale (cad_document_v16.md section 21.2: the estimate route's `counted`
// and `margin`), and, where a mesh exists at the run's settings, that mesh's own count; an older answer reads as before.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let R;
test.before(async()=>{R=await import(root+'workspace-cad-run.mjs');});
const answer={ok:true,tetrahedra:509870,nodes:178455,memory_mb:4765,memory_advice_mb:4765,time_s:146,limits:{tetrahedra:600000,memory_mb:8192,time_s:900}};

test('the estimate names the count before meshing and the factor',()=>{
 const t=R.estimateText({...answer,counted:274124,margin:1.86});
 assert.ok(t.en.endsWith('a run usually needs less. They are 1.86 times the count before meshing, about 274,124 tetrahedra (the safety factor).'),t.en);
 assert.ok(t.ko.endsWith('실제 실행은 대개 이보다 적게 듭니다. 메시 전에 센 사면체 약 274,124개에 안전 배수 1.86을 곱한 수치입니다.'),t.ko);
 // section 21.2: the time, and a first-order structure's memory, are for another multiple where the answer names it
 const heat=R.estimateText({...answer,counted:274124,margin:1.86,time_margin:1.2}),structure=R.estimateText({...answer,counted:274124,margin:1.86,time_margin:1.2,memory_margin:1.2});
 assert.ok(heat.en.endsWith('a run usually needs less. The tetrahedra, nodes and memory are 1.86 times the count before meshing, about 274,124 tetrahedra (the safety factor); the time is for 1.2 times it.'),heat.en);
 assert.ok(heat.ko.endsWith('메시 전에 센 사면체 약 274,124개에 안전 배수를 곱한 수치입니다: 사면체와 절점, 메모리에는 1.86, 시간에는 1.2.'),heat.ko);
 assert.ok(structure.en.endsWith('The tetrahedra and nodes are 1.86 times the count before meshing, about 274,124 tetrahedra (the safety factor); the time is for 1.2 times it, the memory for 1.2.'),structure.en);
 assert.ok(structure.ko.endsWith('메시 전에 센 사면체 약 274,124개에 안전 배수를 곱한 수치입니다: 사면체와 절점에는 1.86, 시간에는 1.2, 메모리에는 1.2.'),structure.ko);
 // an answer without the keys (an older server): as before
 assert.ok(R.estimateText(answer).en.endsWith('a run usually needs less.'));
});

test('a mesh at the run\'s settings: its own count beside the estimate',()=>{
 const m=R.meshCountText({tetrahedra:258831,nodes:62057});
 assert.equal(m.en,'This model\'s mesh at these settings has 258,831 tetrahedra and 62,057 nodes (Generate tetrahedra); a run meshes it the same way. The figures above, and what they refuse, are the estimate\'s.');
 assert.equal(m.ko,'이 설정에서 이 모델의 메시는 사면체 258,831개, 절점 62,057개입니다(사면체 메시 생성). 실행도 같은 방식으로 메시를 만듭니다. 위의 수치와 그에 따른 거부는 추정에서 나온 것입니다.');
 assert.equal(R.meshCountText(null),null);assert.equal(R.meshCountText({}),null);
});
