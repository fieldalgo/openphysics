// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The size button: the estimate at the run's size and twice it, in one request (POST /api/model3d/cad/estimate-sizes).
// It never suggests a size from the estimate's direction alone: when the larger size's tetrahedra are not under 90 %
// of the smaller's, the curved surfaces set the mesh and the page says so; a refused size stops the comparison.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let R,T;
test.before(async()=>{R=await import(base+'workspace-cad-run.mjs');T=await import(base+'workspace-cad-task.mjs');});
const ok=(h,t,s=10)=>({h_mm:h,answer:{ok:true,tetrahedra:t,time_s:s}});

test('a larger size with fewer tetrahedra is offered, with how many fewer',()=>{
 assert.deepEqual(R.sizesVerdict([ok(10,357381),ok(20,241480)]),{key:'fewer',h_mm:20,
  en:'At 20 mm the run would have about 241,480 tetrahedra, 32 % fewer than the 357,381 at 10 mm.',
  ko:'20 mm에서는 사면체가 약 241,480개로, 10 mm의 357,381개보다 32 % 적습니다.'});
});

test('within 90 %, or more, the curved surfaces set the mesh and no size is offered',()=>{
 const v=R.sizesVerdict([ok(2,59161),ok(4,126031)]);
 assert.equal(v.key,'curved');assert.equal(v.h_mm,undefined);
 assert.equal(v.en,'The curved surfaces set the mesh here; a larger size changes little (about 126,031 tetrahedra at 4 mm against 59,161 at 2 mm).');
 assert.equal(R.sizesVerdict([ok(2,1000),ok(4,901)]).key,'curved','901 is not under 90 % of 1000');
 assert.equal(R.sizesVerdict([ok(2,1000),ok(4,899)]).key,'fewer');
});

test('a refused size stops the comparison and is named',()=>{
 const refused={h_mm:5,refusal:{code:'CAD_MESH_UNSUPPORTED',params:{face:'body3/import2/face/398',reason:'surface'},path:null}};
 assert.deepEqual(R.sizesVerdict([refused,ok(10,357381)]),{key:'refused',en:'At 5 mm the run is refused, so the sizes are not compared.',ko:'5 mm에서는 실행이 거부되므로 크기를 비교하지 않습니다.'});
 assert.match(R.sizeLine(refused).en,/^5 mm: /);
 assert.equal(R.sizeLine(ok(10,357381,62.6)).en,'10 mm: about 357,381 tetrahedra and 63 s.');
});

test('one request carries both sizes, and its long wait shows in the bar with Stop',async()=>{
 const sent=[];
 const post=async(url,body)=>{sent.push([url,body]);return {ok:true,sizes:[{ok:true,h_mm:10,tetrahedra:357381,time_s:62.6},{ok:false,h_mm:20,code:'CAD_MESH_LIMIT',params:{reason:'elements'}}]};};
 const r=await R.estimateCadSizes({post,doc:{version:16},settings:{h_mm:10,curve_tolerance_mm:0.1},sizes:[10,20]});
 assert.deepEqual(sent,[['/api/model3d/cad/estimate-sizes',{doc:{version:16},curve_tolerance_mm:0.1,h_list:[10,20]}]]);
 assert.equal(r.sizes[1].refusal.code,'CAD_MESH_LIMIT');assert.equal(r.verdict.key,'refused');
 assert.equal(T.cadTaskKind('/api/model3d/cad/estimate-sizes'),'sizes');
 assert.deepEqual(T.cadTaskWords('sizes',{}),{en:'Estimating at two sizes',ko:'두 크기로 추정하는 중'});
 const whole=await R.estimateCadSizes({post:async()=>({ok:false,code:'CAD_BUSY'}),doc:{},settings:{h_mm:2},sizes:[2,4]});
 assert.equal(whole.refusal.code,'CAD_BUSY');
});
