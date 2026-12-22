// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 sections 5, 6 and 9: the refusals CAD_REPAIR, CAD_DEFEATURE, CAD_ENCLOSURE and CAD_CAVITY, and
// the ranges of a repair's gap, a defeature's sizes and an enclosure's margin, in English and Korean. The params are
// those of the contract; no worker was asked.
const test=require('node:test'),assert=require('node:assert/strict');
let K;
test.before(async()=>{K=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-ko.mjs');});

test('the refusals of the four new codes and the ranges are worded in English and Korean',()=>{
 const doc={commands:[{op:'repair',id:'repair5',body:'body3'},{op:'defeature',id:'defeature6',body:'body3'},{op:'enclosure',id:'enclosure7',body:'body8'},{op:'cavity',id:'cavity9',body:'body10'}]};
 const w=(code,params,path)=>K.cadRefusal({code,params,path},doc);
 assert.equal(w('CAD_REPAIR',{reason:'open',free_edges:8,largest_gap_mm:0.05,repairable_at_mm:0.05},'/commands/0').en,
  'Feature repair5 leaves the body open (8 free edges, the largest gap 0.05 mm). Sewing at a gap of about 0.05 mm may close it (an estimate). The last valid model is kept.');
 assert.match(w('CAD_REPAIR',{reason:'open',free_edges:4,largest_gap_mm:10,repairable_at_mm:null},'/commands/0').ko,/"빠진 면 덮기"를 켜세요/);
 assert.match(w('CAD_REPAIR',{reason:'unsupported',key:'sliver_mm',value:0.2,tolerance_mm:0.001},'/commands/0').en,/the sliver width 0\.2 mm is more than the body's tolerance of 0\.001 mm/);
 assert.match(w('CAD_REPAIR',{reason:'invalid',checks:['shell']},'/commands/0').en,/fails the kernel's validity check \(shell\)\. A gap sewn this wide leaves edges the check does not accept; try a smaller gap or Cover missing faces/);
 // section 5.2: every group the kernel cannot remove, and an incomplete search
 const failed=[{group:0,kind:'hole',size_mm:4,faces:['body3/hole4/side'],message:'x'},{group:2,kind:'chamfer',size_mm:1.414,faces:['?body3/9'],message:'y'}];
 assert.equal(w('CAD_DEFEATURE',{reason:'kernel',message:'x',failed,complete:true},'/commands/1').en,
  'Feature defeature6 is refused: the CAD kernel cannot remove 2 groups (hole 1, chamfer 3). Keep these groups and apply again, or use smaller sizes. The last valid model is kept.');
 assert.match(w('CAD_DEFEATURE',{reason:'kernel',message:'x',failed,complete:false},'/commands/1').en,/\(hole 1, chamfer 3\)\. The search stopped at its time limit, so more groups may fail\./);
 assert.match(w('CAD_DEFEATURE',{reason:'kernel',message:'x',failed},'/commands/1').ko,/CAD 커널이 묶음 2개\(구멍 1, 모따기 3\)를 지우지 못합니다\. 이 묶음을 남기고 다시 적용하거나/);
 assert.match(w('CAD_REPAIR',{reason:'invalid',checks:['volume'],volume_mm3:0},'/commands/0').en,/closes the body but it encloses no volume \(0 mm³\), so it is not a solid/);
 assert.match(w('CAD_REPAIR',{reason:'open',free_edges:4,largest_gap_mm:1,measured_on:'import'},'/commands/0').en,/\(4 free edges, the largest gap 1 mm; measured before the repair\)/);
 assert.match(w('CAD_REPAIR',{reason:'open',free_edges:4,largest_gap_mm:1,measured_on:'import'},'/commands/0').ko,/수리 전에 잰 값\)/);
 assert.match(w('CAD_REPAIR',{reason:'kernel',message:'x',faces:[],edges:[]},'/commands/0').en,/the CAD kernel cannot repair the body\./);
 assert.match(w('CAD_DEFEATURE',{reason:'too_many',count:612,limit:500},'/commands/1').en,/would remove 612 faces, more than the 500 one removal may take/);
 assert.match(w('CAD_DEFEATURE',{reason:'kernel',group:3,faces:['body3/hole4/side']},'/commands/1').ko,/묶음 4\(body3\/hole4\/side\)/);
 assert.match(w('CAD_DEFEATURE',{reason:'disconnected',pieces:2},'/commands/1').en,/in 2 pieces/);
 assert.match(w('CAD_DEFEATURE',{reason:'invalid'},'/commands/1').en,/fails the validity check/);
 assert.match(w('CAD_ENCLOSURE',{reason:'empty'},'/commands/2').en,/^Feature enclosure7 has no body to be built around: choose an earlier body, or put the enclosure after one\./);
 assert.match(w('CAD_ENCLOSURE',{reason:'kernel',message:'x',bodies:['body3']},'/commands/2').ko,/body3 둘레에/);
 assert.match(w('CAD_CAVITY',{reason:'none',from:'body3'},'/commands/3').en,/body3 has no inner void/);
 assert.equal(w('CAD_CAVITY',{reason:'void',void:2,count:1},'/commands/3').ko,'형상 cavity9을(를) 만들 수 없습니다: 빈 공간 3번이 없습니다. 바디의 빈 공간은 1개입니다. 마지막으로 유효한 모델을 유지합니다.');
 assert.match(w('CAD_RANGE',{},'/commands/0/gap_mm').en,/^The sewing gap of repair5 must be more than 0 and at most 1 mm\./);
 assert.match(w('CAD_RANGE',{value_mm:2e6},'/commands/2/margin/x/0').en,/margin of enclosure7 must be from 0 to 1,000,000 mm \(it is 2000000 mm\)/);
 assert.match(w('CAD_RANGE',{},'/commands/1/fillets_mm').ko,/가장 큰 필렛 반지름은 0보다 크고/);
});
