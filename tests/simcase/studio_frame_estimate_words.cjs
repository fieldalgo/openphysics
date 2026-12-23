// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D frames page's estimate line (review): "solving takes under 1 s" (it read "takes about under 1 s"), "about N s"
// from a second on, and the Korean line in Korean (it put the English "under 1 s" in it).
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let F;
test.before(async()=>{F=await import(root+'workspace-frame.mjs');});

test('the estimate reads "under 1 s" or "about N s", in English and Korean', ()=>{
 F.setLanguage('en');
 assert.equal(F.words('estimate',{members:12,time:F.solveTimeText(0.04)}),'12 galerkin members; solving takes under 1 s (estimated from runs on one machine).');
 assert.equal(F.words('estimate',{members:12,time:F.solveTimeText(3.21)}),`12 galerkin members; solving takes about ${F.shown(3.21)} s (estimated from runs on one machine).`);
 F.setLanguage('ko');
 try{
  const line=F.words('estimate',{members:12,time:F.solveTimeText(0.04)});
  assert.equal(line,'나눈 조각 12개. 푸는 시간은 1초 미만입니다(한 기계에서 잰 실행으로 어림).');
  assert.doesNotMatch(line,/under|약 약|약 1초 미만/);
  assert.match(F.words('estimate',{members:12,time:F.solveTimeText(3.21)}),/푸는 시간은 약 .+초입니다/);
 }finally{F.setLanguage('en');}
});
