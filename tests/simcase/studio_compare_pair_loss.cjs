// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Compare's loss cell of a degenerate pair in an open run averaged the members' raw dB/cm without
// their candidates' attenuation_status, so it disagreed with Results for each member:
//   both −0.5 dB/cm                       Results "not resolved"          Compare "mean < 0.01 dB/cm"
//   +5 and −5 dB/cm                       5.000 dB/cm and "not resolved"  Compare "mean < 0.01 dB/cm"
//   both numerically_unresolved, 0.05     "< 0.01 dB/cm"                  Compare "mean 0.05000 dB/cm"
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const LAMBDA=1.55e-6;
// Im n_eff of a loss in dB/cm, by the hand formula (40 pi / ln 10 Im n / lambda0 / 100), inverted
const imOf=db=>db*100*LAMBDA*Math.log(10)/(40*Math.PI);
function pairRun(members){
 const re=members.map((_,i)=>2.4-1e-9*i),im=members.map(m=>imOf(m.db));
 return {settings:{boundary:'PML'},input:{model:{wavelength:1550}},effective_index:re,effective_index_im:im,
  open_boundary:{candidates:members.map((m,i)=>({selected:true,effective_index:{re:re[i],im:im[i]},...(m.status?{attenuation_status:m.status}:{})}))}};
}

test('a pair\'s loss in Compare agrees with Results for each member',async()=>{
 const X=await import(STATIC+'workspace-match.mjs'),R=await import(STATIC+'workspace-open-run.mjs');
 const cases=[
  {members:[{db:-0.5},{db:-0.5}],results:['not resolved (|loss| < 0.50 dB/cm)','not resolved (|loss| < 0.50 dB/cm)'],compare:'not resolved (|loss| < 0.50 dB/cm)'},
  {members:[{db:5},{db:-5}],results:['5.000 dB/cm','not resolved (|loss| < 5.0 dB/cm)'],compare:'not resolved (|loss| < 5.0 dB/cm)'},
  {members:[{db:0.05,status:'numerically_unresolved'},{db:0.05,status:'numerically_unresolved'}],results:['< 0.01 dB/cm','< 0.01 dB/cm'],compare:'< 0.01 dB/cm'},
  {members:[{db:0.004},{db:-0.004}],results:['< 0.01 dB/cm','< 0.01 dB/cm'],compare:'< 0.01 dB/cm'},
 ];
 for(const c of cases){
  const run=pairRun(c.members);
  assert.deepEqual([X.unitLoss(run,[0]).text,X.unitLoss(run,[1]).text],c.results,JSON.stringify(c.members));
  assert.deepEqual(c.results,c.members.map((m,i)=>R.openLoss(run.effective_index_im[i],LAMBDA,m.status??null).text));
  const pair=X.unitLoss(run,[0,1]);
  assert.equal(pair.text,c.compare,JSON.stringify(c.members));assert.equal(pair.value,null);
 }
});

test('a resolved pair still shows its mean; a member below the floor counts as 0',async()=>{
 const X=await import(STATIC+'workspace-match.mjs');
 const both=X.unitLoss(pairRun([{db:4},{db:6}]),[0,1]);
 assert.equal(both.text,'mean 5.000 dB/cm');assert.ok(Math.abs(both.value-5)<1e-12);
 const one=X.unitLoss(pairRun([{db:4},{db:0.05,status:'numerically_unresolved'}]),[0,1]);
 assert.equal(one.text,'mean 2.000 dB/cm');assert.ok(one.title.endsWith(X.PAIR_FLOOR_NOTE));
});
