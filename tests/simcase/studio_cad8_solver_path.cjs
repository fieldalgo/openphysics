// Version 16 section 15.5: a second-order record's `solver` in words.
const assert=require('node:assert/strict');
(async()=>{
 const {recordSolverText:t}=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-element-order.mjs');
 assert.deepEqual(t({solver:{preconditioner:null,iterations:0,factorized:true}}),{en:'Solved by factorization.',ko:'직접 분해로 풀었습니다.'});
 assert.deepEqual(t({solver:{preconditioner:'amg',iterations:436,factorized:false}}),
  {en:'Solved by iteration with the AMG preconditioner: 436 iterations.',ko:'반복(AMG 전처리)으로 풀었습니다: 436회.'});
 assert.equal(t({solver:{preconditioner:'diagonal',iterations:2500,factorized:false}}).en,'Solved by iteration with the diagonal preconditioner: 2,500 iterations.');
 assert.equal(t({solver:{preconditioner:'diagonal',iterations:3000,factorized:true}}).en,
  'Solved by factorization after 3,000 iterations with the diagonal preconditioner that were not accepted.');
 assert.deepEqual(t({solver:{preconditioner:'amg',iterations:75,factorized:false,refinement:'skipped'}}),
  {en:'Solved by iteration with the AMG preconditioner: 75 iterations. The second solve, which corrects and checks the first, was not run: the imbalance the first left was at most 1e-13 of the load. The result has one check fewer.',
   ko:'반복(AMG 전처리)으로 풀었습니다: 75회. 첫 풀이를 바로잡고 확인하는 둘째 풀이는 하지 않았습니다. 첫 풀이가 남긴 불균형이 하중의 1e-13 이하였습니다. 결과에는 확인이 하나 적습니다.'});
 assert.equal(t({}),null);
 assert.equal(t({solver:{preconditioner:null,iterations:0,factorized:false}}),null);
 console.log('ok studio_cad8_solver_path');
})().catch(e=>{console.error(e);process.exit(1);});
