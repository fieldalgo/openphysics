// Version 16 section 15.5: an order 2 record's `solver.memory_stop` in words.
const assert=require('node:assert/strict');
(async()=>{
 const {recordMemoryStopText:t,recordSolverText:s}=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-element-order.mjs');
 const amg={solver:{preconditioner:'amg',iterations:512,factorized:false,memory_stop:{limit_mb:2048,peak_mb:2101.6,mechanism:'rss_watchdog'}}};
 assert.deepEqual(t(amg),{en:'The direct solve was stopped at the 2,048 MB memory limit (its resident peak 2,102 MB); the structure was solved again with the AMG iteration.',
  ko:'직접 분해 풀이가 메모리 한도 2,048 MB에서 멈춰(최대 상주 2,102 MB), 구조를 AMG 반복으로 다시 풀었습니다.'});
 // the solve path itself is still said as before
 assert.equal(s(amg).en,'Solved by iteration with the AMG preconditioner: 512 iterations.');
 // a peak the stopping mechanism did not measure, and a diagonal fallback (PyAMG not loaded)
 assert.equal(t({solver:{preconditioner:'diagonal',iterations:900,factorized:false,memory_stop:{limit_mb:1024,peak_mb:null,mechanism:null}}}).en,
  'The direct solve was stopped at the 1,024 MB memory limit; the structure was solved again with the diagonal iteration.');
 // nothing iterated on the second solve: no preconditioner to name
 assert.deepEqual(t({solver:{preconditioner:null,iterations:0,factorized:false,memory_stop:{limit_mb:512,peak_mb:600,mechanism:'rlimit_as'}}}),
  {en:'The direct solve was stopped at the 512 MB memory limit (its resident peak 600 MB); the structure was solved again without factoring.',
   ko:'직접 분해 풀이가 메모리 한도 512 MB에서 멈춰(최대 상주 600 MB), 구조를 분해 없이 다시 풀었습니다.'});
 assert.equal(t({solver:{preconditioner:'amg',iterations:5,factorized:false}}),null);
 assert.equal(t({solver:null}),null);
 assert.equal(t({}),null);
 console.log('ok studio_cad8_memory_stop_text');
})().catch(e=>{console.error(e);process.exit(1);});
