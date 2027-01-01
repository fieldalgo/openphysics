// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD_HEAT reason worker_failed (cad_memory.worker_refusal): a solve child that ended without answering, in English as
// the server writes it and in Korean.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

test('a study worker that did not finish says the error in both languages, a mismatched galerkin as such',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=params=>W.cadRefusal({code:'CAD_HEAT',params,path:''},null);
 let r=R({reason:'worker_failed',error:"KeyError: 'values'"});
 assert.equal(r.en,"The study worker did not finish: KeyError: 'values'.");
 assert.equal(r.ko,"스터디 작업이 끝나지 않았습니다: KeyError: 'values'.");
 r=R({reason:'worker_failed',error:'ImportError: cannot import name x from galerkin',galerkin:{installed:'0.0.2',required:'galerkin==0.0.2'}});
 assert.equal(r.en,'The study worker did not finish: the installed galerkin 0.0.2 is an older build than this simcase needs; reinstall them together (ImportError: cannot import name x from galerkin).');
 assert.match(r.ko,/^스터디 작업이 끝나지 않았습니다: 설치된 galerkin 0\.0\.2은\(는\) .*오래된 빌드입니다\. 둘을 함께 다시 설치하세요/);
 r=R({reason:'worker_failed',error:'ImportError: galerkin',galerkin:{installed:'0.0.1',required:'galerkin==0.0.2'}});
 assert.equal(r.en,'The study worker did not finish: the installed galerkin 0.0.1 does not match this simcase, which needs galerkin==0.0.2; reinstall them together (ImportError: galerkin).');
 assert.match(r.ko,/설치된 galerkin 0\.0\.1이\(가\) 이 simcase에 맞지 않습니다\(galerkin==0\.0\.2 필요\)/);
});
