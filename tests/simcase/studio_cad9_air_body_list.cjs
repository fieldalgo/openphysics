// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The air note points to a structural study's body list (version 16 section 18): leaving the air out there solves the
// parts alone. A listed study still solves the air when it names no bodies or names an air body.
const test=require('node:test'),assert=require('node:assert/strict');
let S;
test.before(async()=>{S=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-studies.mjs');});
const doc={version:16,commands:[{op:'import',id:'import2',body:'body3'},{op:'enclosure',id:'enclosure4',body:'body5',shape:'box',around:'all',margin:{x:[5,5],y:[5,5],z:[0,20]}}],
 materials:[{id:'mat6',name:'aluminum',young_modulus:7e10,poisson_ratio:0.33},{id:'mat7',name:'dry_air'}],
 bodies:[{body:'body3',material:'mat6'},{body:'body5',material:'mat7'}]};

test('the note names the air body and the body list, in English and Korean',()=>{
 assert.deepEqual(S.airCoversStructure(doc),{
  en:"body5 has no Young's modulus, so a structural study that solves it cannot run. Untick body5 under Bodies solved to solve the parts alone; the mesh and the heat stay the whole model's.",
  ko:'body5에는 영률이 없어 이 바디를 푸는 구조 스터디는 실행할 수 없습니다. 푸는 바디에서 body5의 체크를 풀면 부품만 풉니다. 메시와 열은 모델 전체의 것으로 남습니다.',
  bodies:['body5']});
});

test('a study solves the air unless it lists bodies without it',()=>{
 assert.equal(S.solvesAir({kind:'structural'},['body5']),true,'no list: every body');
 assert.equal(S.solvesAir({kind:'structural',bodies:['body3','body5']},['body5']),true);
 assert.equal(S.solvesAir({kind:'structural',bodies:['body3']},['body5']),false);
});
