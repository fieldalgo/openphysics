// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A model whose enclosure has no Young's modulus (air around the parts, version 16 section 6.1) covers the parts'
// faces, so a structural study finds no exposed face to hold them. Walking the customer's path on NIST CTC-01 with a
// 5 mm box of dry air, the structural run was refused "no support … on an exposed face"; the studies panel now says so
// before a structural study is made or run.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S;
test.before(async()=>{S=await import(base+'workspace-cad-studies.mjs');});
const doc=(enc={},airMat={id:'mat8',name:'dry_air',thermal_conductivity:0.0262})=>({version:16,
 commands:[{op:'import',id:'import2',body:'body3'},{op:'enclosure',id:'enclosure5',body:'body6',shape:'box',around:'all',margin:5,...enc}],
 materials:[{id:'mat7',name:'aluminum',thermal_conductivity:237,young_modulus:7.1e10,poisson_ratio:0.345},airMat],
 bodies:[{body:'body3',material:'mat7'},{body:'body6',material:'mat8'}]});

test('an air enclosure that leaves out the parts keeps a structural study from running, and says what to do',()=>{
 assert.deepEqual(S.airCoversStructure(doc()),{
  en:"body6 has no Young's modulus, so a structural study that solves it cannot run. Untick body6 under Bodies solved to solve the parts alone; the mesh and the heat stay the whole model's.",
  ko:'body6에는 영률이 없어 이 바디를 푸는 구조 스터디는 실행할 수 없습니다. 푸는 바디에서 body6의 체크를 풀면 부품만 풉니다. 메시와 열은 모델 전체의 것으로 남습니다.',bodies:['body6']});
 assert.ok(S.airCoversStructure({...doc(),bodies:[{body:'body3',material:'mat7'}]}),'an enclosure with no material yet');
});

test('no note without such an enclosure',()=>{
 assert.equal(S.airCoversStructure(doc({subtract:false})),null,'overlapping, the parts keep their faces');
 assert.equal(S.airCoversStructure(doc({},{id:'mat8',name:'steel',thermal_conductivity:50,young_modulus:2e11,poisson_ratio:0.3})),null,'an elastic enclosure is a part');
 assert.equal(S.airCoversStructure({...doc(),commands:[{op:'import',id:'import2',body:'body3'}]}),null);
 assert.equal(S.airCoversStructure(null),null);
});
