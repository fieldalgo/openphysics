// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The air note says only what is true of every such model. A part standing on the bottom of its air box (margin 0
// at z low, version 16 section 6.1) keeps its bottom face free, and a fixed support there is accepted; the run is
// still refused, for the air body's missing Young's modulus (CAD_MATERIAL_PROPERTY), since a structural study solves
// every body. So the note is the same whatever the margins and whichever bodies the enclosure is around.
const test=require('node:test'),assert=require('node:assert/strict');
let S;
test.before(async()=>{S=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-studies.mjs');});
const doc=enc=>({version:16,
 commands:[{op:'import',id:'import2',body:'body3'},{op:'import',id:'import4',body:'body5'},
  {op:'enclosure',id:'enclosure6',body:'body7',shape:'box',around:'all',margin:5,...enc}],
 materials:[{id:'mat8',name:'aluminum',thermal_conductivity:237,young_modulus:7.1e10,poisson_ratio:0.345},
  {id:'mat9',name:'dry_air',thermal_conductivity:0.0262}],
 bodies:[{body:'body3',material:'mat8'},{body:'body5',material:'mat8'},{body:'body7',material:'mat9'}]});
const note={en:"body7 has no Young's modulus, so a structural study that solves it cannot run. Untick body7 under Bodies solved to solve the parts alone; the mesh and the heat stay the whole model's.",
 ko:'body7에는 영률이 없어 이 바디를 푸는 구조 스터디는 실행할 수 없습니다. 푸는 바디에서 body7의 체크를 풀면 부품만 풉니다. 메시와 열은 모델 전체의 것으로 남습니다.',bodies:['body7']};

test('a part standing on the bottom of its air box gets the same note: the air body is still solved',()=>{
 assert.deepEqual(S.airCoversStructure(doc({margin:{x:[5,5],y:[5,5],z:[0,20]}})),note);
 assert.deepEqual(S.airCoversStructure(doc({margin:0})),note,'margin 0 on every side');
});

test('an enclosure around only some of the bodies gets the same note',()=>{
 assert.deepEqual(S.airCoversStructure(doc({around:['body3']})),note);
});

test('the note never says the parts cannot be held: it names the missing Young\'s modulus',()=>{
 const n=S.airCoversStructure(doc({margin:{x:[5,5],y:[5,5],z:[0,20]}}));
 assert.ok(!/no face to hold/.test(n.en)&&!/붙잡을 면을 찾지/.test(n.ko));
 assert.match(n.en,/Untick body7 under Bodies solved/);
});
