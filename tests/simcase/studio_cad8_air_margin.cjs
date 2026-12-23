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
const note={en:"body7 has no Young's modulus, and a structural study solves every body of the model, so it cannot run on this model. Faces the enclosure covers can carry no support or load either. Run the structural study on a model without the enclosure (for example a copy with it deleted).",
 ko:'body7에는 영률이 없고 구조 스터디는 모델의 모든 바디를 풀기 때문에, 이 모델에서는 실행할 수 없습니다. 둘러싼 영역이 덮은 면에는 지지나 하중도 둘 수 없습니다. 둘러싼 영역이 없는 모델(예: 그것을 지운 사본)에서 구조 스터디를 실행하세요.'};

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
 assert.match(n.en,/solves every body/);
});
