// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The words of a first-order structural record's stiff_cells (cad_document_v16.md section 20): of "deflection" the
// result bends too little and the part really bends about 1 / ratio times as far; of "energy" nothing of a deflection;
// both name the bodies and advise second order or a finer mesh; no key, no words.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let S;
test.before(async()=>{S=await import(root+'workspace-cad-structure-results.mjs');});

test('of deflection: bends too little, about 1 / ratio times as far, the bodies and the advice',()=>{
 const t=S.stiffCellsText({stiff_cells:{bodies:['body1'],ratio:0.27,of:'deflection',poisson_ratio:0.3}});
 assert.equal(t.key,'deflection');assert.deepEqual(t.bodies,['body1']);
 assert.equal(t.en,'First-order elements are too stiff on this mesh, so this result bends too little: body1 really bends about 3.7 times as far (an estimate, from the jumps of the stress between elements). Its bending stresses are usually too low as well. Solve the study with second-order elements, or with a finer mesh.');
 assert.equal(t.ko,'이 메시에서는 1차 요소가 너무 뻣뻣해 이 결과는 덜 휩니다. body1은(는) 실제로 약 3.7배만큼 휩니다(요소 사이 응력의 끊김으로 낸 추정). 굽힘 응력도 대개 실제보다 낮게 나옵니다. 스터디를 2차 요소로, 또는 더 촘촘한 메시로 푸세요.');
 assert.match(S.stiffCellsText({stiff_cells:{bodies:['body1','body2','body5'],ratio:0.72,of:'deflection',poisson_ratio:0.33}}).en,
  /: body1, body2 and body5 really bend about 1\.4 times as far \(/);
 assert.match(S.stiffCellsText({stiff_cells:{bodies:['body1'],ratio:0,of:'deflection',poisson_ratio:0.3}}).en,/really bends much farther \(/,'a ratio of 0');
 assert.equal(S.stiffFactor(0.27),'3.7');assert.equal(S.stiffFactor(0.72),'1.4');assert.equal(S.stiffFactor(0.05),'20');
});

test('of energy: too stiff, stresses and displacements may be off, never a deflection',()=>{
 const t=S.stiffCellsText({stiff_cells:{bodies:['body3','body4'],ratio:0.725,of:'energy',poisson_ratio:0.3}});
 assert.equal(t.key,'energy');
 assert.equal(t.en,'First-order elements are too stiff on this mesh in body3 and body4, so the stresses and displacements of this result may be off (an estimate, from the jumps of the stress between elements). Solve the study with second-order elements, or with a finer mesh.');
 assert.doesNotMatch(t.en,/bend|deflect|times as far/);assert.doesNotMatch(t.ko,/휩니다|배만큼/);
 assert.match(t.ko,/^이 메시에서는 body3와 body4의 1차 요소가 너무 뻣뻣해, 이 결과의 응력과 변위가 틀릴 수 있습니다/);
});

test('no key, no words',()=>{
 assert.equal(S.stiffCellsText({}),null);
 assert.equal(S.stiffCellsText(null),null);
});
