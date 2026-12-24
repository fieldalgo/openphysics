// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A largest stress in a nearly flat element (cad_document_v16.md section 22): the shown value stays, a warning beside
// it gives the largest value without nearly flat elements (never called the right one) and asks to halve the
// mesh size first; the colour note does not explain such a peak as spreading; the new summary lines have names in
// both languages. No number of the shape limit is written.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let S,K;
test.before(async()=>{S=await import(root+'workspace-cad-structure-results.mjs');K=await import(root+'workspace-cad-ko.mjs');});
const record=(flat,extra={})=>({result:'cad-structural-v2',values:{bodies:{body3:{max_von_mises_pa:11.93e6},body4:{max_von_mises_pa:2.5e6},...extra}},
 ...(flat?{flat_maxima:flat}:{})});

test('the warning: the largest value stays, the value without nearly flat elements beside it, and the check',()=>{
 const t=S.flatMaximaText(record({shape_limit:0.05,bodies:{body3:{shape:0.023,elements:12,max_von_mises_without_flat_pa:4.26e6}}}));
 assert.deepEqual(Object.keys(t.bodies),['body3']);
 assert.equal(t.en,'The largest von Mises stress of body3, 11.93 MPa, is in a nearly flat element and may not be reliable; other stresses in such elements, principal stresses included, may not be either. Without nearly flat elements its largest value is 4.26 MPa. To check a largest stress, give the faces at that place a smaller mesh size and solve again. A smaller overall size may leave the elements beside a thin wall as they are. At a sharp inner corner the stress keeps growing as the mesh gets finer and has no final value: give the corner its real radius.');
 assert.equal(t.ko,'body3의 최댓값 11.93 MPa이(가) 거의 납작한 요소에 있어 믿기 어렵습니다(그런 요소의 응력은 주응력도 믿기 어렵습니다). 납작한 요소를 빼면 4.26 MPa입니다. 최대 응력을 확인하려면 그 자리의 면에 더 작은 메시 크기를 주고 다시 푸세요. 전체 크기만 줄이면 얇은 벽 곁의 요소는 그대로일 수 있습니다. 날카로운 안쪽 모서리에서는 줄일수록 계속 커지며 정해진 값이 없습니다. 모서리에 실제 반지름을 넣으세요.');
 assert.doesNotMatch(t.en+t.ko,/right|correct|옳|0\.05|0\.023|5 %|1 %/);
});

test('a body whose elements are all nearly flat has no value without them',()=>{
 const t=S.flatMaximaText(record({shape_limit:0.05,bodies:{body3:{shape:0.01,elements:40}}}));
 assert.match(t.en,/All its elements are nearly flat, so there is no value without them\. To check a largest stress, give the faces at that place a smaller mesh size/);
 assert.match(t.ko,/모든 요소가 거의 납작해 그것을 뺀 값이 없습니다\. 최대 응력을 확인하려면 그 자리의 면에/);
 assert.ok(t.en.endsWith(S.FLAT_MAXIMA_ADVICE.en)&&t.ko.endsWith(S.FLAT_MAXIMA_ADVICE.ko));
 assert.equal(t.bodies.body3.without,null);
});

test('no key, no words; the colour note gives the warning instead of a spread peak for a noted body',()=>{
 assert.equal(S.flatMaximaText(record(null)),null);
 const plain=S.nodalAverageText(record(null),null,5e6);
 assert.match(plain.en,/spreads such a peak/);
 // the value without flat elements (4.26 MPa) is below the colours' top (5 MPa): the first sentence only
 const noted=S.nodalAverageText(record({shape_limit:0.05,bodies:{body3:{shape:0.023,elements:12,max_von_mises_without_flat_pa:4.26e6}}}),null,5e6);
 assert.equal(noted.en,"The table's largest value, 11.93 MPa, sits in a nearly flat element (see the note by the Bodies table).");
 assert.equal(noted.ko,'표의 최댓값 11.93 MPa은(는) 거의 납작한 요소에 있습니다(바디 표 옆의 알림).');
 // above the colours' top (CTC-03 rc: 1.369 GPa, 1.142 GPa without, colours to 847.2 MPa): both reasons
 const both=S.nodalAverageText({result:'cad-structural-v2',values:{bodies:{body3:{max_von_mises_pa:1.369e9}}},
  flat_maxima:{shape_limit:0.05,bodies:{body3:{shape:0.01,elements:5,max_von_mises_without_flat_pa:1.142e9}}}},null,847.2e6);
 assert.equal(both.en,"The table's largest value, 1.369 GPa, sits in a nearly flat element (see the note by the Bodies table). Without those it is 1.142 GPa, still one tetrahedron's mean; the colours average the tetrahedra around each surface node, so their top is lower (847.2 MPa).");
 assert.equal(both.ko,'표의 최댓값 1.369 GPa은(는) 거의 납작한 요소에 있습니다(바디 표 옆의 알림). 그것을 뺀 1.142 GPa도 사면체 하나의 평균이고, 색은 표면 절점마다 둘레 사면체를 평균하므로 색의 최댓값이 더 낮습니다(847.2 MPa).');
 // every element flat: the first sentence only
 assert.match(S.nodalAverageText(record({shape_limit:0.05,bodies:{body3:{shape:0.01,elements:40}}}),null,5e6).en,/\(see the note by the Bodies table\)\.$/);
 // a noted body that does not hold the shown peak leaves the spreading explained
 const other=S.nodalAverageText(record({shape_limit:0.05,bodies:{body4:{shape:0.02,elements:3,max_von_mises_without_flat_pa:2e6}}}),null,5e6);
 assert.match(other.en,/spreads such a peak/);
});

test('the summary lines have names in both languages; other names are shown as they are',()=>{
 assert.deepEqual(K.cadSummaryName('max_von_mises_without_flat_pa'),{en:'Largest von Mises without nearly flat elements',ko:'납작한 요소를 뺀 최대 폰 미제스'});
 assert.deepEqual(K.cadSummaryName('bodies/body3/max_von_mises_without_flat_pa'),{en:'body3: largest von Mises without nearly flat elements',ko:'body3: 납작한 요소를 뺀 최대 폰 미제스'});
 assert.equal(K.cadSummaryName('max_von_mises_pa'),null);
 assert.equal(K.cadSummaryName('bodies/body3/max_von_mises_pa'),null);
});
