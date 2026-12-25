// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A tolerance to try (cad_document_v16.md section 21.4): where curved surfaces set a count over a limit, the count route
// names a larger curve tolerance and counts there (suggested_curve_tolerance_mm and suggested_tolerance_estimate, and
// the structure's pair against structure_limit). The count's line says that count, whether it fits at the safety factor
// or only within the limit, and what the tolerance costs; the panel offers it as a button that types it into the curve
// tolerance field. Without the keys the line is as before.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');});
// NIST CTC-02 rc at 58.4 mm, as the contract's table gives it (size 58.4 mm, 983,717 counted, 0.38 mm named, 305,016 there)
const CTC02={ok:true,estimate:983717,limit:900000,structure_limit:600000,margin:1.86,h_mm:58.4,curve_tolerance_mm:0.1,
 tetrahedra:983717,volume_tetrahedra:40000,whole:true,suggested_curve_tolerance_mm:0.38,suggested_tolerance_estimate:305016};

test('a named tolerance that fits at the safety factor: its count, and that round edges get coarser',()=>{
 const r=K.cadMeshCount(CTC02);
 assert.equal(r.verdict,'refused');
 assert.equal(r.suggestTolerance,0.38);
 assert.equal(r.suggest,undefined);
 assert.match(r.en,/ A larger curve tolerance helps here: 0\.38 mm counts about 305,016 tetrahedra, within 900,000 even at the safety factor 1\.86\. Curved faces are then divided into chords up to 0\.38 mm off them, so round edges get coarser: a hole's or a fillet's radius is off by up to that, and a peak stress in a small fillet reads lower\./);
 assert.match(r.ko,/ 곡선 허용오차를 키우면 줄어듭니다: 0\.38 mm에서 사면체를 약 305,016개로 세며, 안전 배수 1\.86을 곱해도 900,000개 안입니다\. 그러면 곡면을 0\.38 mm까지 벗어나는 현으로 나누므로 둥근 모서리가 거칠어집니다/);
 // the doubled example is not said beside a named tolerance
 assert.doesNotMatch(r.en,/twice the present/);
 // within structure_limit at the margin too (305,016 × 1.86 < 600,000): said once for such a run, no second button
 assert.match(r.en,/ A curve tolerance of 0\.38 mm serves such a run too\.$/);
 assert.match(r.ko,/ 곡선 허용오차 0\.38 mm는 그런 실행에도 맞습니다\.$/);
 assert.equal(r.suggestStructureTolerance,undefined);
});

test('a named tolerance only within the limit: the mesh may still exceed it',()=>{
 const r=K.cadMeshCount({...CTC02,suggested_tolerance_estimate:700000});
 assert.match(r.en,/: 0\.38 mm counts about 700,000 tetrahedra, within 900,000, though with the safety factor 1\.86 the mesh may still exceed it\./);
 assert.match(r.ko,/0\.38 mm에서 사면체를 약 700,000개로 세어 900,000개 안이지만, 안전 배수 1\.86을 곱하면 메시가 넘을 수 있습니다\./);
});

test('the structure\'s own tolerance (CTC-04 rd at 46.8 mm: 0.18 mm, 344,093, may still exceed): words once, its own button',()=>{
 const r=K.cadMeshCount({ok:true,estimate:596921,limit:900000,structure_limit:600000,margin:1.86,h_mm:46.8,curve_tolerance_mm:0.1,
  tetrahedra:596921,volume_tetrahedra:40000,whole:true,suggested_curve_tolerance_mm:0.21,suggested_tolerance_estimate:450000,
  suggested_structure_curve_tolerance_mm:0.18,suggested_structure_tolerance_estimate:344093});
 assert.equal(r.verdict,'maybe');
 assert.equal(r.suggestTolerance,0.21);
 assert.equal(r.suggestStructureTolerance,0.18);
 assert.match(r.en,/ For one, a curve tolerance of 0\.18 mm counts about 344,093 tetrahedra, within 600,000, though with the safety factor 1\.86 the mesh may still exceed it\./);
 // the cost is said once, with the first tolerance
 assert.equal(r.en.match(/round edges get coarser/g).length,1);
 assert.equal(r.ko.match(/둥근 모서리가 거칠어집니다/g).length,1);
});

test('without the keys the line is as before, the doubled example included; a size named keeps its button and words',()=>{
 const {suggested_curve_tolerance_mm,suggested_tolerance_estimate,...plain}=CTC02;
 const r=K.cadMeshCount(plain);
 assert.match(r.en,/ A larger curve tolerance does help, for example 0\.2 mm, twice the present 0\.1 mm;/);
 assert.equal(r.suggestTolerance,undefined);
 const sized=K.cadMeshCount({...CTC02,suggested_h_mm:70,suggested_estimate:400000});
 assert.equal(sized.suggest,70);assert.equal(sized.suggestTolerance,undefined);
 assert.match(sized.en,/ Try 70 mm: counted about 400,000 tetrahedra there/);
});

test('toleranceTryText: nothing without the pair',()=>{
 for(const [t,e] of [[null,1],[0.2,null],[0,1],[0.2,0]])assert.equal(K.toleranceTryText(t,e,900000,1.86),null);
});
