// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Words for three replies of version 16: a repair whose apex step closed the body (section 5.1, method "apex", with
// apex_rows and largest_apex_move_mm), a closed solid handed over for its cones' apexes (section 4.4, the pole and
// generating-curve tests), and a mesh refusal whose cause is "off_surface" (section 10, distance_mm and edge_faces).
// The numbers are those the contract measured on NIST STC-07 (AP242 e3).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let P,I,K;
test.before(async()=>{P=await import(base+'workspace-cad-prep.mjs');I=await import(base+'workspace-cad-import.mjs');K=await import(base+'workspace-cad-ko.mjs');});

test('a repair closed by the apex step says which rows it set and how far a point moved',()=>{
 const lines=P.repairReport({id:'repair4',nothing:false,method:'apex',tolerance_excused:false,largest_tolerance_mm:null,
  repaired:{apex_rows:16,largest_apex_move_mm:5.778334996173659e-6,healed:false,largest_gap_mm:null,rebuilt:0,sewn:0,moved_vertices:0,grown_vertices:0,grown_edges:0,patched:0,planar_patches:0,collapsed_edges:0,removed_slivers:0}});
 assert.deepEqual(lines,[{en:'Cone apexes closed: 16 rows of the control net set exactly onto their apex, a point moved at most 0.000005778 mm. Faces, edges and tolerances stay as they were.',
  ko:'원뿔 꼭짓점을 맞췄습니다: 조정망의 행 16개를 꼭짓점에 정확히 옮겼고, 점이 움직인 거리는 최대 0.000005778 mm입니다. 면, 모서리, 공차는 그대로입니다.'}]);
 assert.notEqual(lines[0].en,'The repair ran; the worker reported no change.');
});

test('a hand-over for the cones\' apexes is told apart from one for gaps',()=>{
 const apex=['SmSurface::Test #5 Bad Surf Pole Approximation: Surface is close to singular at boundary - should be tightened to exactly singular',
  'SmSurfOfRevolution::Test #10 Dist U: Bad GenCurve eval does not map to Surface eval within dScaledZero'];
 assert.equal(I.apexHandOver(apex),true);
 assert.equal(I.apexHandOver([apex[0]]),true,'either test alone');
 assert.equal(I.apexHandOver(['SmBrep::Test #0 Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol']),false);
 assert.equal(I.apexHandOver([...apex,'SmBrep::Test #1 Bad Gap: Vertex/Face gap across Edgeuse start larger than tol']),false,'a gap among them is a gap repair');
 assert.equal(I.apexHandOver([]),false);
 assert.equal(I.apexHandOver(null),false);
});
