// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Version 16 section 17 in Studio: a curved run's mesh.straight_faces and mesh.moved read strictly and said in words,
// and the CAD_ELEMENT_SHAPE refusal. The lists below are the server's own, from test_studio_cad_curved.py's coarse_hole()
// (its hole wall folds and goes straight, with two rims) and quarter() (a tube whose faces all curve).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const SERVER={"straight_faces": [{"face": "body3/extrude2/sketch1/end", "kept": "partly", "reason": "rim", "triangles": 5}, {"face": "body3/extrude2/sketch1/start", "kept": "partly", "reason": "rim", "triangles": 5}, {"face": "body3/hole11/sketch10/wall/p10", "kept": "straight", "reason": "fold", "triangles": 20}], "moved_wall": {"rings": 0, "vertices": 0, "edge_nodes": 0, "least_jacobian": 0.9999999999999635}, "moved_tube": {"rings": 0, "vertices": 0, "edge_nodes": 0, "least_jacobian": 0.684332431897868}, "refusal": {"code": "CAD_ELEMENT_SHAPE", "params": {"faces": [{"face": "body3/hole11/sketch10/wall/p10", "kept": "straight", "reason": "fold", "triangles": 20}], "curve_tolerance_mm": 0.191}}};
let R,E,K;
test.before(async()=>{R=await import(base+'workspace-cad-heat-record.mjs');E=await import(base+'workspace-cad-element-order.mjs');K=await import(base+'workspace-cad-ko.mjs');});

test('the server\'s straight_faces read; malformed ones do not',()=>{
 assert.equal(R.isStraightFaces(SERVER.straight_faces),true);
 assert.equal(R.isStraightFaces([]),true);
 const one=SERVER.straight_faces[2];
 for(const bad of [null,[{...one,kept:'bent'}],[{...one,reason:'other'}],[{...one,triangles:0}],[{...one,extra:1}],[one,one],
  [{...one,kept:'straight',reason:'rim'}],[{...one,kept:'straight',reason:'eased'}]])assert.equal(R.isStraightFaces(bad),false,JSON.stringify(bad));
});

test('a curved run in words: where its edges follow the faces, and the faces left straight',()=>{
 const wall={mesh:{moved:SERVER.moved_wall,straight_faces:SERVER.straight_faces}},tube={mesh:{moved:SERVER.moved_tube,straight_faces:[]}};
 assert.equal(E.recordShapeText(tube).en,'Its edges follow the round faces (curved ten-node tetrahedra). No inner node had to move. The least Jacobian is 0.684 of the straight element\'s.');
 assert.match(E.recordShapeText(wall).en,/^Its edges follow the round faces \(curved ten-node tetrahedra\), except on the faces listed below\./);
 assert.match(E.recordShapeText({mesh:{moved:{rings:2,vertices:14,edge_nodes:40,least_jacobian:0.21},straight_faces:[]}}).en,
  /To keep every element valid, 14 inner vertices and 40 inner edge nodes moved, in 2 layers of elements\./);
 assert.equal(E.recordShapeText({mesh:{element_order:2}}),null);
 assert.equal(E.straightFacesWarning(tube),null);
 assert.equal(E.straightFacesWarning(wall).en,'3 faces were solved with straight edges, where the elements could not follow the round surface. Near them the result is that of straight elements, not of curved ones.');
 assert.deepEqual(SERVER.straight_faces.map(e=>E.straightFaceText(e).en),[
  'body3/extrude2/sketch1/end: 5 of its triangles, beside a face left straight',
  'body3/extrude2/sketch1/start: 5 of its triangles, beside a face left straight',
  'body3/hole11/sketch10/wall/p10: the whole face, an element would fold']);
 assert.match(E.straightFaceText(SERVER.straight_faces[2]).ko,/면 전체, 요소가 접힘$/);
});

test('the refusal of a loaded face that would fold names it and the curve tolerance to try',()=>{
 const t=K.cadRefusal(SERVER.refusal,null);
 assert.match(t.en,/^A face with a condition cannot follow the CAD's round surface at this mesh \(body3\/hole11\/sketch10\/wall\/p10\)/);
 assert.match(t.en,new RegExp('curve tolerance of '+SERVER.refusal.params.curve_tolerance_mm+' mm'));
 assert.match(K.cadRefusal({code:'CAD_ELEMENT_SHAPE',params:{faces:[{face:'f',kept:'straight',reason:'no_point',triangles:1}]}},null).en,/Use straight edges for this study\.$/);
});
