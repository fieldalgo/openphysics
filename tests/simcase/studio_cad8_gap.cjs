// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Stage 8 (the server's prototype, cad_mesh.near_contact_gap): two bodies that face each other closely without
// touching are refused with CAD_MESH_UNSUPPORTED reason gap. Studio words it for every document version and
// keeps the two faces on the error, for the button that selects them. The size it suggests comes from the
// params and the mesh size the run used, not from a copy of the server's threshold.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K,M;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');M=await import(base+'workspace-cad-mesh.mjs');});
const params={reason:'gap',bodies:['body3','body8'],gap_mm:0.09999999999999787,limit_mm:0.2,area_mm2:599.6141975308739,faces:['body3/e5/s4/end','body8/e7/s6/end']};
const word=(en,ko)=>en;

test('the gap refusal names the bodies, gap, limit, faces and area, and the two fixes',()=>{
 const t=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params},{version:16},{during:'mesh',h_mm:2});
 assert.equal(t.en,'This model cannot be meshed: bodies body3 and body8 face each other 0.1 mm apart without touching (faces body3/e5/s4/end, body8/e7/s6/end, about 600 mm²), closer than the 0.2 mm this mesh size can resolve. Close the gap so that the faces touch, or use a target size below 1 mm so that the mesh resolves it. The model itself is valid; you can keep editing and saving it.');
 assert.equal(t.ko,'이 모델의 메시를 만들 수 없습니다: 바디 body3와(과) body8이(가) 닿지 않은 채 0.1 mm 떨어져 마주 봅니다(면 body3/e5/s4/end, body8/e7/s6/end, 약 600 mm²). 이 메시 크기가 나눌 수 있는 0.2 mm보다 가깝습니다. 면이 닿도록 틈을 없애거나, 메시가 틈을 나눌 수 있게 목표 요소 크기를 1 mm보다 작게 하세요. 모델 자체는 유효하므로 계속 편집하고 저장할 수 있습니다.');
});

test('without numbers or faces the refusal still says what to do',()=>{
 const t=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{reason:'gap',bodies:['inst4:body3','inst5:body3']}},{version:16});
 assert.match(t.en,/bodies inst4:body3 and inst5:body3 face each other closely without touching\. Close the gap so that the faces touch, or use a smaller target size so that the mesh resolves it\./);
 assert.match(t.ko,/가깝게 마주 봅니다\. 면이 닿도록 틈을 없애거나, 메시가 틈을 나눌 수 있게 목표 요소 크기를 더 작게 하세요\./);
});

test('a version 5 document gets the worded gap refusal and the error keeps the two faces',()=>{
 const reply={ok:false,code:'CAD_MESH_UNSUPPORTED',refused:'Bodies body3 and body8 face each other 0.1 mm apart',params};
 const e=M.refusalError(reply,{version:5},'Meshing failed.',word,2);
 assert.match(e.message,/^This model cannot be meshed: bodies body3 and body8/);
 assert.deepEqual(e.faces,params.faces);
 // other version 5 mesh refusals keep the reply's own sentence and carry no faces
 const other=M.refusalError({ok:false,code:'CAD_MESH_UNSUPPORTED',refused:'Server sentence',params:{reason:'curved'}},{version:5},'Meshing failed.',word);
 assert.equal(other.message,'Server sentence');assert.equal(other.faces,undefined);
});

test('the suggested size scales the mesh size used by gap_mm / limit_mm, with a body mesh_size in the document unit',()=>{
 const doc={version:16,unit:'cm',bodies:[{body:'body3',mesh_size:0.05},{body:'body8'}]};
 // the run used min(2 mm, 0.5 mm) = 0.5 mm; limit 0.05 mm, gap 0.04 mm: below 0.4 mm
 const t=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{...params,gap_mm:0.04,limit_mm:0.05}},doc,{h_mm:2});
 assert.match(t.en,/use a target size below 0\.4 mm so that the mesh resolves it/);
 assert.match(t.ko,/목표 요소 크기를 0\.4 mm보다 작게 하세요/);
 // another threshold on the server changes the suggestion with it (limit 0.4 mm at h 2 mm: below 0.5 mm)
 const u=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{...params,gap_mm:0.1,limit_mm:0.4}},{version:16},{h_mm:2});
 assert.match(u.en,/below 0\.5 mm/);
 // without the size the run used, no number is offered
 const v=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params},{version:16});
 assert.match(v.en,/or use a smaller target size so that the mesh resolves it/);
});

test('a face without a fixed reference is named by its body and is not offered for selection',()=>{
 const p={...params,faces:['body3/e5/s4/end','?body8/12']};
 const t=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:p},{version:16},{h_mm:2});
 assert.match(t.en,/\(faces body3\/e5\/s4\/end, a face without a name on body8, about 600 mm²\)/);
 assert.match(t.ko,/\(면 body3\/e5\/s4\/end, body8의 이름 없는 면, 약 600 mm²\)/);
 const e=M.refusalError({ok:false,code:'CAD_MESH_UNSUPPORTED',refused:'x',params:p},{version:16},'Meshing failed.',word,2);
 assert.deepEqual(e.faces,['body3/e5/s4/end']);
 const both=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{...p,faces:['?body3/1','?body8/2']}},{version:16},{h_mm:2});
 assert.match(both.en,/\(a face without a name on body3, a face without a name on body8, about 600 mm²\)/);
});
