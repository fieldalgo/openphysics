// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v16.md section 16: a run's `amounts` worded beside its results only where the meshed amount
// differs from the asked one by more than 1 % (`differs`); a heat flux, a convection's area, a pressure's force and a
// body's heat source each have their sentence; partly covered faces (asked null) and amounts within 1 % say nothing.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let A;
test.before(async()=>{A=await import(root+'workspace-cad-amounts.mjs');});
const doc={conditions:[{id:'bc5',kind:'heat_flux'},{id:'bc6',kind:'convection'},{id:'bc7',kind:'pressure'},{id:'bc8',kind:'heat_flux'},{id:'bc9',kind:'heat_flux'}]};
const amounts={conditions:{
 bc5:{quantity:'heat_w',asked:10,applied:9.749,differs:true},
 bc6:{quantity:'area_mm2',asked:314.159,applied:306.15,differs:true},
 bc7:{quantity:'force_n',asked:100,applied:97.4,differs:true,faces:['body3/extrude2/sketch1/end']},
 bc8:{quantity:'heat_w',asked:5,applied:4.99,differs:false},
 bc9:{quantity:'heat_w',asked:null,applied:2.1,differs:null,reason:'partly_covered'}},
 bodies:{body3:{quantity:'heat_w',asked:1.5708,applied:1.53,differs:true},body4:{quantity:'heat_w',asked:2,applied:2,differs:false}}};

test('a line per amount that differs, in both languages; the others are left out',()=>{
 const lines=A.amountLines(amounts,doc);
 assert.deepEqual(lines.map(l=>[l.kind,l.id]),[['condition','bc5'],['condition','bc6'],['condition','bc7'],['body','body3']]);
 assert.equal(lines[0].en,'bc5 (heat flux): 9.749 W of the 10.0 W asked went in: round faces are meshed as polygons. The difference is −2.5 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.equal(lines[0].ko,'bc5(열유속): 10.0 W 중 9.749 W가 들어감: 둥근 면이 다각형으로 메시됨. 차이는 −2.5 %이며, 메시의 곡선 허용 오차를 줄이면 줄어듭니다.');
 assert.equal(lines[1].en,'bc6 (convection): its faces are meshed with 306.2 mm² of the 314.2 mm² they have: round faces are meshed as polygons, so it moves that much less heat. The difference is −2.5 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.equal(lines[2].en,'bc7 (pressure): 97.4 N of the 100 N asked pushes on the mesh: round faces are meshed as polygons. The difference is −2.6 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.deepEqual(lines[2].faces,['body3/extrude2/sketch1/end']);
 assert.equal(lines[3].en,'body3 (heat source): 1.53 W of the 1.571 W asked is generated: round faces are meshed as polygons, so the meshed volume is smaller. The difference is −2.6 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.match(lines[3].ko,/^body3\(열원\): 1\.571 W 중 1\.53 W가 발생함/);
});

test('nothing to say: no amounts, none differing, or a run that answered none',()=>{
 assert.deepEqual(A.amountLines(null,doc),[]);
 assert.deepEqual(A.amountLines({conditions:{bc8:amounts.conditions.bc8}},doc),[]);
 const r={};assert.equal(A.amountsOf(r),undefined);A.keepAmounts(r,null);assert.equal(A.amountsOf(r),null);
 A.keepAmounts(r,amounts);assert.equal(A.amountsOf(r),amounts);
});

test('more than asked: a hole meshed inside its circle leaves a larger face or body, and the line says so',()=>{
 // a ring whose hole is meshed as a polygon inside the circle: its face gains area
 const more={conditions:{
  bc5:{quantity:'heat_w',asked:10,applied:11.4,differs:true},
  bc6:{quantity:'area_mm2',asked:250,applied:285,differs:true},
  bc7:{quantity:'force_n',asked:100,applied:102.5,differs:true}},
  bodies:{body3:{quantity:'heat_w',asked:2,applied:2.05,differs:true}}};
 const lines=Object.fromEntries(A.amountLines(more,doc).map(l=>[l.id,l]));
 assert.equal(lines.bc5.en,'bc5 (heat flux): 11.4 W went in, more than the 10.0 W asked: a hole\'s round edge is meshed as a polygon inside the circle, so the face around it is larger. The difference is +14.0 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.equal(lines.bc5.ko,'bc5(열유속): 10.0 W보다 많은 11.4 W가 들어감: 구멍의 둥근 변이 원 안쪽의 다각형으로 메시되어 그 둘레의 면이 넓어짐. 차이는 +14.0 %이며, 메시의 곡선 허용 오차를 줄이면 줄어듭니다.');
 assert.equal(lines.bc6.en,'bc6 (convection): its faces are meshed with 285 mm², more than the 250 mm² they have: a hole\'s round edge is meshed as a polygon inside the circle, so the face around it is larger, so it moves that much more heat. The difference is +14.0 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.match(lines.bc6.ko,/^bc6\(대류\): 면의 250 mm²보다 많은 285 mm²가 메시됨: .* 그만큼 열을 더 옮깁니다\. 차이는 \+14\.0 %이며, 메시의 곡선 허용 오차를 줄이면 줄어듭니다\.$/);
 assert.equal(lines.bc7.en,'bc7 (pressure): 102.5 N pushes on the mesh, more than the 100 N asked: a hole\'s round edge is meshed as a polygon inside the circle, so the face around it is larger. The difference is +2.5 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.equal(lines.body3.en,'body3 (heat source): 2.05 W is generated, more than the 2.00 W asked: its holes are meshed as polygons inside their circles, so the meshed volume is larger. The difference is +2.5 %; a smaller curve tolerance for the mesh makes it smaller.');
 assert.match(lines.body3.ko,/^body3\(열원\): 2\.00 W보다 많은 2\.05 W가 발생함: /);
 // no line says "of the" or "only" when more went in (the closing remedy says a smaller tolerance makes it smaller)
 for(const l of Object.values(lines))assert.doesNotMatch(l.en.replace(/ The difference is .*$/,''),/ of the |less|smaller/,l.id);
});

test('every line ends with the signed difference in per cent and that a smaller curve tolerance makes it smaller',()=>{
 const both={conditions:{bc5:{quantity:'heat_w',asked:10,applied:9.749,differs:true},bc6:{quantity:'area_mm2',asked:250,applied:285,differs:true}},
  bodies:{body3:{quantity:'heat_w',asked:2,applied:2.05,differs:true}}};
 const lines=Object.fromEntries(A.amountLines(both,doc).map(l=>[l.id,l]));
 assert.match(lines.bc5.en,/: round faces are meshed as polygons\. The difference is −2\.5 %; a smaller curve tolerance for the mesh makes it smaller\.$/);
 assert.match(lines.bc5.ko,/ 차이는 −2\.5 %이며, 메시의 곡선 허용 오차를 줄이면 줄어듭니다\.$/);
 assert.match(lines.bc6.en,/ The difference is \+14\.0 %; a smaller curve tolerance for the mesh makes it smaller\.$/);
 assert.match(lines.body3.en,/ The difference is \+2\.5 %; a smaller curve tolerance for the mesh makes it smaller\.$/);
});
