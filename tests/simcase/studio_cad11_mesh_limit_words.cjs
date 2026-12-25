// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The element-limit refusal's words (cad_document_v16.md section 21): a count that stopped is "at least"; where the
// surfaces set the count, a larger curve tolerance is named, with twice the present one as an example and its cost;
// where the size sets it, a larger size, without a number. Without the new keys the sentences are as before.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');});
const say=params=>K.cadRefusal({code:'CAD_MESH_LIMIT',params:{reason:'elements',limit:600000,...params},path:null},null);

test('the surfaces set the count: a larger curve tolerance, twice the present one as an example, and its cost',()=>{
 const t=say({estimate:630402,tetrahedra:630402,volume_tetrahedra:190000,whole:true,h_mm:7.5,curve_tolerance_mm:0.1});
 assert.equal(t.en,'The mesh would exceed the element limit (about 630,402 tetrahedra, limit 600,000). Small features (holes, fillets, thin walls) make the mesh fine: at the target size alone it would have about 190,000 tetrahedra, with them about 630,402, so a larger mesh size changes little. A larger curve tolerance does help, for example 0.2 mm, twice the present 0.1 mm; small fillets then get fewer pieces, so a peak stress in them reads lower. Or remove small features (Clean-up and regions › Remove small features).');
 assert.equal(t.ko,'메시가 요소 한도를 넘습니다(사면체 약 630,402개, 한도 600,000개). 작은 형상(구멍, 필렛, 얇은 벽)이 메시를 잘게 만들고 있습니다: 목표 크기만으로는 사면체가 약 190,000개인데 그것들 때문에 약 630,402개가 되므로, 메시 크기를 키워도 거의 바뀌지 않습니다. 곡선 허용오차를 키우면 줄어듭니다. 예를 들어 지금 0.1 mm의 두 배인 0.2 mm로 해 보세요. 다만 작은 필렛이 더 적은 조각으로 나뉘어 그 안의 최대 응력이 낮게 나옵니다. 아니면 작은 형상을 지우세요(정리와 영역 › 작은 형상 지우기).');
});

test('twice the tolerance past the target size is not named',()=>{
 const t=say({estimate:700000,tetrahedra:700000,volume_tetrahedra:100000,whole:true,h_mm:0.15,curve_tolerance_mm:0.1});
 assert.match(t.en,/ A larger curve tolerance does help, up to the target size \(now 0\.1 mm\); small fillets /);
 assert.match(t.ko,/ 곡선 허용오차를 키우면 줄어듭니다\. 목표 요소 크기까지 키울 수 있습니다\(지금 0\.1 mm\)\. 다만 /);
 assert.doesNotMatch(t.en,/0\.2 mm/);
});

test('the size sets the count: a larger size, no number; a count that stopped is at least',()=>{
 const t=say({estimate:1049226,tetrahedra:1049226,volume_tetrahedra:1049226,whole:false,h_mm:0.97,curve_tolerance_mm:0.1});
 assert.equal(t.en,'The mesh would exceed the element limit (at least 1,049,226 tetrahedra counted, limit 600,000; the count stops once it passes the limit). Use a larger size, or larger body and face mesh sizes.');
 assert.equal(t.ko,'메시가 요소 한도를 넘습니다(사면체를 적어도 1,049,226개로 셈, 한도 600,000개; 한도를 넘으면 더 세지 않습니다). 크기나 바디·면의 메시 크기를 키우세요.');
 assert.doesNotMatch(t.en+t.ko,/허용오차|tolerance/);
});

test('the limit is the reply\'s, and an older reply reads as before',()=>{
 assert.match(say({estimate:500000,limit:400000,tetrahedra:500000,volume_tetrahedra:480000,whole:true,h_mm:2,curve_tolerance_mm:0.1}).en,/limit 400,000\)/);
 assert.equal(say({estimate:700000}).en,'The mesh would exceed the element limit (about 700,000 tetrahedra, limit 600,000). Use a larger size, or larger body and face mesh sizes.');
 assert.match(say({estimate:700000,tetrahedra:700000,volume_tetrahedra:60000}).en,/changes little\. Remove small features \(Clean-up and regions › Remove small features\)\.$/);
});

test('a flat thin plate: the thin walls set the count, so neither "a larger size changes little" nor the tolerance',()=>{
 // the server's refusal for a flat 600 x 600 x 1 mm plate at h 3 mm (graded_share 0.007): a larger size does lower it
 const p={estimate:688276,tetrahedra:688276,volume_tetrahedra:84000,whole:false,h_mm:3,curve_tolerance_mm:0.1,graded_share:0.007};
 const t=say(p);
 assert.equal(t.en,'The mesh would exceed the element limit (at least 688,276 tetrahedra counted, limit 600,000; the count stops once it passes the limit). Use a larger size, or larger body and face mesh sizes.');
 assert.doesNotMatch(t.en+t.ko,/changes little|tolerance|허용오차|거의 바뀌지/);
 // just under the line reads the same; at it, the curved surfaces' words
 assert.equal(K.TOLERANCE_SHARE,0.2);
 assert.match(say({...p,graded_share:0.199}).en,/\. Use a larger size, or larger body and face mesh sizes\.$/);
 assert.match(say({...p,graded_share:0.2}).en,/changes little\. A larger curve tolerance does help, for example 0\.2 mm, twice the present 0\.1 mm;/);
});

test('curved small features (graded_share 0.934): a larger size changes little, the tolerance helps',()=>{
 const t=say({estimate:6264,limit:5000,tetrahedra:6264,volume_tetrahedra:412,whole:true,h_mm:4,curve_tolerance_mm:0.1,graded_share:0.934});
 assert.match(t.en,/so a larger mesh size changes little\. A larger curve tolerance does help, for example 0\.2 mm, twice the present 0\.1 mm; .* Or remove small features/);
});

test('unknowns at order 2 follow the same rule: thin walls give the plain sentence',()=>{
 const base={reason:'unknowns',estimate:900000,limit:820000,element_order:2,tetrahedra:300000,volume_tetrahedra:40000};
 const thin=K.cadRefusal({code:'CAD_MESH_LIMIT',params:{...base,graded_share:0.05},path:null},null);
 assert.equal(thin.en,'Second-order elements would need about 900,000 unknowns, more than the 820,000 the solver takes. Use a larger mesh size or element order 1.');
 const curved=K.cadRefusal({code:'CAD_MESH_LIMIT',params:{...base,graded_share:0.6},path:null},null);
 assert.match(curved.en,/so a larger mesh size changes little\. Remove small features/);
 // a reply without the share (an older server) reads as before
 assert.match(K.cadRefusal({code:'CAD_MESH_LIMIT',params:base,path:null},null).en,/changes little/);
});

test('small features set a count that stopped: the count with them is at least, the target size alone still about',()=>{
 // a count far past the limit stops early, so its tetrahedra are a lower bound; the volume term is not counted
 const p={estimate:630402,tetrahedra:630402,volume_tetrahedra:190000,whole:false,h_mm:7.5,curve_tolerance_mm:0.1};
 const t=say(p);
 assert.match(t.en,/at the target size alone it would have about 190,000 tetrahedra, with them at least 630,402, so a larger mesh size changes little\./);
 assert.match(t.ko,/목표 크기만으로는 사면체가 약 190,000개인데 그것들 때문에 적어도 630,402개가 되므로,/);
 const h=K.countHint(p).held;
 assert.match(h[0],/with them at least 630,402,/);
 assert.match(h[1],/그것들 때문에 적어도 630,402개가/);
 assert.match(K.countHint({...p,whole:true}).held[0],/with them about 630,402,/);
 assert.match(K.countHint({...p,whole:undefined}).held[1],/그것들 때문에 약 630,402개가/);
});
