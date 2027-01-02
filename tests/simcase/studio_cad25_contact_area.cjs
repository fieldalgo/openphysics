// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Conductors that meet without an area (cad_document_v17.md section 13): the note's words for two bodies, for one, and for a
// sweep, whose points keep the share only; none without the key; the summary line has a name in both languages.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let C,K;
test.before(async()=>{C=await import(root+'workspace-cad-touching.mjs');K=await import(root+'workspace-cad-ko.mjs');});
const record=bodies=>({contacts_without_area:{bodies,at_mm:[1,1.00000001,-0],share:0.4},values:{}});

test('the bodies, the place and what to do',()=>{
 const t=C.contactAreaText(record(['body3','body6']),b=>b.toUpperCase());
 assert.equal(t.en,'BODY3 and BODY6 touch only along an edge or at a point, near (1, 1, 0) mm, and a current passes there. They have no area in common, so the currents and the heat of this run change with the mesh: do not use them. Let the two touch over a face and bond them there, or leave a gap between them, and run again.');
 assert.match(t.ko,/^BODY3, BODY6이\(가\) \(1, 1, 0\) mm 근처에서 변이나 점으로만 닿아 있고/);
 const one=C.contactAreaText(record(['body3']));
 assert.match(one.en,/^body3 touches an electrode, or another part of itself, only along an edge or at a point, near \(1, 1, 0\) mm,/);assert.match(one.en,/Give the electrode a face of body3 there, or keep the two apart, and run again\.$/);
 assert.match(one.ko,/^body3이\(가\) 전극이나 자신의 다른 부분과 \(1, 1, 0\) mm 근처에서/);assert.match(one.ko,/전극이 거기서 body3의 면을 갖게 하거나 둘 사이를 떼고 다시 실행하세요\.$/);
});

test('a sweep counts its values; nothing is said without the key',()=>{
 const point=(...names)=>({status:'done',summary:names.map(n=>[n,0.5])});
 const sweep=(...points)=>({values:{points}});
 assert.match(C.contactAreaText(sweep(point('power_w','contact_without_area_share'),point('power_w'),{status:'refused'})).en,/^At 1 of the 3 values two conductors/);
 for(const r of [sweep(point('power_w'),{status:'cancelled'}),{values:{}},null])assert.equal(C.contactAreaText(r),null);
 assert.deepEqual(K.cadSummaryName('contact_without_area_share'),{en:"Share of an electrode's current where conductors touch without an area",ko:'넓이 없이 닿은 곳을 건너는 전극 전류의 몫'});
});
