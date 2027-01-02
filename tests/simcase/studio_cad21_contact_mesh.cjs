// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11.9, CAD_STRUCTURE reason contact_mesh: the mesh does not follow the first body's CAD
// face of a pair in contact (the mesh's normals over 60 degrees from the face's on more than 5 % of its contact area).
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

test('the face, the share of its touching area and the largest angle, and what to do, in English and Korean',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=(params,doc=null)=>W.cadRefusal({code:'CAD_STRUCTURE',params,path:''},doc);
 // the params of the server's pin in a blind hole solved with wrong normals (share 0.0625, about 66.7 degrees)
 const p={reason:'contact_mesh',pair:'~body3|body6',face:'body6/revolve5/sketch4/side/q-e1',angle_deg:66.7163,share:0.0625};
 let r=R(p);
 assert.equal(r.en,"The contact cannot be solved on this mesh: it is too coarse to follow face body6/revolve5/sketch4/side/q-e1 of the pair body3 · body6: on 6.3 % of that face's touching area the mesh's normals are more than 60° from the face's (up to 66.7°). Give that face a smaller mesh size.");
 assert.equal(r.ko,'이 메시로는 접촉을 풀 수 없습니다. 메시가 너무 거칠어 접촉 쌍(body3 · body6)의 면 body6/revolve5/sketch4/side/q-e1을(를) 따라가지 못합니다. 그 면의 맞닿은 면적 가운데 6.3 %에서 메시의 법선이 면의 법선에서 60°보다 더 벗어납니다(최대 66.7°). 그 면의 메시 크기를 줄이세요.');
 // the pair's faces not told apart: face null
 r=R({...p,face:null,share:0.2,angle_deg:70});
 assert.match(r.en,/too coarse to follow the touching faces of the pair body3 · body6: on 20 % of their touching area .*\(up to 70°\)\. Give those faces a smaller mesh size\.$/);
 assert.match(r.ko,/접촉 쌍\(body3 · body6\)의 맞닿은 면을 따라가지 못합니다\. 그 면들의 맞닿은 면적 가운데 20 %에서 .* 그 면들의 메시 크기를 줄이세요\.$/);
 // two significant digits, so a share just over the 5 % limit is not said as 5 %
 assert.match(R({...p,share:0.0512}).en,/on 5\.1 % of that face's/);
 assert.doesNotMatch(JSON.stringify(R(p)),/slave|master|active set|failed a check/i);
 // reason contact keeps its own words
 assert.match(R({reason:'contact'}).en,/^The contact result failed a check before it was saved/);
});
