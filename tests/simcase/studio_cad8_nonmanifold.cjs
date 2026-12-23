// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 sections 4.4 and 9: CAD_IMPORT reason nonmanifold, a face of the file sharing edges with a
// solid (edges used three or more times), so no solid could be made; params {edges_over_two, faces}.
const test=require('node:test'),assert=require('node:assert/strict');
let K;
test.before(async()=>{K=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-ko.mjs');});
const words=params=>K.cadRefusal({code:'CAD_IMPORT',params:{reason:'nonmanifold',...params}},null);

test('the refusal names the shared edges and the faces, and says to remove the extra face',()=>{
 const t=words({edges_over_two:4,faces:[212,240]});
 assert.equal(t.en,'The import cannot be made: the file has a face that shares edges with the solid (4 edges used by three or more faces; faces #212, #240), so no solid could be made. Remove the extra face, often a fill or construction face, in the CAD program that wrote the file. The last valid model is kept.');
 assert.equal(t.ko,'가져오기를 할 수 없습니다: 파일에 솔리드와 모서리를 나눠 쓰는 면이 있어(세 면 이상이 쓰는 모서리 4개, 면 #212, #240) 솔리드를 만들 수 없습니다. 파일을 쓴 CAD 프로그램에서 덧붙은 면(흔히 채움면이나 작도면)을 지우세요. 마지막으로 유효한 모델을 유지합니다.');
});

test('more than five faces are counted, and missing params leave the sentence whole',()=>{
 assert.match(words({edges_over_two:1,faces:[1,2,3,4,5,6,7]}).en,/\(1 edge used by three or more faces; faces #1, #2, #3, #4, #5 and 2 more\)/);
 assert.match(words({edges_over_two:1,faces:[1,2,3,4,5,6,7]}).ko,/면 #1, #2, #3, #4, #5 외 2개\)/);
 assert.match(words({}).en,/^The import cannot be made: the file has a face that shares edges with the solid, so no solid could be made\./);
 assert.match(words({faces:[9]}).en,/shares edges with the solid \(faces #9\), so/);
});
