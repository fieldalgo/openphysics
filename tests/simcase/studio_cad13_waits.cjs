// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Every wait says its seconds and its limit (the walk of batch 13): the steady heat run waited about 30 s with only
// "Solving…" on its button; it is now a CAD task like a mesh, with its words, the seconds so far and the server's
// limit (the replay and meshing of a mesh, then the solve child's 180 s), and Stop ends it.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let T;
test.before(async()=>{T=await import(root+'workspace-cad-task.mjs');});

test('the steady heat run is a CAD task with its words and the server\'s limit',()=>{
 assert.equal(T.cadTaskKind('/api/model3d/cad/heat'),'heat');
 assert.equal(T.HEAT_SOLVE_S,180);
 // 60 s replay + 180 s meshing + 180 s solve, plus 3 s per MiB of file text
 assert.equal(T.cadTaskLimit('heat',0),420);
 assert.equal(T.cadTaskLimit('heat',2*1024*1024),426);
 const line=T.cadTaskLine('heat',{doc:{}},12.7,420);
 assert.equal(line.en,'Meshing and solving the steady heat… 12 s (the CAD worker may take up to 420 s for this model).');
 assert.equal(line.ko,'정상 열해석의 메시를 만들고 푸는 중… 12 s (CAD 작업기는 이 모델에 420 s까지 걸릴 수 있습니다).');
 // the mesh keeps its own words and limit
 assert.equal(T.cadTaskLimit('mesh',0),240);
});
