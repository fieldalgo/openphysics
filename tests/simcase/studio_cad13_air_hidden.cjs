// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A heat result with an enclosure opens with the air box hidden (the walk of batch 13: on NIST FTC-08 the map showed
// the blue box of air and hid the part); it is hidden once a run, so the user's tick stays, and a line says so.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'workspace-cad-materials.mjs');});

test('the enclosure bodies of a document',()=>{
 const doc={commands:[{op:'import',id:'import2',body:'body3'},{op:'defeature',id:'defeature3',body:'body3'},{op:'enclosure',id:'enclosure4',body:'body5'},
  {op:'enclosure',id:'enclosure6',body:'body5'},{op:'enclosure',id:'enclosure7',body:'body8'}]};
 assert.deepEqual(M.enclosureBodies(doc),['body5','body8']);
 assert.deepEqual(M.enclosureBodies({commands:[]}),[]);assert.deepEqual(M.enclosureBodies(null),[]);
});

test('the steady heat map hides them once a run and says so',()=>{
 const heat=fs.readFileSync(path.join(__dirname,root,'workspace-cad-heat.mjs'),'utf8');
 assert.ok(heat.includes("const air=enclosureBodies(r.document??doc).filter(b=>bodies.includes(b)&&bodies.length>1);"));
 assert.ok(heat.includes("if(air.length&&!airHidden.has(runKey)){airHidden.add(runKey);for(const b of air)hiddenBodies.add(b);}"));
 assert.ok(heat.includes("the enclosure around the parts, is hidden so that the parts show; tick it above to see it."));
 assert.ok(heat.includes("부품을 둘러싼 영역 ${hiddenAir.join(', ')}은(는) 부품이 보이도록 숨겼습니다. 보려면 위에서 체크하세요."));
});
