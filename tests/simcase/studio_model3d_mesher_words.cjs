// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The engine's refusal of a component that meshes through meshloom while meshloom is not installed (need_meshloom):
// Messages keeps its words and adds that Studio is restarted once it is installed, and the Korean page words all of it,
// the plain box's layers advice included.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const WORDS="component 'c': meshing it needs meshloom, which is not installed (build it from source: packages/meshloom of github.com/fieldalgo/openphysics)";
const HINT=". This plain box needs no meshloom as one layers feature: \"background\": {\"material\": null}, \"features\": [{\"name\": \"stack\", \"type\": \"layers\", \"z0\": 0, \"layers\": [{\"name\": \"body\", \"thickness\": 5, \"material\": \"cu\"}]}]. Its sides are then named left, right, bottom and top instead of x0, x1, y0 and y1; z0 and z1 keep their names, and the region is named after its material instead of background";

test('Messages adds the restart; other refusals are as written',async()=>{
 const M=await import(base+'workspace-model3d.mjs');
 const m=M.refusalMessage({code:'E-CONTRACT',path:'geometry.components.c',refused:WORDS,feature_index:null});
 assert.equal(m.text,`${WORDS}. Restart Studio once it is installed.`);
 assert.equal(m.details,'E-CONTRACT at geometry.components.c');
 assert.equal(M.refusalMessage({code:'E-CONTRACT',path:'x',refused:'Something else.'}).text,'Something else.');
});

test('the Korean page words the engine\'s sentence, with and without the plain box advice',async()=>{
 const K=await import(base+'workspace-cad-ko.mjs');
 const plain=K.korean(`${WORDS}. Restart Studio once it is installed.`);
 assert.equal(plain,"구성 요소 'c': 메시를 만들려면 meshloom이 필요한데 설치되어 있지 않습니다(소스에서 빌드: packages/meshloom of github.com/fieldalgo/openphysics). 설치한 뒤 Studio를 다시 시작하세요.");
 const advised=K.korean(`${WORDS}${HINT}. Restart Studio once it is installed.`);
 assert.match(advised,/ 이 평범한 상자는 layers 형상 하나로 쓰면 meshloom이 필요 없습니다: "background": \{"material": null\}, .*그러면 옆면 이름이 x0, x1, y0, y1 대신 left, right, bottom, top이 되고/);
 assert.match(K.korean("Meshing this model needs meshloom's compiled kernel, which this installation of meshloom lacks. Build it from a checkout with a Rust toolchain (python -m pip install maturin -e packages/meshloom), then restart Studio."),/^이 모델의 메시를 만들려면 meshloom의 컴파일된 커널이 필요한데/);
});
