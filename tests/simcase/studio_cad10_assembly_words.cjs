// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The words of opening a STEP file as an assembly (cad_document_v16.md section 4.2.2): why it cannot, said beside the
// choice while the part import stays open (a placement that mirrors or scales, the limits, the size), and the notice
// once it opens, in English and Korean.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let K,I;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');I=await import(root+'workspace-cad-import.mjs');});

test('a scaled placement: why, and that the part import imports the solids as before',()=>{
 const w=K.assemblyRefusalText({code:'CAD_IMPORT',params:{reason:'placement',occurrence:[0,1],determinant:8,scale:[2,2,2]}});
 assert.equal(w.en,'This file cannot open as an assembly: the placement [0.1] scales it (determinant 8; column lengths 2, 2, 2), and a body is placed by rotations and translations only. Remove the mirror or the scale in its CAD program and export it again. "Chosen solids into a part" imports its solids as before.');
 assert.match(w.ko,/^이 파일은 조립체로 열 수 없습니다: 배치 \[0\.1\]이\(가\) 솔리드를 축척합니다/);
 assert.doesNotMatch(w.en,/last valid model/,'nothing was changed, so nothing is kept');
 assert.match(K.assemblyRefusalText({code:'CAD_IMPORT',params:{reason:'placement',occurrence:[0,1],determinant:-1,scale:[1,1,1]}}).en,/\[0\.1\] mirrors it/);
});

test('the limits and the size',()=>{
 const limits=K.assemblyRefusalText({code:'CAD_IMPORT',params:{reason:'assembly_size',instances:65,instance_limit:64,part_definitions:1,part_definition_limit:32}});
 assert.match(limits.en,/^This file cannot open as an assembly: the file places 65 instances of 1 parts, and an assembly holds at most 64 instances and 32 part definitions\./);
 assert.match(limits.ko,/인스턴스 65개/);
 const size=K.assemblyRefusalText({code:'CAD_SIZE',params:{bytes:142233,limit:131072}});
 assert.equal(size.en,'This file cannot open as an assembly. The assembly would hold 138.9 KiB without the file\'s text, more than the 128 KiB a model holds: often very many long names, a Korean character taking 3 bytes. Shorten the names in the CAD program, or import the solids you need into a part.');
 assert.match(size.ko,/138\.9 KiB/);
 assert.equal(K.cadRefusal({code:'CAD_SIZE',params:{}}).en,'The CAD document exceeds 128 KiB without its files\' text. The last valid model is kept.');
});

test('the notice once the assembly opens',()=>{
 const doc={parts:[{},{}],instances:[{},{},{},{},{}]};
 assert.deepEqual(I.assemblyNotice('frame.step',doc),{
  en:'Opened frame.step as an assembly: 2 part definitions and 5 instances, each fixed where the file places it. Delete an instance\'s fixed constraint to place it by mates instead.',
  ko:'frame.step을(를) 조립체로 열었습니다: 부품 정의 2개와 인스턴스 5개이며, 각각 파일이 놓은 자리에 고정되어 있습니다. 메이트로 배치하려면 인스턴스의 고정 구속을 지우세요.'});
});
