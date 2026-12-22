// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 8b in Studio: IGES files in the solid list (cad_document_v16.md sections 3 and 4.6), on replies in
// the shape of the worker's --iges-list (the worker track's iges.rs), and the IGES refusals in words.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let D,I,K;
test.before(async()=>{D=await import(base+'workspace-cad-import-diagnostics.mjs');I=await import(base+'workspace-cad-import.mjs');K=await import(base+'workspace-cad-ko.mjs');});
const measure=(x,y,z)=>({volume:x*y*z,area:2*(x*y+y*z+z*x),bbox:{min:[0,0,0],max:[x,y,z]},shells:1,edges:12,vertices:8,faces:6,merged:{faces:6,face_types:{plane:6}}});
const solid=(over={})=>({item:103,occurrence:[0],names:['Body1'],naming:'de',name:'Body1',closed:true,faces:6,file_faces:6,unit:'mm',measure:measure(20,10,5),validation:null,...over});
const reply=(solids,warnings=[])=>({ok:true,format:'iges',schema:'AUTOMOTIVE_DESIGN',system:'OpenPhysics',warnings,solids});

test('an IGES listing\'s `names` is the product path, as STEP\'s; a worker\'s older string `names` is no path',()=>{
 const [row]=I.solidRows(reply([solid()]));
 assert.deepEqual(row.path,['Body1']);assert.equal(row.key,'103@0');
 const [older]=I.solidRows(reply([solid({names:'de',naming:undefined})]));
 assert.deepEqual(older.path,[]);
 const [stepRow]=I.solidRows({solids:[solid({names:['pair','box']})]});
 assert.deepEqual(stepRow.path,['pair','box']);
});

test('the unit read: one line when every solid has it, a row line when they differ, nothing for STEP',()=>{
 const inch=D.diagnoseReply(reply([solid({unit:'in',measure:measure(50.8,25.4,12.7)})],['IGES units: flag 1, label "IN", 25.4 mm per unit']));
 assert.deepEqual(D.unitLine(inch),{en:'length unit read: in, shown in mm',ko:'읽은 길이 단위: in, mm로 보임'});
 // the unit comes from `unit` only; a units warning the kernel lists is the reader's text (no such warning in the contract)
 assert.deepEqual(inch.file.map(n=>[n.kind,n.verbatim]),[['reader',true]]);
 assert.equal(D.rowUnit(inch.rows[0],inch),null);
 const mixed=D.diagnoseReply(reply([solid(),solid({item:203,unit:'in'})]));
 assert.equal(D.unitLine(mixed),null);
 assert.deepEqual(mixed.rows.map(r=>D.rowUnit(r,mixed)?.en),['read in mm','read in in']);
 const step=D.diagnoseReply({solids:[solid({names:['box'],naming:undefined,unit:undefined})],warnings:[]});
 assert.equal(D.unitLine(step),null);assert.equal(D.rowUnit(step.rows[0],step),null);
});

test('a body sewn from trimmed surfaces says its faces carry the translation\'s numbers',()=>{
 const d=D.diagnoseReply(reply([solid({item:210,naming:'translation'})]));
 assert.equal(d.rows[0].naming,'translation');
 // a worker built before the `naming` key gave the same in `names`
 assert.deepEqual(D.diagnoseReply(reply([solid({item:210,names:'translation',naming:undefined})])).rows[0].notes.map(n=>n.kind),['translation_names']);
 assert.deepEqual(d.rows[0].notes.map(n=>[n.kind,n.severity]),[['translation_names','info']]);
 assert.match(d.rows[0].notes[0].ko,/커널 번역의 번호/);
 assert.deepEqual(D.diagnoseReply(reply([solid()])).rows[0].notes,[]);
});

test('the IGES refusals say what to do, in English and Korean',()=>{
 const R=params=>K.cadRefusal({code:'CAD_IMPORT',params,path:null},null);
 assert.deepEqual(R({reason:'format',format:'iges',form:'compressed'}),{
  en:'This file cannot be added: the file is IGES in the Compressed ASCII form, which this version does not read. Save it from its CAD program as IGES in the Fixed ASCII form (the usual one), or as STEP.',
  ko:'이 파일을 더할 수 없습니다: 이 파일은 압축 ASCII 형식의 IGES로, 이 버전은 읽지 못합니다. 원래 CAD 프로그램에서 고정 ASCII 형식(보통 형식)의 IGES나 STEP으로 저장하세요.'});
 assert.match(R({reason:'format',format:'iges',form:'binary'}).en,/in the Binary form/);
 assert.match(R({reason:'format',format:null,found:'hello'}).en,/^This file cannot be added: the file is neither STEP .* nor IGES .*; its first line begins "hello"\.$/);
 assert.deepEqual(R({reason:'units',scale:2}),{
  en:"The import cannot be made: the IGES file's model space scale is 2, so its lengths are not in the unit it states. Export it again with a model space scale of 1. The last valid model is kept.",
  ko:'가져오기를 할 수 없습니다: IGES 파일의 모델 공간 축척(2)이 1이 아니어서, 길이가 파일이 밝힌 단위로 되어 있지 않습니다. 모델 공간 축척 1로 다시 내보내세요. 마지막으로 유효한 모델을 유지합니다.'});
 const mirror=R({reason:'placement',occurrence:null,determinant:-1,scale:[1,1,1]});
 assert.match(mirror.en,/^The import cannot be made: the transformation of the solid mirrors it \(determinant -1; column lengths 1, 1, 1\), and a body is placed by rotations and translations only\./);
 assert.match(mirror.ko,/솔리드의 변환이 솔리드를 대칭합니다\(행렬식 -1; 열 길이 1, 1, 1\)/);
 assert.match(R({reason:'placement',occurrence:[0,1],determinant:8,scale:[2,2,2]}).en,/the placement \[0\.1\] scales it \(determinant 8; column lengths 2, 2, 2\)/);
 assert.match(R({reason:'placement',occurrence:[0],determinant:-8,scale:[2,2,2]}).en,/mirrors and scales it/);
 // the text rules hold for both formats, so a file that cannot be added is not called a STEP file
 assert.match(R({reason:'encoding'}).en,/^This file cannot be added: it is not a text file in UTF-8 with only CR, LF and TAB as control characters, as STEP and IGES files are\./);
 assert.match(R({reason:'encoding'}).ko,/^이 파일을 더할 수 없습니다: STEP·IGES 파일처럼/);
});

test('an assembly over version 13\'s limits gives both counts and both limits, and the way round',()=>{
 const t=K.cadRefusal({code:'CAD_IMPORT',params:{reason:'assembly_size',instances:80,instance_limit:64,part_definitions:12,part_definition_limit:32},path:null},null);
 assert.equal(t.en,'The import cannot be made: the file places 80 instances of 12 parts, and an assembly holds at most 64 instances and 32 part definitions. Import the solids you need into one part instead. The last valid model is kept.');
 assert.equal(t.ko,'가져오기를 할 수 없습니다: 파일이 부품 12개의 인스턴스 80개를 배치하는데, 조립체는 인스턴스 64개, 부품 정의 32개까지입니다. 필요한 솔리드만 골라 한 부품으로 가져오세요. 마지막으로 유효한 모델을 유지합니다.');
});
