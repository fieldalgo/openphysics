// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Version 16 section 4.1: a new import reads revolved lines as the cylinders, cones and planes they are
// ("surfaces": "analytic"); a replacement and a document opened as it is keep their imports' reading; other values,
// and the key before its version, are refused in words; the import notice says how many faces were read so.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let F,S,K,D,I;
test.before(async()=>{F=await import(root+'workspace-cad-features.mjs');S=await import(root+'workspace-cad-schema.mjs');K=await import(root+'workspace-cad-ko.mjs');
 D=await import(root+'workspace-cad-document.mjs');I=await import(root+'workspace-cad-import.mjs');});
const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
const solid=(over={})=>({item:1,occurrence:[],names:['Slab'],name:'Slab',faces:6,closed:true,measure:{volume:1000,centroid:[5,5,5]},...over});
const imported=(sel={})=>F.addImport(D.blankCadDocument('m','mm'),{name:'a.step',text,solids:[{item:1,occurrence:[],...sel}]});

test('one constant gives the version; a new import writes the key after the version 7 keys, before its name',()=>{
 assert.equal(S.CAD_SURFACES_VERSION,16);
 // version 16 section 4.2.3: `unplaced` is written last, after `appearance`
 assert.deepEqual(S.CAD_IMPORT_OPTIONAL_KEYS.map(([k])=>k),['surfaces','accept','name','appearance','unplaced']);
 const c=imported({name:'Slab',appearance:{color:[1,0,0]}}).doc.commands.at(-1);
 assert.deepEqual(Object.keys(c),['op','id','file','body','item','occurrence','surfaces','name','appearance']);
 assert.equal(c.surfaces,'analytic');
});

test('a replacement keeps each import\'s reading as written; a document opened as it is keeps its imports',()=>{
 const {doc}=imported({name:'Slab'});
 const before=S.validateCadDocument({...doc,commands:doc.commands.map(c=>{const {surfaces,...rest}=c;return rest;})});
 // an import without the key stays without it: a replacement does not change how the file is read
 const out=F.replaceCadFile(before,'file1',{name:'b.step',text:next,listed:{before:{solids:[solid()]},after:{solids:[solid()]}}});
 assert.deepEqual(Object.keys(out.commands.at(-1)),['op','id','file','body','item','occurrence','name']);
 // an import with the key keeps it
 const kept=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:{solids:[solid()]},after:{solids:[solid()]}}});
 assert.deepEqual(Object.keys(kept.commands.at(-1)),['op','id','file','body','item','occurrence','surfaces','name']);
 assert.equal(kept.commands.at(-1).surfaces,'analytic');
 // only the name changes: the same text is read as before
 const renamed=F.replaceCadFile(before,'file1',{name:'renamed.step',text});
 assert.equal(renamed.commands.at(-1).surfaces,undefined);
 // a document as it is opened keeps its imports without the key
 assert.equal(S.validateCadDocument(before).commands.at(-1).surfaces,undefined);
});

test('another value, and the key before its version, are refused and worded in both languages',()=>{
 const {doc}=imported();
 const refusal=d=>{try{S.validateCadDocument(d);}catch(e){return {path:e.path,text:K.cadRefusal({code:e.code,params:e.params,path:e.path},d)};}return null;};
 for(const v of ['as_written','',null,true,['analytic']]){
  const r=refusal({...doc,commands:doc.commands.map(c=>c.op==='import'?{...c,surfaces:v}:c)});
  assert.equal(r.path,'/commands/0/surfaces',JSON.stringify(v));
 }
 const r=refusal({...doc,commands:doc.commands.map(c=>c.op==='import'?{...c,surfaces:'x'}:c)});
 assert.match(r.text.en,/^An import's surfaces are "analytic" \(revolved lines read as the cylinders, cones and planes they are\) or left out, from document version 16 on/);
 assert.match(r.text.ko,/^가져오기의 surfaces는 "analytic"\(회전 직선을 원래의 원기둥·원뿔·평면으로 읽음\)이거나 비워 두며, 문서 버전 16부터 씁니다/);
});

test('the notice adds one sentence when faces were converted, and none when none were',()=>{
 const reply=s=>({ok:true,bodies:[{id:'body3',import:{file:'file1',item:1,occurrence:[],repaired:false,...(s?{surfaces:s}:{})}}]});
 assert.deepEqual(I.surfaceReadingText(reply({read:'analytic',converted:3,kept:0}),['body3']),
  {en:'3 faces written as revolved lines were read as the cylinders, cones and planes they are (body3).',ko:'회전 직선으로 적힌 면 3개를 원래의 원기둥·원뿔·평면으로 읽었습니다(body3).'});
 assert.deepEqual(I.surfaceReadingText(reply({read:'analytic',converted:1,kept:1}),['body3']),
  {en:'1 face written as revolved lines was read as the cylinders, cones and planes they are (body3); 1 face that is not exactly one of these stays as written.',
   ko:'회전 직선으로 적힌 면 1개를 원래의 원기둥·원뿔·평면으로 읽었습니다(body3). 정확히 그런 면이 아닌 1개는 적힌 그대로 둡니다.'});
 assert.equal(I.surfaceReadingText(reply({read:'analytic',converted:0,kept:0}),['body3']),null);
 assert.equal(I.surfaceReadingText(reply({read:'as_written',converted:0,kept:2,fallback:{code:'CAD_IMPORT',reason:'open'}}),['body3']),null);
 assert.equal(I.surfaceReadingText(reply(null),['body3']),null,'a worker before the key says nothing');
 assert.equal(I.surfaceReadingText(undefined,['body3']),null,'a host that answers nothing');
 const {doc}=imported();
 const n=I.importNotice('a.step',null,doc,reply({read:'analytic',converted:2,kept:0}));
 assert.match(n.en,/the file is kept in the model\. 2 faces written as revolved lines were read as the cylinders, cones and planes they are \(body3\)\.$/);
 assert.match(n.ko,/파일은 모델 안에 보관됩니다\. 회전 직선으로 적힌 면 2개를 원래의 원기둥·원뿔·평면으로 읽었습니다\(body3\)\.$/);
 assert.doesNotMatch(I.importNotice('a.step',null,doc).en,/revolved/);
});
