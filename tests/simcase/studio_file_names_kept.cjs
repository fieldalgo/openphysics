// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A file the browser's save picker or File › Open gave with a non-ASCII name or common punctuation
// (설계.json, Prüfung.json, a+b.json, run#2.json) was not remembered: rememberFile applied the name
// dialog's ASCII rule to every name, so the header said "not saved to a file", Ctrl+S opened the
// dialog again, the next Save suggested untitled-project.json and browser recovery lost the link.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const NAMES=['설계.json','Prüfung.json','a+b.json','run#2.json','Plan [B] & notes.json'];

test('a picked or opened file keeps its name, whatever its letters and punctuation',async()=>{
 const F=await import(STATIC+'workspace-files.mjs');
 for(const name of NAMES)for(const how of ['picker','opened','recovered','download']){
  const file=F.rememberFile({name,how,handle:{},scope:'s'});
  assert.ok(file,`${how} ${name}`);assert.equal(file.name,name);
  assert.equal(F.suggestedSaveName(file,'untitled-project.json'),name);
 }
});

test('names with a path, a control character or a Windows-reserved character are still refused',async()=>{
 const F=await import(STATIC+'workspace-files.mjs');
 for(const name of ['a/b.json','a\\b.json','a\u0000.json','a\nb.json','<b>.json','a:b.json','a?.json','x.txt','.json','a'.repeat(201)+'.json',7,null])
  assert.equal(F.rememberFile({name,how:'picker',scope:'s'}),null,String(name));
});

test('browser recovery keeps the saved-file link of such a name',async()=>{
 const P=await import(STATIC+'workspace-persistence.mjs');
 for(const name of NAMES){const file={name,savedAt:'2026-11-29T05:00:00.000Z',current:true};assert.deepEqual(P.validateSavedFile(file),file,name);}
});
