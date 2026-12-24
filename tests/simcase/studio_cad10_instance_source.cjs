// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// An instance's `source` (cad_document_v16.md section 4.2.4) names the file's occurrence it was made from. Giving the
// instance another part definition removes it, since the instance no longer reads that occurrence; a new instance
// has none.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let S,A;
test.before(async()=>{S=await import(root+'workspace-cad-schema.mjs');A=await import(root+'workspace-cad-assembly.mjs');});

/** The version 13 heater block read as version 16, with an assembly file and inst5 made from its occurrence [0, 2]. */
function withSource(){
 const v13=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8'));
 const doc=S.readCadDocument(structuredClone(v13));
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',{bytes,sha256}=S.fileDigest(text);
 return S.validateCadDocument({...doc,version:16,files:[{id:'file20',name:'block.step',sha256,bytes,text}],
  instances:doc.instances.map(x=>x.id==='inst5'?{id:x.id,part:x.part,source:{file:'file20',occurrence:[0,2]},placement:x.placement}:x)});
}
const inst=(doc,id)=>doc.instances.find(x=>x.id===id);

test('giving an instance another part definition removes its source',()=>{
 const doc=withSource();
 assert.deepEqual(inst(doc,'inst5').source,{file:'file20',occurrence:[0,2]});
 const next=A.replaceCadInstancePart(doc,'inst5','partdef2');
 assert.equal(inst(next,'inst5').part,'partdef2');
 assert.equal(Object.hasOwn(inst(next,'inst5'),'source'),false);
 assert.deepEqual(inst(next,'inst5').placement,inst(doc,'inst5').placement,'the placement stays');
 assert.deepEqual(inst(doc,'inst5').source,{file:'file20',occurrence:[0,2]},'the input is unchanged');
});

test('the same part keeps the source; a new instance has none',()=>{
 const doc=withSource();
 assert.equal(A.replaceCadInstancePart(doc,'inst5','partdef1'),doc);
 const {doc:more,id}=A.addCadInstance(doc,{part:'partdef1'});
 assert.equal(Object.hasOwn(inst(more,id),'source'),false);
});
