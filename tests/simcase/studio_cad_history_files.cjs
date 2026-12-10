// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Undo history with STEP files (docs/packages/simcase/cad_document_v7.md section 3):
// one copy of each file text however many entries name it, and byte-identical JSON on Undo and Redo.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let F,D,H;
test.before(async()=>{
 F=await import(root+'workspace-cad-features.mjs');D=await import(root+'workspace-cad-document.mjs');
 H=await import(root+'workspace-model3d.mjs');
});
const blank=()=>D.blankCadDocument();
test('the undo history keeps one copy of each file text and restores byte-identical JSON',()=>{
 const big='ISO-10303-21;\r\n'+'#1=CARTESIAN_POINT(\'\',(0.,0.,0.));\r\n'.repeat(30000);
 let doc=F.addImport(blank(),{name:'big.step',text:big,solids:[{item:1,occurrence:[]}]}).doc;
 const history=new H.Model3dHistory(doc),docs=[doc];
 for(let i=0;i<30;i++){doc=F.addSketch(doc,{plane:'XY'}).doc;assert.ok(history.record(doc));docs.push(doc);}
 // thirty-one entries, one copy of the text; each entry stored without it
 assert.equal(history.texts.size,1);
 assert.ok(history.stored.every(s=>s.length<big.length/10),'an entry is stored without its file text');
 assert.equal(history.text,JSON.stringify(doc));
 assert.deepEqual(history.items,docs.map(d=>JSON.stringify(d)));
 for(let i=docs.length-2;i>=0;i--)assert.equal(JSON.stringify(history.undo()),JSON.stringify(docs[i]));
 for(let i=1;i<docs.length;i++)assert.equal(JSON.stringify(history.redo()),JSON.stringify(docs[i]));
 // a second file adds its text once; when no entry names a text any more, it is dropped
 const other='ISO-10303-21;\nEND-ISO-10303-21;\n';
 const two=F.addImport(doc,{name:'b.step',text:other,solids:[{item:1,occurrence:[]}]}).doc;
 assert.ok(history.record(two));assert.equal(history.texts.size,2);
 const small=new H.Model3dHistory(two,2);
 const gone=F.deleteFeature(F.deleteFeature(two,two.commands.at(-1).id),'import2');
 assert.ok(small.record(gone));assert.equal(small.texts.size,2,'the first entry still names both');
 assert.ok(small.record(F.addSketch(gone,{plane:'YZ'}).doc));assert.equal(small.texts.size,0,'no entry names a text');
 assert.equal(JSON.stringify(small.undo()),JSON.stringify(gone));
 // an equal document records nothing; a document without files is stored as its JSON
 assert.equal(history.record(two),false);
 const plain=new H.Model3dHistory(blank());assert.equal(plain.stored[0],JSON.stringify(blank()));
 // a text whose sha256 field does not match the text kept under that sha256 is kept apart, not merged
 const edited=structuredClone(two);edited.files[1].text=other.replace('END','end');
 const odd=new H.Model3dHistory(two);odd.record(edited);
 assert.equal(JSON.stringify(odd.doc),JSON.stringify(edited));assert.equal(JSON.stringify(odd.undo()),JSON.stringify(two));
});
