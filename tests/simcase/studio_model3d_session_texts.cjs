// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Session version 3 (cad_document_v7.md section 3): a CAD session holds each STEP file text once, in
// "texts" keyed by SHA-256, with the document and each run holding their file entries without text.
// The round trip through a version 7 document needs track A's version 7 reader; until it lands these
// tests cover the parts and every refusal that comes before the document is read.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,M;
test.before(async()=>{S=await import(base+'workspace-model3d-session.mjs');M=await import(base+'workspace-multiphysics-session.mjs');});

const fileOf=(id,text,name='part.step')=>({id,name,sha256:M.sha256Hex(text),bytes:new TextEncoder().encode(text).length,text});
const doc=files=>({format:'openphysics-cad',version:7,name:'Bracket',unit:'mm',next_id:9,files,workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[]});
const record=d=>({result:'cad-steady-heat-v3',run:'r1',document:d,settings:{h_mm:2},values:{}});

test('each text is held once, in the order it first appears; documents and runs keep their entries without text',()=>{
 const a=fileOf('file1','ISO-10303-21;\r\nA'),b=fileOf('file2','ISO-10303-21;\r\nB','other.stp');
 const now=doc([a,b]),earlier=doc([a]),older=doc([b]);
 const parts=S.sessionParts(now,[record(earlier),record(older)]);
 assert.deepEqual(Object.keys(parts.texts),[a.sha256,b.sha256]);
 assert.equal(parts.texts[a.sha256],a.text);
 assert.deepEqual(parts.document.files,[{id:'file1',name:'part.step',sha256:a.sha256,bytes:a.bytes},{id:'file2',name:'other.stp',sha256:b.sha256,bytes:b.bytes}]);
 assert.deepEqual(parts.runs.map(r=>r.document.files.map(f=>Object.keys(f))),[[['id','name','sha256','bytes']],[['id','name','sha256','bytes']]]);
 assert.equal(now.files[0].text,a.text,'the documents themselves are not changed');
 const text=JSON.stringify(parts);
 assert.equal(text.split('ISO-10303-21;\\r\\nA').length-1,1,'the text is written once');
});

test('a session without texts is written in parts unchanged',()=>{
 const plain=doc([]),parts=S.sessionParts(plain,[record(plain)]);
 assert.equal(parts.texts,null);assert.equal(parts.document,plain);assert.equal(parts.runs[0].document,plain);
 const v6={format:'openphysics-cad',version:6,name:'Wall',unit:'mm',next_id:2,workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[]};
 assert.equal(S.sessionParts(v6).document,v6);
});

test('two texts under one SHA-256 are refused',()=>{
 const a=fileOf('file1','A'),forged={...a,id:'file2',text:'B'};
 assert.throws(()=>S.sessionParts(doc([a]),[record(doc([forged]))]),/Two file texts of the 3D model have the same SHA-256/);
});

test('reading version 3: the table is checked before the document is read',()=>{
 const a=fileOf('file1','ISO-10303-21;\r\nA'),parts=S.sessionParts(doc([a]));
 const session={format:'openphysics-studio-session',version:3,application:'model3d',document:parts.document,texts:parts.texts};
 const refused=(s,words)=>assert.throws(()=>S.readModel3dSession(s),e=>e.message.includes(words),words);
 refused({...session,texts:{}},'Only a version 3 model3d session holds file texts');
 refused({...session,version:2},'Only a version 3 model3d session holds file texts');
 refused({...session,texts:{[a.sha256]:'changed'}},`holds a file text whose SHA-256 is not ${a.sha256}`);
 refused({...session,texts:{...parts.texts,[M.sha256Hex('x')]:'x'}},'holds a file text that no document uses');
 refused({...session,document:{...parts.document,files:[{...parts.document.files[0],sha256:'f'.repeat(64)}]}},'has no text for file file1');
 refused({...session,document:{format:'openphysics',openphysics:'0.3'}},'Only a CAD model3d session holds file texts');
 refused({...session,version:4},'version 4, newer than this Studio reads (version 3)');
});
