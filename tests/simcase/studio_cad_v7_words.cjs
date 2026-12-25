// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5a Studio words (cad_document_v7.md sections 3, 4, 6, 7, 9, 10 and 11): every new refusal
// in English and Korean, built from code, params and path only; a kernel message never enters the
// sentence (it is for the log and the details view).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});

const doc={format:'openphysics-cad',version:7,name:'Bracket',unit:'mm',next_id:9,
 files:[{id:'file1',name:'bracket.step',sha256:'0'.repeat(64),bytes:10,text:'ISO-10303-'}],workplanes:[],
 commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:187,occurrence:[0,1]},
  {op:'fillet',id:'fillet4',body:'body3',radius:2,edges:[{id:'e5',faces:['body3/import2/face/31','body3/import2/face/58']}]},
  {op:'offset_faces',id:'offset6',body:'body3',distance:1.5,faces:['body3/import2/face/102']}],
 materials:[],bodies:[],interfaces:[],conditions:[]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const KEPT=/The last valid model is kept\.$/;

test('every CAD_IMPORT reason has words; a file that cannot be added does not speak of a kept model',()=>{
 const message='#45 ADVANCED_FACE: bad loop';
 for(const reason of ['encoding','size','hash','read','empty','item','open','invalid']){
  const t=both(K.cadRefusal({code:'CAD_IMPORT',params:{reason,message,bytes:12582912,limit:10485760,item:187,faces:40,file_faces:42,checks:['structure','geometry'],field:'sha256'},
   path:reason==='hash'?'/files/0':'/commands/0'},doc),reason);
  assert.ok(!t.en.includes(message)&&!t.ko.includes(message),`${reason}: the kernel message stays out`);
  if(reason==='encoding'||reason==='size'){assert.match(t.en,/^This file cannot be added: /);assert.doesNotMatch(t.en,KEPT);}
  else assert.match(t.en,KEPT,reason);
 }
 assert.match(K.cadRefusal({code:'CAD_IMPORT',params:{reason:'size',bytes:12582912,limit:10485760}},doc).en,/at most 10 MiB together, and this one would make 12 MiB/);
 assert.match(K.cadRefusal({code:'CAD_IMPORT',params:{reason:'open',faces:40,file_faces:42}},doc).ko,/면 42개 중 40개를 읽음/);
 assert.match(K.cadRefusal({code:'CAD_IMPORT',params:{reason:'invalid',checks:['structure','smlib']}},doc).en,/^The solid cannot be imported: it fails the CAD kernel's check, and the import's own repair \(closing gaps up to 0\.001 mm\) does not fix it\./);
 assert.match(K.cadRefusal({code:'CAD_IMPORT',params:{reason:'hash',field:'bytes'},path:'/files/0'},doc).en,/recorded length/);
 assert.match(K.cadRefusal({code:'CAD_IMPORT',params:{reason:'item',item:187},path:'/commands/0'},doc).en,/\(feature import2\): the file has no solid 187 at that placement/);
});

test('edge refusals name the edge and its feature from the path',()=>{
 const none=both(K.cadRefusal({code:'CAD_EDGE',params:{reason:'none'},path:'/commands/1/edges/0'},doc),'none');
 assert.match(none.en,/^Edge e5 of fillet4 cannot be used: its two faces share no edge/);assert.match(none.ko,/^fillet4의 모서리 e5/);
 assert.match(K.cadRefusal({code:'CAD_EDGE',params:{reason:'several',count:2},path:'/commands/1/edges/0'},doc).en,/along 2 separate chains/);
 both(K.cadRefusal({code:'CAD_EDGE',params:{reason:'body'},path:'/commands/1/edges/0'},doc),'body');
 const gone=both(K.cadRefusal({code:'CAD_REF_UNRESOLVED',path:'/commands/1/edges/0/faces/1'},doc),'unresolved edge face');
 assert.match(gone.en,/^Edge e5 of fillet4 names face body3\/import2\/face\/58, which the model before fillet4 no longer has/);
 assert.match(gone.ko,/body3\/import2\/face\/58/);
 assert.deepEqual(K.cadPathSubject(doc,'/files/0'),{en:'file file1 (bracket.step)',ko:'파일 file1(bracket.step)'});
});

test('fillet, chamfer and face edit refusals; too_large gives the largest radius in the document unit',()=>{
 const big=both(K.cadRefusal({code:'CAD_FILLET',params:{reason:'too_large',max_mm:1.84},path:'/commands/1'},doc),'too_large');
 assert.match(big.en,/Use a radius of at most 1\.84 mm\./);assert.match(big.ko,/반지름을 1\.84 mm 이하로 하세요/);
 assert.match(K.cadRefusal({code:'CAD_FILLET',params:{reason:'too_large',max_mm:1.84},path:'/commands/1'},{...doc,unit:'in'}).en,/at most 0\.0724 in\./);
 assert.match(K.cadRefusal({code:'CAD_FILLET',params:{reason:'too_large',max_mm:null},path:'/commands/1'},doc).en,/Use a smaller radius\./);
 const message='BRep blend failed at edge 12';
 for(const code of ['CAD_FILLET','CAD_CHAMFER','CAD_FACE_EDIT'])for(const reason of ['kernel','empty','disconnected']){
  const t=both(K.cadRefusal({code,params:{reason,message},path:'/commands/2'},doc),code+' '+reason);
  assert.ok(!t.en.includes(message),`${code} ${reason}: no kernel text`);assert.match(t.en,KEPT);assert.match(t.en,/^Feature offset6 /);
 }
 assert.match(K.cadRefusal({code:'CAD_FACE_EDIT',params:{reason:'kernel'},path:'/commands/2'},doc).en,/smaller distance or other faces/);
 assert.match(K.cadRefusal({code:'CAD_CHAMFER',params:{reason:'disconnected'}},doc).en,/^The bevel would leave the body in separate pieces/);
});

test('export and the worker timeout end with the model unchanged',()=>{
 const ex=both(K.cadRefusal({code:'CAD_EXPORT',params:{reason:'kernel',body:'body3',message:'x'}},doc),'export');
 assert.match(ex.en,/cannot write body3\. The model is unchanged\.$/);assert.match(ex.ko,/body3/);
 const empty=both(K.cadRefusal({code:'CAD_EXPORT',params:{reason:'empty'}},doc),'export empty');
 assert.match(empty.en,/^The model has no body to export/);assert.doesNotMatch(empty.en,KEPT);
 const slow=both(K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout'}},doc),'timeout');
 assert.match(slow.en,/did not answer in time/);assert.doesNotMatch(slow.en,KEPT);
});
