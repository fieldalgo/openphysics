// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5a STEP import in Studio (cad_document_v7.md sections 3, 4 and 9): strict decoding of the
// chosen bytes, the 10 MiB files limit, the solid list of a --step-list fixture, the name of a new
// model and of an export, and what repair did.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let I;
test.before(async()=>{I=await import(base+'workspace-cad-import.mjs');});
const bytes=s=>new TextEncoder().encode(s);
const refused=(f,reason)=>assert.throws(f,e=>e.code==='CAD_IMPORT'&&e.params.reason===reason);

test('a file decodes strictly: BOM and CR kept, invalid UTF-8 and control characters refused',()=>{
 const text='\uFEFFISO-10303-21;\r\nHEADER;\tFILE_NAME(\'b\');\r\nENDSEC;\r\n';
 assert.equal(I.decodeStepFile(bytes(text)),text,'unchanged, with its byte order mark and carriage returns');
 assert.equal(I.decodeStepFile(bytes('DEL \u007f and C1 \u0085 pass')),'DEL \u007f and C1 \u0085 pass');
 refused(()=>I.decodeStepFile(Uint8Array.from([0x49,0x53,0xC3,0x28])),'encoding');
 refused(()=>I.decodeStepFile(Uint8Array.from([0xED,0xA0,0x80])),'encoding');
 for(const c of ['\u0000','\u0007','\u000B','\u000C','\u001B','\u001F'])refused(()=>I.decodeStepFile(bytes('A'+c+'B')),'encoding');
 assert.equal(I.utf8Bytes('é\r\n'),4);
});

test('the files of a model hold at most 10 MiB together; a file already held adds nothing',()=>{
 const doc={files:[{id:'file1',sha256:'a'.repeat(64),bytes:6*1048576}]};
 I.checkFilesLimit(doc,4*1048576);
 assert.throws(()=>I.checkFilesLimit(doc,4*1048576+1),e=>e.code==='CAD_IMPORT'&&e.params.reason==='size'&&e.params.bytes===10485761&&e.params.limit===10485760);
 I.checkFilesLimit(doc,9*1048576,'a'.repeat(64));
 I.checkFilesLimit({files:[]},10485760);
});

const list={schema:'AP242',system:'Writer 3',warnings:['unit assumed mm'],solids:[
 {item:187,occurrence:[0,1],names:['Assembly','Bracket'],name:'Bracket',closed:true,faces:112,volume_mm3:12345.678912,area_mm2:4321.5,
  bbox_mm:{min:[0,0,0],max:[40,20,10.5]},validation:{volume_mm3:12345,area_mm2:4300}},
 {item:187,occurrence:[0,2],names:['Assembly','Bracket'],name:'Bracket',closed:true,faces:112,volume_mm3:12345.678912,area_mm2:4321.5,bbox_mm:{min:[50,0,0],max:[90,20,10.5]}},
 {item:402,occurrence:[],names:[],name:'Skin',closed:false,faces:8,volume_mm3:null,area_mm2:90,bbox_mm:{min:[0,0,0],max:[1,1,0]}}]};

test('the solid list: one row per placed solid, measures, validation differences, only closed ones picked',()=>{
 const rows=I.solidRows(list);
 assert.deepEqual(rows.map(r=>[r.key,r.pickable]),[['187@0.1',true],['187@0.2',true],['402@',false]],'one part placed twice is two rows');
 assert.deepEqual(rows[0].size_mm,[40,20,10.5]);assert.equal(rows[0].volume_mm3,12345.7);assert.deepEqual(rows[0].path,['Assembly','Bracket']);
 assert.equal(rows[0].validation.volume_diff,0.0000550);assert.equal(rows[0].validation.area_diff,0.005);
 assert.equal(rows[1].validation,null);
 assert.deepEqual(I.pickedSelections(rows,new Set(['187@0.2','402@','187@0.1'])),[{item:187,occurrence:[0,1]},{item:187,occurrence:[0,2]}],
  'in the order listed; an open solid is never picked');
});

test('a new model is named after the file; an export after the model; repair lines',()=>{
 assert.equal(I.modelNameOf('C:\\parts\\bracket v2.step'),'bracket v2');assert.equal(I.modelNameOf('mount.stp'),'mount');
 assert.equal(I.modelNameOf('.step'),'.step');assert.equal(I.modelNameOf('noext'),'noext');
 assert.equal(I.exportFileName({name:'Bracket: rev A'}),'Bracket_ rev A.step');assert.equal(I.exportFileName({}),'model.step');
 assert.deepEqual(I.repairLines(null),[]);
 assert.deepEqual(I.repairLines({rebuilt:0,sewn:3,healed:['f1','f2'],largest_gap_mm:0.000812}).map(l=>l.en),['Sewn edges: 3','Healed items: 2','Largest gap closed: 0.000812 mm']);
});
