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

// a --step-list reply as worker protocol 6 gives it (B, claude/cad5-worker 1f1ceaf), at protocol 7
const measure=(min,max,volume,area)=>({volume,area,centroid:[0,0,0],bbox:{min,max},faces:112,edges:300,vertices:190,shells:1,merged:{},measured_by:'smlib'});
const list={ok:true,protocol:8,kernel_commit:'021f715',schema:'AP242',system:'Writer 3',warnings:['solid 187: the file states a volume 0.4 % from the measured one'],solids:[
 {item:187,occurrence:[0,1],names:['Assembly','Bracket'],name:'Bracket',closed:true,faces:112,file_faces:112,measure:measure([0,0,0],[40,20,10.5],12345.678912,4321.5),validation:null},
 {item:187,occurrence:[0,2],names:['Assembly','Bracket'],name:'Bracket',closed:true,faces:112,file_faces:112,measure:measure([50,0,0],[90,20,10.5],12345.678912,4321.5),validation:null},
 {item:402,occurrence:[],names:[],name:'Skin',closed:false,faces:8,file_faces:9,measure:null,validation:null}]};

test('the solid list: one row per placed solid, measures in mm, only closed ones picked; warnings in the header',()=>{
 const rows=I.solidRows(list);
 assert.deepEqual(rows.map(r=>[r.key,r.pickable,r.measured]),[['187@0.1',true,true],['187@0.2',true,true],['402@',false,false]],'one part placed twice is two rows');
 assert.deepEqual(rows[0].size_mm,[40,20,10.5]);assert.equal(rows[0].volume_mm3,12345.7);assert.equal(rows[0].area_mm2,4321.5);
 assert.deepEqual(rows[0].path,['Assembly','Bracket']);assert.deepEqual([rows[2].faces,rows[2].file_faces,rows[2].volume_mm3],[8,9,null]);
 assert.deepEqual(I.listHeader(list),{schema:'AP242',system:'Writer 3',warnings:['solid 187: the file states a volume 0.4 % from the measured one']});
 assert.deepEqual(I.pickedSelections(rows,new Set(['187@0.2','402@','187@0.1'])),[{item:187,occurrence:[0,1],name:'Bracket'},{item:187,occurrence:[0,2],name:'Bracket'}],
  'in the order listed; an open solid is never picked');
});

test('a new model is named after the file; an export after the model; repair lines',()=>{
 assert.equal(I.modelNameOf('C:\\parts\\bracket v2.step'),'bracket v2');assert.equal(I.modelNameOf('mount.stp'),'mount');
 assert.equal(I.modelNameOf('.step'),'.step');assert.equal(I.modelNameOf('noext'),'noext');
 assert.equal(I.exportFileName({name:'Bracket: rev A'}),'Bracket_ rev A.step');assert.equal(I.exportFileName({}),'model.step');
 assert.deepEqual(I.repairLines(null),[]);
 // B's example: a vertex 4.3e-4 mm off its edges
 assert.deepEqual(I.repairLines({rebuilt:0,refused:0,sewn:0,healed:false,moved_vertices:1,grown_vertices:1,grown_edges:0,largest_gap_mm:0.000433}).map(l=>l.en),
  ['Vertices moved onto their curves: 1','Vertex tolerances grown: 1','Largest gap closed: 0.000433 mm']);
 assert.deepEqual(I.repairLines({rebuilt:2,refused:0,sewn:5,healed:true,moved_vertices:0,grown_vertices:0,grown_edges:3,largest_gap_mm:null}).map(l=>l.ko),
  ['허용오차 규모의 결함을 먼저 고침','다시 만든 면: 2','꿰맨 열린 모서리 쌍: 5','허용오차를 늘린 모서리: 3']);
});

test('a finished import says which bodies it made, in a new model or the open one',()=>{
 const imp=(id,body)=>({op:'import',id,file:'file1',body,item:168,occurrence:[0]});
 const made={name:'two_solids',commands:[imp('import2','body3'),imp('import4','body5')]};
 assert.deepEqual(I.importNotice('two_solids.step',null,made),{
  en:'Imported 2 solids from two_solids.step into the new model two_solids: body3, body5. Each solid is one body; the file is kept in the model.',
  ko:'two_solids.step에서 솔리드 2개를 가져와 새 모델 two_solids을(를) 만들었습니다: body3, body5. 솔리드마다 바디 하나이고, 파일은 모델 안에 보관됩니다.'});
 const more={...made,commands:[...made.commands,{op:'sketch',id:'sketch6'},imp('import7','body8')]};
 assert.deepEqual(I.importNotice('box_mm.step',made,more),{
  en:'Imported 1 solid from box_mm.step into two_solids: body8. Each solid is one body; the file is kept in the model.',
  ko:'box_mm.step에서 솔리드 1개를 two_solids(으)로 가져왔습니다: body8. 솔리드마다 바디 하나이고, 파일은 모델 안에 보관됩니다.'});
});

test('an open solid shows no volume and says why it cannot be imported',()=>{
 const rows=I.solidRows({solids:[
  {item:156,occurrence:[0],names:['box'],name:'box',closed:false,faces:5,file_faces:5,measure:{volume:0,area:500,bbox:{min:[0,0,0],max:[20,10,5]}},validation:null},
  {item:402,occurrence:[],names:[],name:'Skin',closed:false,faces:8,file_faces:9,measure:null,validation:null},
  {item:168,occurrence:[0],names:['part'],name:'box',closed:true,faces:6,file_faces:6,measure:{volume:1000,area:700,bbox:{min:[0,0,0],max:[20,10,5]}},validation:null}]});
 assert.deepEqual(rows.map(I.shownVolume),[null,null,1000]);
 assert.deepEqual(I.openShellLine(rows[0]),{en:'Open shell: its faces do not close, so it has no inside and no volume, and cannot be imported.',
  ko:'열린 셸: 면이 닫히지 않아 안쪽도 부피도 없으므로 가져올 수 없습니다.'});
 assert.deepEqual(I.openShellLine(rows[1]),{en:'Open shell: its faces do not close, so it has no inside and no volume, and cannot be imported. 8 of its 9 faces were read.',
  ko:'열린 셸: 면이 닫히지 않아 안쪽도 부피도 없으므로 가져올 수 없습니다. 면 9개 중 8개를 읽었습니다.'});
 assert.equal(I.openShellLine(rows[2]),null);
});
