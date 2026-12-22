// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 8: the refusals the public STEP corpus gives (NIST MBE PMI files, run through Studio) say what
// the user can do, in English and Korean, without promising features this version does not have.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});
const doc={format:'openphysics-cad',version:15,name:'Part',unit:'mm',commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:24,occurrence:[0]}],files:[]};
const R=(code,params,opts)=>K.cadRefusal({code,params,path:null},doc,opts);

test('a file with no solid says what it may hold and how to export a solid',()=>{
 const t=R('CAD_IMPORT',{reason:'empty'});
 assert.equal(t.en,'The import cannot be made: the file holds no solid. It may hold only surfaces, wires, triangle meshes or annotations; export the part from its CAD program as a solid (a B-rep solid model). The last valid model is kept.');
 assert.equal(t.ko,'가져오기를 할 수 없습니다: 파일에 솔리드가 없습니다. 곡면, 선, 삼각형 메시나 주석만 담고 있을 수 있습니다. 원래 CAD 프로그램에서 부품을 솔리드(B-rep 솔리드 모델)로 내보내세요. 마지막으로 유효한 모델을 유지합니다.');
});

test('an invalid solid names the import repair\'s reach and the way out, without the kernel message',()=>{
 const t=R('CAD_IMPORT',{reason:'invalid',checks:['smlib'],message:'SMLib check: 3 failed tests'});
 assert.match(t.en,/fails the validity check \(smlib\), and the import's repair \(gaps up to 0\.001 mm\) does not make it valid\. Export it again from its CAD program, for example with a tighter tolerance or as a single solid\./);
 assert.match(t.ko,/가져오기 복구\(0\.001 mm까지의 틈\)로도 유효해지지 않습니다\. 원래 CAD 프로그램에서 더 엄격한 허용오차나 솔리드 하나로 다시 내보내 보세요\./);
 assert.ok(!t.en.includes('SMLib check')&&!t.ko.includes('SMLib check'));
 assert.doesNotMatch(t.en,/defeatur|simplif.* in Studio/i,'no feature this version lacks');
});

test('a worker timeout gives its limit, and while meshing says so and does not promise a size that helps',()=>{
 const plain=R('CAD_WORKER',{reason:'timeout'});
 assert.equal(plain.en,'The CAD worker did not answer in time (it may take 20 s plus 3 s per MiB of file text), so the request was stopped. A large STEP file or a dense solid can take long; try a smaller file or fewer solids. The model is unchanged.');
 assert.match(plain.ko,/\(20 s에 파일 텍스트 MiB당 3 s까지\)/);
 const mesh=R('CAD_WORKER',{reason:'timeout'},{during:'mesh'});
 assert.match(mesh.en,/^The CAD worker did not answer in time while preparing the faces for meshing \(it may take 30 s plus 3 s per MiB of file text\), so meshing was stopped\./);
 assert.match(mesh.en,/a larger mesh size does not always help\. Export a simpler version of the part from its CAD program \(fewer faces\)\. The model is unchanged\.$/);
 assert.match(mesh.ko,/30 s에 파일 텍스트 MiB당 3 s까지/);assert.match(mesh.ko,/메시 크기를 키워도 늘 도움이 되지는 않습니다/);
 assert.doesNotMatch(mesh.en,/smaller file or fewer solids/);
});

test('the mesh refusals of the corpus keep their advice: a size or a tolerance to change',()=>{
 const cases=[['CAD_MESH_UNSUPPORTED',{reason:'surface',face:'body3/import2/face/234'},/Try a larger size or curve tolerance/],
  ['CAD_MESH_QUALITY',{reason:'mesher',body:'body3',stage:'recovery'},/Try a different mesh size or curve tolerance/],
  ['CAD_MESH_QUALITY',{reason:'sliver',body:'body3',min_ratio:9.9e-20},/Try a different curve tolerance or mesh size/],
  ['CAD_MESH_LIMIT',{reason:'elements',estimate:669472,limit:600000},/Use a larger size, or larger body and face mesh sizes/]];
 for(const [code,params,advice] of cases){
  const t=R(code,params,{during:'mesh'});
  assert.match(t.en,advice,code);assert.match(t.ko,/[가-힣]/,code);assert.notEqual(t.en,t.ko,code);
 }
});

test('an imported solid too large or small to measure points at its unit, not at an extrusion',()=>{
 const t=R('CAD_IMPORT',{reason:'unmeasured',body:'body3',message:'SMLib mass properties: nonpositive mass or volume'});
 assert.match(t.en,/cannot be measured.*\(about 0\.0001 mm to 1 km\)\. Its unit is probably wrong/);
 assert.match(t.ko,/단위가 잘못되었을 가능성이 큽니다/);
 for(const words of [t.en,t.ko])assert.doesNotMatch(words,/SMLib|extrusion|돌출/);
});

test('a worker that stopped is told apart from a model it could not build, and asks for a report',()=>{
 for(const opts of [undefined,{during:'mesh'}]){
  const t=R('CAD_WORKER',{reason:'stopped',exit:101},opts);
  assert.match(t.en,/^The CAD worker stopped unexpectedly before it could answer\. This is a fault in the program/);
  assert.match(t.en,/Please report it.*The model is unchanged\.$/);
  assert.match(t.ko,/예기치 않게 멈췄습니다\. 이 모델이나 파일 때문에 드러난 프로그램의 결함입니다/);
 }
 assert.match(R('CAD_WORKER',{}).en,/^The CAD worker could not build the model\./);
});

test('a STEP unit that cannot be read is not worded as an IGES scale, and the entity stays in the details',()=>{
 const t=R('CAD_IMPORT',{reason:'units',format:'step',item:24,message:'#3 has an SI prefix that does not exist'});
 assert.match(t.en,/states a length unit that cannot be read, so the size of the part is not known\. Export it again/);
 assert.match(t.ko,/길이 단위를 읽을 수 없어 부품의 크기를 알 수 없습니다/);
 for(const words of [t.en,t.ko])assert.ok(!words.includes('IGES')&&!words.includes('#3'),words);
 assert.match(R('CAD_IMPORT',{reason:'units',scale:2}).en,/IGES file's model space scale is 2/);
});

test('the listing words a missing or unreadable STEP unit and a solid outside the products',async()=>{
 const D=await import(base+'workspace-cad-import-diagnostics.mjs');
 for(const [code,severity,en,ko] of [['unit_missing','check',/read as millimetres/,/밀리미터로 읽었습니다/],
  ['unit_unreadable','blocks',/cannot be imported/,/가져올 수 없습니다/],['outside_products','check',/none of the file's products/,/어느 제품에도 속하지 않아/]]){
  const {solid,note}=D.warningNote({code,item:24,part:null,paths:[],values:{times:1},message:'the text'});
  assert.deepEqual(solid,{item:24});assert.equal(note.kind,code);assert.equal(note.severity,severity);
  assert.match(note.en,en);assert.match(note.ko,ko);assert.equal(note.text,'the text');
 }
});

test('a damaged IGES Global or Directory section is worded as a damaged file',()=>{
 const t=R('CAD_IMPORT',{reason:'read',section:'G',message:'The IGES file is damaged: ...'});
 assert.match(t.en,/the IGES file is damaged: a line of its Global section, which states its unit, is missing/);
 assert.match(t.ko,/IGES 파일이 손상되었습니다/);
 const d=R('CAD_IMPORT',{reason:'read',section:'D'});
 assert.match(d.en,/a line of its Directory section, which lists everything in the file, is missing/);assert.match(d.ko,/디렉터리 구역의 줄이 빠졌거나/);
 assert.match(R('CAD_IMPORT',{reason:'read'}).en,/the STEP reader cannot read the file/);
});

test('a closed solid whose stated unit cannot be read is listed and cannot be ticked',async()=>{
 const D=await import(base+'workspace-cad-import-diagnostics.mjs');
 const box={min:[0,0,0],max:[10,10,10]};
 const solid=(item,extra={})=>({item,occurrence:[0],name:`s${item}`,names:['part'],closed:true,faces:6,file_faces:6,
  measure:{volume:1000,area:600,bbox:box,faces:6},...extra});
 const reply={solids:[solid(24),solid(30)],issues:[{code:'unit_unreadable',item:24,message:'#3 has an SI prefix that does not exist'},
  {code:'unit_missing',item:30,message:'no unit'}]};
 const {rows}=D.diagnoseReply(reply);
 assert.deepEqual(rows.map(r=>[r.item,r.pickable,r.status,r.severity]),[[24,false,'blocked','blocks'],[30,true,'ok','check']]);
 assert.deepEqual(D.STATUS_WORDS.blocked,['✕','Cannot be imported','가져올 수 없음']);
 assert.equal(D.diagnosisSummary({rows}).importable,1);
});
