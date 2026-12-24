// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7a Studio words (cad_document_v13.md sections 2, 5, 6, 7, 8, 9 and 11): the assembly
// refusals, the constraint diagnostics with each free instance's motions, the notices of an assembly
// edit, and the paths of instances, constraints and part definitions, in English and Korean from code,
// params and path only.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});
const doc={format:'openphysics-cad',version:13,kind:'assembly',name:'Heater block',unit:'mm',next_id:9,
 parts:[{id:'partdef1',name:'Plate'},{id:'partdef2',name:'Heater'}],
 instances:[{id:'inst3',part:'partdef1'},{id:'inst4',name:'Left heater',part:'partdef2'}],
 constraints:[{id:'ac6',kind:'fixed',instance:'inst3'},{id:'ac7',kind:'mate',faces:['inst3:body3/extrude2/sketch1/end','inst4:body3/extrude2/sketch1/start']},
  {id:'ac8',kind:'concentric',faces:['inst3:body3/hole5/wall','inst4:body3/extrude2/sketch1/side/left']}],
 materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const R=(code,params={},path=null)=>K.cadRefusal({code,params,path},doc);

test('an assembly that is not fully placed: degrees of freedom with each instance\'s free motions',()=>{
 const t=both(R('CAD_ASSEMBLY_CONSTRAINTS',{degrees_of_freedom:3,free:[{instance:'inst4',degrees_of_freedom:3,motions:[
  {kind:'translation',axis:'x'},{kind:'translation',axis:'y'},{kind:'rotation',axis:'z',point_mm:[10,5,7.5]}]}],conflicting:[],redundant:[]}),'dof');
 assert.equal(t.en,'The assembly must be fully placed before it can be meshed or solved. 3 degrees of freedom left in inst4 (3 free: moving along x; moving along y; turning about the z axis through (10, 5, 7.5) mm). Add a constraint, or fix the instance where it stands.');
 assert.match(t.ko,/자유도가 3개 남았습니다: inst4\(자유도 3: x 방향 이동, y 방향 이동, \(10, 5, 7\.5\) mm를 지나는 z축 둘레 회전\)/);
 const c=R('CAD_ASSEMBLY_CONSTRAINTS',{degrees_of_freedom:0,free:[],conflicting:['ac8'],redundant:['ac9']});
 assert.match(c.en,/Conflicting: ac8; it cannot hold together with the constraints before it\. .*Redundant: ac9; the constraints before it already imply it\./);
 assert.deepEqual(K.cadAssemblyDiagnostics({degrees_of_freedom:0,free:[],conflicting:[],redundant:[]}),{en:'The assembly is fully placed.',ko:'조립체가 완전히 배치되었습니다.'});
});

test('a constraint face that does not suit its kind, named by surface',()=>{
 const m=both(R('CAD_ASSEMBLY_FACE',{constraint:'ac7',face:'inst4:body3/extrude2/sketch1/start',surface:'cylinder'}),'mate');
 assert.equal(m.en,'Face inst4:body3/extrude2/sketch1/start of ac7 is a cylinder, and a mate needs a planar face. Pick another face.');
 const c=both(R('CAD_ASSEMBLY_FACE',{constraint:'ac8',face:'inst3:body3/hole5/wall',surface:'plane'}),'concentric');
 assert.match(c.en,/is planar, and a concentric constraint needs a cylinder or a cone/);
 for(const [s,w] of [['cone','a cone'],['sphere','a sphere'],['torus','a torus'],['other','a free-form surface']])
  assert.match(R('CAD_ASSEMBLY_FACE',{constraint:'ac7',face:'f',surface:s}).en,new RegExp(`^Face f of ac7 is ${w}, and a mate needs a planar face`),s);
});

test('stored placements, limits, and what an assembly item is used by',()=>{
 const r=both(R('CAD_ASSEMBLY_PLACEMENT',{reason:'residual',constraint:'ac7',residual_mm:0.00123456,residual_deg:0}),'residual');
 assert.equal(r.en,'The stored placements do not satisfy ac7 (off by 0.00123 mm, 0°). Solve the assembly again before running.');
 assert.match(both(R('CAD_ASSEMBLY_PLACEMENT',{reason:'contact',constraint:'ac7',faces:['inst3:a','inst4:b']}),'contact').en,/^The faces of ac7 \(inst3:a, inst4:b\) are not found touching/);
 assert.equal(both(R('CAD_ASSEMBLY_LIMIT',{reason:'bodies',count:260,limit:256}),'limit').en,'The assembly has too many bodies over all instances (260, limit 256).');
 assert.match(R('CAD_ASSEMBLY_LIMIT',{reason:'instances',count:65,limit:64}).ko,/인스턴스이\(가\) 너무 많습니다\(65개, 한도 64개\)/);
 assert.match(both(R('CAD_FEATURE_IN_USE',{part:'partdef2',dependents:['inst4']},'/parts/1'),'part').en,/^Part partdef2 is used by inst4\. Delete or change it first\./);
 assert.match(both(R('CAD_FEATURE_IN_USE',{instance:'inst4',dependents:['ac7','bc12']},'/instances/1'),'instance').en,/^Instance inst4 is used by ac7, bc12\. Delete or change them first\./);
});

test('overlap and thin contact between instances',()=>{
 const o=both(R('CAD_MESH_UNSUPPORTED',{reason:'overlap',bodies:['inst3:body3','inst4:body3'],instances:['inst3','inst4']}),'overlap');
 assert.match(o.en,/the volumes of inst3:body3, inst4:body3 overlap\. Move instance inst3, inst4 apart, or change their constraints/);
 assert.match(R('CAD_MESH_UNSUPPORTED',{reason:'overlap',bodies:['body3','body5']}).en,/Join, cut or move them/,'a part document as before');
 assert.match(both(R('CAD_MESH_UNSUPPORTED',{reason:'contact',bodies:['inst3:body3','inst4:body3']}),'thin').en,/press into each other by a hair/);
 assert.match(R('CAD_MESH_UNSUPPORTED',{reason:'contact',bodies:['body3','body5']}).en,/contact area of body3, body5 cannot be computed/,'as before');
});

test('free-form faces in contact that are not one surface: by how much, in a part and in an assembly',()=>{
 for(const bodies of [['body3','body13'],['inst3:body3','inst4:body3']]){
  const d=both(R('CAD_MESH_UNSUPPORTED',{reason:'contact',bodies,cause:'distance',distance_mm:2.1413561751134777e-8,limit_mm:1.4282856857085701e-8,faces:['a','b']}),'distance');
  assert.match(d.en,/touch on free-form faces that do not match: they lie up to 2\.1e-8 mm apart, and only up to 1\.4e-8 mm can be meshed\./);
  assert.match(d.ko,/최대 2\.1e-8 mm 떨어져 있는데, 1\.4e-8 mm까지만/);
  const a=both(R('CAD_MESH_UNSUPPORTED',{reason:'contact',bodies,cause:'area',areas_mm2:[56.593542450894915,56.5]}),'area');
  const m=both(R('CAD_MESH_UNSUPPORTED',{reason:'contact',bodies,cause:'rim',distance_mm:0.000412}),'rim');
  assert.match(m.en,/edge is not one line on both: the two run up to 0\.00041 mm apart/);
  assert.match(m.ko,/최대 0\.00041 mm 떨어져/);
  assert.match(a.en,/measures 56\.5935425 mm² on one and 56\.5 mm² on the other/);
 }
});

test('a contact the kernel cannot find, or on a loosely fitted torus: what to do',()=>{
 for(const bodies of [['body3','body24'],['inst3:body3','inst4:body3']]){
  const k=both(R('CAD_MESH_UNSUPPORTED',{reason:'contact',bodies,cause:'kernel'}),'kernel');
  assert.match(k.en,/failed to find where their faces meet\. If one of them was cut to fit round the other, make it with Enclosure/);
  assert.match(k.ko,/외곽 영역으로 만드세요/);
  const t=both(R('CAD_MESH_UNSUPPORTED',{reason:'contact',bodies,cause:'loose_torus',face:'body3/import2/face/2893',distance_mm:0.13081,tolerance_mm:0.1}),'loose_torus');
  assert.match(t.en,/touch on face body3\/import2\/face\/2893, .*up to 0\.13 mm off it.*curve tolerance \(0\.1 mm\).*a little above 0\.13 mm/);
  assert.match(t.ko,/최대 0\.13 mm 벗어나.*0\.13 mm보다 조금 크게/);
 }
});

test('paths of instances, constraints and part definitions; the notice of an edit',()=>{
 assert.deepEqual(K.cadPathSubject(doc,'/instances/1/placement/rotation/angle'),{en:'instance inst4 (Left heater)',ko:'인스턴스 inst4(Left heater)'});
 assert.deepEqual(K.cadPathSubject(doc,'/constraints/1/faces'),{en:'assembly constraint ac7',ko:'조립 구속 ac7'});
 assert.deepEqual(K.cadPathSubject(doc,'/parts/0'),{en:'part partdef1 (Plate)',ko:'부품 partdef1(Plate)'});
 assert.match(R('CAD_SCHEMA',{},'/instances/1/placement/rotation/angle').en,/\(instance inst4 \(Left heater\)\)/);
 const n=K.cadAssemblyNotice({instances:['inst3','inst5'],bodies:['inst4:body7'],unresolved:['inst4:body3/extrude2/sketch1/end'],
  contacts:{appeared:[['inst3:body3','inst4:body3']],lost:[['inst4:body3','inst5:body3']]}});
 assert.equal(n.en,'The part edit changed instance inst3, inst5. Body settings dropped: inst4:body7. Faces to confirm: inst4:body3/extrude2/sketch1/end; nothing meshes until each is resolved. New contacts (bonded): inst3:body3 · inst4:body3. No longer touching: inst4:body3 · inst5:body3.');
 assert.match(n.ko,/새 접촉\(접합\): inst3:body3 · inst4:body3/);
 assert.equal(K.cadAssemblyNotice({}),null);assert.equal(K.cadAssemblyNotice(null),null);
});

test('no STEP export of an assembly: refused before any request, in both languages',async()=>{
 const t=both(R('CAD_EXPORT',{reason:'assembly'},'/kind'),'assembly');
 assert.match(t.en,/^An assembly cannot be exported to STEP in this version\. Export each part from a part document of its own/);
 const I=await import(base+'workspace-cad-import.mjs');
 const said=[],asked=[];
 await I.exportStepFile(doc,{request:async(...a)=>{asked.push(a);return {ok:true,text:''};},save:()=>said.push('saved'),say:w=>said.push(w),refusal:r=>K.cadRefusal(r,doc)});
 assert.deepEqual(asked,[],'no request is sent');
 assert.equal(said.length,1);assert.match(said[0].en,/^An assembly cannot be exported to STEP/);
 // the export of version 7 keeps its words
 assert.match(R('CAD_EXPORT',{reason:'empty'}).en,/no body to export to STEP/);
 // the server's sentence of the same refusal (cad_replay.step_export) reads in Korean as Studio's own
 assert.equal(K.korean(t.en),t.ko);
 assert.equal(K.korean('An assembly is not exported as STEP in this version.'),'이 버전에서는 조립체를 STEP으로 내보내지 않습니다.');
});
