// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 4 Studio words (cad_document_v6.md sections 3, 6, 7, 8, 9 and 10): every new or changed
// refusal and the feature edit notice, in English and Korean, built from code, params and path only.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});

const doc={format:'openphysics-cad',version:6,name:'Two-layer wall',unit:'mm',next_id:12,workplanes:[],commands:[],
 materials:[{id:'mat8',name:'Steel',thermal_conductivity:45},{id:'mat9',name:'Insulation',thermal_conductivity:0.04}],
 bodies:[{body:'body3',material:'mat8'},{body:'body7',material:'mat9',mesh_size:1}],interfaces:[{bodies:['body3','body7'],state:'separated'}],
 conditions:[{id:'bc10',kind:'fixed_temperature',kelvin:400,faces:['body3/extrude2/sketch1/start'],unresolved:[]}]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const names=(t,ids,what)=>{for(const id of ids){assert.ok(t.en.includes(id),`${what} EN names ${id}: ${t.en}`);assert.ok(t.ko.includes(id),`${what} KO names ${id}: ${t.ko}`);}};

test('every new and changed version 6 refusal has words in both languages naming its params',()=>{
 const cases=[
  [{code:'CAD_MESH_UNSUPPORTED',params:{reason:'overlap',bodies:['body3','body7']}},['body3','body7']],
  [{code:'CAD_MESH_UNSUPPORTED',params:{reason:'contact',bodies:['body3','body7']}},['body3','body7']],
  [{code:'CAD_MESH_UNSUPPORTED',params:{reason:'surface',face:'body3/hole4/sketch3/wall/p5'}},['body3/hole4/sketch3/wall/p5']],
  [{code:'CAD_MESH_QUALITY',params:{reason:'area',body:'body3',face:'body3/extrude2/sketch1/end'}},['body3','body3/extrude2/sketch1/end']],
  [{code:'CAD_MESH_QUALITY',params:{reason:'orientation',body:'body7'}},['body7']],
  [{code:'CAD_MESH_LIMIT',params:{}},[]],
  [{code:'CAD_MATERIAL_MISSING',params:{body:'body7'}},['body7']],
  [{code:'CAD_CONDITION_INTERFACE',params:{face:'body3/extrude2/sketch1/end'}},['body3/extrude2/sketch1/end']],
  [{code:'CAD_CONDITION_CONFLICT',params:{faces:['body3/extrude2/sketch1/start','body3/extrude2/sketch1/side/left']}},['body3/extrude2/sketch1/start','body3/extrude2/sketch1/side/left']],
  [{code:'CAD_HEAT_ANCHOR',params:{bodies:['body7']}},['body7']],
  [{code:'CAD_CONDITION_OVERLAP',params:{face:'body7/extrude6/sketch4/end',condition:'bc11',kind:'convection'}},['body7/extrude6/sketch4/end','bc11']],
  [{code:'CAD_FEATURE_IN_USE',params:{material:'mat9',dependents:['body7']},path:'/materials/1'},['mat9','Insulation','body7']],
 ];
 for(const [refusal,ids] of cases)names(both(K.cadRefusal(refusal,doc),refusal.code),ids,refusal.code+' '+(refusal.params.reason??''));
 // the condition kind is worded, not echoed
 const overlap=K.cadRefusal(cases[10][0],doc);assert.match(overlap.en,/convection condition/);assert.match(overlap.ko,/대류 조건/);
 // a stage 4 meshing refusal is not a model error and says so; it does not claim a version limit
 const mesh=K.cadRefusal(cases[0][0],doc);assert.match(mesh.en,/cannot be meshed/);assert.doesNotMatch(mesh.en,/in this version|last valid model/);
 // a face without a reference is named by its body
 const unnamed=K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{reason:'surface',face:'?body3/4'}},doc);
 assert.match(unnamed.en,/a face without a name on body3/);assert.match(unnamed.ko,/body3의 이름 없는 면/);
 // the version 5 reasons still read
 assert.match(K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{reason:'curved'}}).en,/not planar/);
 // CAD_HEAT_ANCHOR without bodies keeps the version 4 sentence
 assert.match(K.cadRefusal({code:'CAD_HEAT_ANCHOR'}).en,/fixed temperature or convection/);
 // a version 4 overlap (no kind) keeps its words
 assert.match(K.cadRefusal({code:'CAD_CONDITION_OVERLAP',params:{face:'f',condition:'bc2'}}).en,/belongs to condition bc2/);
});

test('an out-of-range physical value names its field and range; paths name materials, bodies and interfaces',()=>{
 for(const [path,en,ko,range] of [['/materials/0/thermal_conductivity','thermal conductivity','열전도율','100,000'],['/bodies/1/heat_source_density','heat source density','열원 밀도','10¹²'],
   ['/conditions/0/coefficient','convection coefficient','대류 계수','1,000,000'],['/conditions/0/flux','heat flux','열유속','10⁹'],['/conditions/0/kelvin','temperature','온도','2,000'],
   ['/bodies/1/mesh_size','mesh size','메시 크기','0.00001']]){
  const t=both(K.cadRefusal({code:'CAD_RANGE',path},doc),path);
  assert.ok(t.en.includes(en)&&t.en.includes(range),t.en);assert.ok(t.ko.includes(ko)&&t.ko.includes(range),t.ko);
 }
 assert.deepEqual(K.cadPathSubject(doc,'/materials/1/name'),{en:'material mat9 (Insulation)',ko:'재료 mat9(Insulation)'});
 assert.deepEqual(K.cadPathSubject(doc,'/bodies/1'),{en:'the settings of body7',ko:'body7의 설정'});
 assert.deepEqual(K.cadPathSubject(doc,'/interfaces/0'),{en:'the interface of body3 and body7',ko:'body3·body7 경계면'});
 assert.deepEqual(K.cadPathSubject(doc,'/conditions/0/faces/0'),{en:'condition bc10',ko:'조건 bc10'});
 // a length out of range keeps the version 5 sentence
 assert.match(K.cadRefusal({code:'CAD_RANGE',path:'/commands/1/depth'}).en,/lengths 0.00001/);
});

test('the notice of a feature edit that removed body entries names each body and its material',()=>{
 const t=both(K.cadRemovedNotice([{body:'body7',material:'mat9',mesh_size:1},{body:'body3',heat_source_density:5}],doc),'notice');
 assert.match(t.en,/body7 \(material Insulation, mat9\)/);assert.match(t.ko,/body7\(재료 Insulation, mat9\)/);
 assert.match(t.en,/body3/);assert.match(t.en,/Undo restores them/);assert.doesNotMatch(t.en,/refused|last valid/);
 assert.equal(K.cadRemovedNotice([],doc),null);assert.equal(K.cadRemovedNotice(undefined,doc),null);
 assert.deepEqual(Object.keys(K.CONDITION_KINDS),['fixed_temperature','convection','heat_flux','mesh_size']);
});

test('the notice after Replace names each face and the condition and kind it left',()=>{
 const t=both(K.cadReplaceNotice([{face:'body3/extrude2/sketch1/start',condition:'bc10',kind:'fixed_temperature'},
  {face:'body7/extrude6/sketch4/end',condition:'bc11',kind:'convection'}]),'replace notice');
 assert.match(t.en,/body3\/extrude2\/sketch1\/start from bc10 \(fixed temperature\), body7\/extrude6\/sketch4\/end from bc11 \(convection\)/);
 assert.match(t.ko,/bc10\(고정 온도\)/);assert.match(t.ko,/bc11\(대류\)/);assert.match(t.en,/Undo puts them back/);
 assert.match(K.cadReplaceNotice([{face:'f',condition:'bc1',kind:'heat_flux'}]).en,/this face .* \(heat flux\)\. Undo puts it back/);
 assert.equal(K.cadReplaceNotice([]),null);
});

test('a server refusal is worded from its code and params for a version 6 document or a stage 4 code',async()=>{
 const {refusalError}=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-mesh.mjs');
 const en=(a)=>a,ko=(a,b)=>b,v5={version:5,commands:[]};
 const interfaceReply={ok:false,code:'CAD_CONDITION_INTERFACE',params:{face:'body3/extrude2/sketch1/end',condition:'bc10'},
  refused:'Face body3/extrude2/sketch1/end lies wholly in a contact between bodies; a thermal condition needs an exposed face.'};
 assert.match(refusalError(interfaceReply,v5,'x',en).message,/^Face body3\/extrude2\/sketch1\/end is covered by a touching body/);
 assert.match(refusalError(interfaceReply,v5,'x',ko).message,/맞닿은 바디에 덮여/);
 assert.equal(refusalError({ok:false,code:'CAD_MATERIAL_MISSING',params:{body:'body7'}},{...doc,version:6},'x',en).code,'CAD_MATERIAL_MISSING');
 // a version 5 document keeps the server's sentence for a code of earlier stages
 assert.equal(refusalError({ok:false,code:'CAD_MESH_LIMIT',refused:'Estimated tetrahedron count exceeds the Studio limit.'},v5,'x',en).message,
  'Estimated tetrahedron count exceeds the Studio limit.');
 assert.equal(refusalError({ok:false},v5,'Meshing failed.',en).message,'Meshing failed.');
});

test('a mesher failure on a valid model is worded from its stage and body',()=>{
 const t=both(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'mesher',stage:'recovery',body:'body3'}},doc),'mesher');
 assert.equal(t.en,'The mesher could not build body3 (boundary recovery step). Try a different mesh size or curve tolerance; the model is unchanged.');
 assert.equal(t.ko,'메시 생성기가 body3의 메시를 만들지 못했습니다(경계 복원 단계). 메시 크기나 곡선 허용오차를 바꿔 보세요. 모델은 바뀌지 않았습니다.');
 assert.match(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'mesher',stage:'insertion'}},doc).en,/^The mesher could not build the volume mesh \(point insertion step\)\./);
 assert.match(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'mesher',stage:'rounding'}},doc).ko,/\(반올림 단계\)/);
 // Studio's own defects: no size advice, a request to report
 for(const stage of ['plc','regions','internal']){
  const d=both(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'mesher',stage,body:'body3'}},doc),stage);
  assert.equal(d.en,`body3 could not be meshed because of an internal error (${stage}). Please report it; the model is unchanged.`);
  assert.doesNotMatch(d.en+d.ko,/size|tolerance|크기|허용오차/);assert.match(d.ko,/알려 주세요/);
 }
 assert.match(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'mesher',stage:'plc'}},doc).en,/^The model could not be meshed because of an internal error \(plc\)/);
 assert.match(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'mesher',stage:'sliver'}},doc).en,/internal error \(sliver\)\. Please report it/,'an unknown stage is reported, not worked around');
});

test('a mesh of nearly flat tetrahedra and a failed heat balance suggest another tolerance or size',()=>{
 const sliver=both(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'sliver',body:'body3',min_ratio:3.14e-17}},doc),'sliver');
 assert.equal(sliver.en,'The volume mesh of body3 has nearly flat tetrahedra (smallest relative volume 3.1e-17), so its solution cannot be trusted. Try a different curve tolerance or mesh size; the model is unchanged.');
 assert.equal(sliver.ko,'body3의 체적 메시에 거의 납작한 사면체가 있어(가장 작은 상대 부피 3.1e-17) 해석을 믿을 수 없습니다. 곡선 허용오차나 메시 크기를 바꿔 보세요. 모델은 바뀌지 않았습니다.');
 assert.match(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'sliver'}},doc).en,/^The volume mesh has nearly flat tetrahedra, so/);
 // rounding can give 0 or a tiny negative value: shown as about 0, never a signed number
 for(const r of [0,-2e-20]){
  const z=both(K.cadRefusal({code:'CAD_MESH_QUALITY',params:{reason:'sliver',body:'body3',min_ratio:r}},doc),'sliver '+r);
  assert.match(z.en,/\(smallest relative volume about 0\), so/);assert.match(z.ko,/\(가장 작은 상대 부피 약 0\) 해석을/);
  assert.doesNotMatch(z.en+z.ko,/-|e0/);
 }
 const balance=both(K.cadRefusal({code:'CAD_HEAT',params:{reason:'balance',error_rel:0.0123}},doc),'balance');
 assert.equal(balance.en,'The solution failed its heat balance check (error 1.2 %). Try a different curve tolerance or mesh size; the model is unchanged.');
 assert.equal(balance.ko,'해의 열수지 검사를 통과하지 못했습니다(오차 1.2 %). 곡선 허용오차나 메시 크기를 바꿔 보세요. 모델은 바뀌지 않았습니다.');
 assert.match(K.cadRefusal({code:'CAD_HEAT',params:{reason:'balance',error_rel:3.2e-9}},doc).en,/\(error 3\.2e-7 %\)/,'a value just above the 1e-10 threshold');
 assert.equal(K.cadRefusal({code:'CAD_HEAT',params:{reason:'timeout'}},doc),null,'another CAD_HEAT reason keeps the server sentence');
});
