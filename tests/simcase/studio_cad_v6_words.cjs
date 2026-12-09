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
