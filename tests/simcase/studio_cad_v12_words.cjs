// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6c Studio words (cad_document_v12.md sections 5, 7, 8, 9, 10 and 11): every new refusal in
// English and Korean, built from code, params and path only.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});

const doc={format:'openphysics-cad',version:12,name:'Busbar',unit:'mm',next_id:9,files:[],workplanes:[],
 commands:[{op:'sketch',id:'sketch1'},{op:'extrude',id:'extrude2',depth:5}],
 materials:[{id:'mat4',name:'Copper',thermal_conductivity:390,electrical_conductivity:5.8e7}],bodies:[{body:'body3',material:'mat4'}],interfaces:[],
 conditions:[{id:'bc5',kind:'potential',volts:0.01,faces:[],unresolved:[]}],
 studies:[{id:'study7',name:'Resistance',kind:'electric'},
  {id:'study8',name:'Length sweep',kind:'sweep',study:'study7',parameter:{kind:'dimension',sketch:'sketch1',constraint:'length'},values:[10,20,40,80]},
  {id:'study9',name:'Conductivity',kind:'sweep',study:'study7',parameter:{kind:'material',material:'mat4',key:'electrical_conductivity'},values:[1e7,2e10]}]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const R=(code,params={},path=null)=>K.cadRefusal({code,params,path},doc);

test('every comparison and export reason has words',()=>{
 // a kind refusal compares nothing; a mesh or maps refusal still compares the summaries, so its headline
 // names the field maps
 const kind=both(R('CAD_COMPARE',{reason:'kind'}),'kind');
 assert.equal(kind.en,'These two runs cannot be compared: they are not runs of the same kind of study.');
 assert.equal(kind.ko,'이 두 실행은 비교할 수 없습니다: 같은 종류 스터디의 실행이 아닙니다.');
 const mesh=both(R('CAD_COMPARE',{reason:'mesh'}),'mesh');
 assert.equal(mesh.en,'The field maps of these two runs cannot be compared: their meshes differ, so only their summaries compare; the field maps need the same mesh.');
 assert.equal(mesh.ko,'이 두 실행의 장 지도는 비교할 수 없습니다: 메시가 달라 요약만 비교할 수 있습니다. 장 지도는 같은 메시가 필요합니다.');
 const maps=both(R('CAD_COMPARE',{reason:'maps'}),'maps');
 assert.equal(maps.en,'The field maps of these two runs cannot be compared: one of them keeps no field maps, so only their summaries compare.');
 assert.equal(maps.ko,'이 두 실행의 장 지도는 비교할 수 없습니다: 한쪽이 장 지도를 담지 않아 요약만 비교할 수 있습니다.');
 assert.match(both(R('CAD_EXPORT',{reason:'meshio'}),'meshio').en,/simcase\[export\] \(meshio\), which is not installed on the server/);
 assert.match(both(R('CAD_EXPORT',{reason:'maps'}),'maps').en,/keeps no field maps/);
 // the STEP export of version 7 keeps its words
 assert.match(R('CAD_EXPORT',{reason:'empty'}).en,/no body to export to STEP/);
 const name=both(R('CAD_EXPORT',{reason:'name',name:'body3/"x"'}),'name');
 assert.match(name.en,/^The mesh cannot be exported: the name "body3\/\\"x\\"" is longer than 128 bytes/);
});

test('the memory limits before and after meshing, in MB',()=>{
 assert.match(both(R('CAD_MESH_LIMIT',{reason:'memory',estimate:5300.4,limit:4096}),'mesh').en,/more memory than the server allows for one run \(about 5,300 MB, limit 4,096 MB\)/);
 assert.match(R('CAD_MESH_LIMIT',{reason:'memory'}).en,/^Solving this model would need more memory than the server allows for one run\. /);
 assert.match(both(R('CAD_RESULT_LIMIT',{reason:'memory',values:5000,limit:4096}),'result').en,/^The mesh is made, but solving it would need more memory .+ \(5,000 MB, limit 4,096 MB\)/);
 // the earlier reasons keep their words
 assert.match(R('CAD_MESH_LIMIT',{reason:'elements',estimate:2e6,limit:1e6}).en,/element limit/);
 assert.match(R('CAD_RESULT_LIMIT',{reason:'record',values:6e6,limit:5e6}).en,/saved temperature fields/);
});

test('what a sweep names cannot be deleted; the sweep is named',()=>{
 const t=both(R('CAD_FEATURE_IN_USE',{dimension:'sketch1/length',dependents:['study8']},'/commands/0/constraints/0'),'dimension');
 assert.equal(t.en,'Dimension sketch1/length is what sweep study8 varies or runs. Change or delete that sweep first. The last valid model is kept.');
 assert.match(both(R('CAD_FEATURE_IN_USE',{study:'study7',dependents:['study8','study9']},'/studies/0'),'study').en,/^Study study7 is what sweep study8, study9 vary or run\. Change or delete those sweeps first\./);
 assert.match(R('CAD_FEATURE_IN_USE',{material:'mat4',dependents:['study9']},'/materials/0').en,/^Material mat4 is what sweep study9 varies/);
 assert.match(R('CAD_FEATURE_IN_USE',{body:'body3',dependents:['study9']},'/bodies/0').en,/^The settings of body3 is what sweep/);
 assert.match(R('CAD_FEATURE_IN_USE',{condition:'bc5',dependents:['study9']},'/conditions/0').ko,/^조건 bc5은\(는\) 훑기 study9/);
 // version 6 and 11 words stay when the dependents are not sweeps
 assert.match(R('CAD_FEATURE_IN_USE',{material:'mat4',dependents:['body3']},'/materials/0').en,/^Material mat4 \(Copper\) is assigned to body3/);
});

test('a sweep\'s study, parameter and values',()=>{
 assert.match(both(R('CAD_ID_UNKNOWN',{},'/studies/1/study'),'study').en,/^The study that study study8 \(Length sweep\) runs does not exist\./);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/1/study'),'sweep of sweep').en,/^Study study8 \(Length sweep\) cannot run another sweep\./);
 assert.match(both(R('CAD_ID_UNKNOWN',{},'/studies/1/parameter/constraint'),'parameter').en,/^The constraint that study study8 \(Length sweep\) varies does not exist in the model/);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/2/parameter/key'),'key').en,/names a parameter that its target does not have/);
 const range=both(R('CAD_RANGE',{},'/studies/2/values/1'),'range');
 assert.equal(range.en,'Value 2 (20000000000) of study study9 (Conductivity) is outside the range of the electrical conductivity: (0, 10⁹] S/m. The last valid model is kept.');
 assert.match(R('CAD_RANGE',{},'/studies/1/values/0').en,/^Value 1 \(10\) of study study8 \(Length sweep\) is outside the range of the field it is written to\./);
});

test('a sweep\'s values as the reader checks them',()=>{
 assert.match(both(R('CAD_SCHEMA',{},'/studies/1/values'),'list').en,/^Study study8 \(Length sweep\) needs a list of 2 to 16 values\./);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/1/values/2'),'value').en,/^Value 3 of study study8 \(Length sweep\) must be a number greater than the value before it/);
 const counted={...doc,studies:[...doc.studies,{id:'study10',name:'Copies',kind:'sweep',study:'study7',parameter:{kind:'feature',feature:'pattern3',key:'count'},values:[2,3.5]}]};
 assert.match(K.cadRefusal({code:'CAD_SCHEMA',params:{},path:'/studies/3/values/1'},counted).en,/must be a number and a whole number greater/);
});
