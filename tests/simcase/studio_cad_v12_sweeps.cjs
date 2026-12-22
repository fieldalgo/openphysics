// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 12 (docs/packages/simcase/cad_document_v12.md sections 3, 5 and 7): the study
// kind sweep as track A's reader and editing operations take it. Each operation leaves its input
// unchanged and is checked by the reader.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,P,D,F,K,R;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
 D=await import(root+'workspace-cad-document.mjs');F=await import(root+'workspace-cad-features.mjs');
 K=await import(root+'workspace-cad-sketcher.mjs');R=await import(root+'workspace-cad-heat-record.mjs');
});
const text=doc=>JSON.stringify(doc);
/** The busbar of cad_document_v12.md section 1, as the page writes it. */
function busbar(){
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v12.md'),'utf8');
 return JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]);
}
const refused=(fn,code,where,params)=>assert.throws(fn,e=>{
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path:where,params});return true;});
const left='body3/extrude2/sketch1/side/left';
/** The busbar with the sweep's parameter and values replaced. */
const swept=(parameter,values,extra={})=>{const d=busbar();d.studies[1]={...d.studies[1],parameter,values,...extra};return d;};

test('the version 12 example is read as the current version (16) with nothing else changed, and a sweep point writes one field',()=>{
 const example=busbar();
 assert.equal(example.version,12);
 assert.equal(text(S.readCadDocument(example)),text({...example,version:16}));
 assert.deepEqual(Object.keys(example.studies[1]),['id','name','kind','study','parameter','values']);
 // each point: the value at the dimension, every other key unchanged, the sweep entry included
 for(const [k,value] of example.studies[1].values.entries()){
  const point=S.cadSweepPoint(example,'study8',k),length=point.commands[0].constraints.find(r=>r.id==='length');
  assert.equal(length.value,value);
  length.value=20;assert.equal(text(point),text(example),'only the value changes');
 }
 assert.equal(example.commands[0].constraints[5].value,20,'the input is unchanged');
 // a value written where the field was absent takes its place in the writers' order
 const dense=S.readCadDocument(swept({kind:'material',material:'mat4',key:'density'},[1000,2000]));
 assert.deepEqual(Object.keys(S.cadSweepPoint(dense,'study8',1).materials[0]),['id','name','thermal_conductivity','density','electrical_conductivity']);
 const hot=S.readCadDocument(swept({kind:'body',body:'body3',key:'heat_source_density'},[0,1e6]));
 assert.deepEqual(S.cadSweepPoint(hot,'study8',1).bodies,[{body:'body3',material:'mat4',heat_source_density:1e6}]);
 // a sweep without a study runs the steady heat run; every parameter kind is accepted
 const {study,...steady}=example.studies[1];
 assert.ok(S.readCadDocument({...example,studies:[example.studies[0],steady]}));
 for(const [parameter,values] of [[{kind:'feature',feature:'extrude2',key:'depth'},[1,2]],
  [{kind:'material',material:'mat4',key:'electrical_conductivity'},[1e6,1e9]],[{kind:'condition',condition:'bc5',key:'volts'},[-1e6,1e6]],
  [{kind:'body',body:'body3',key:'heat_source_density'},[0,1e12]],[{kind:'dimension',sketch:'sketch1',constraint:'width'},[1e-5,1e6]]])
  assert.ok(S.readCadDocument(swept(parameter,values)),JSON.stringify(parameter));
 assert.equal(S.CAD_SWEEP_LIMIT,16);
 assert.ok(S.readCadDocument(swept(example.studies[1].parameter,Array.from({length:16},(_,k)=>k+1))));
});

/** Version 12 documents with one error each, with the code and pointer both readers give. */
function sweepRefusals(){
 const out=[];
 const add=(name,doc,code,where)=>out.push({name,doc,code,path:where});
 const dim={kind:'dimension',sketch:'sketch1',constraint:'length'};
 add('one value',swept(dim,[20]),'CAD_SCHEMA','/studies/1/values');
 add('seventeen values',swept(dim,Array.from({length:17},(_,k)=>k+1)),'CAD_SCHEMA','/studies/1/values');
 add('decreasing values',swept(dim,[20,10]),'CAD_SCHEMA','/studies/1/values/1');
 add('a repeated value',swept(dim,[10,10]),'CAD_SCHEMA','/studies/1/values/1');
 add('a value as text',swept(dim,[10,'20']),'CAD_SCHEMA','/studies/1/values/1');
 add('an unknown parameter kind',swept({kind:'mesh',sketch:'sketch1'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/kind');
 add('a parameter key of another kind',swept({...dim,key:'value'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/key');
 add('a parameter without its constraint',swept({kind:'dimension',sketch:'sketch1'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/constraint');
 add('an unknown sketch',swept({...dim,sketch:'sketch9'},[1,2]),'CAD_ID_UNKNOWN','/studies/1/parameter/sketch');
 add('an unknown constraint',swept({...dim,constraint:'depth'},[1,2]),'CAD_ID_UNKNOWN','/studies/1/parameter/constraint');
 add('a constraint that is not a dimension',swept({...dim,constraint:'origin'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/constraint');
 add('a feature field it lacks',swept({kind:'feature',feature:'extrude2',key:'radius'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/key');
 add('a feature key not swept',swept({kind:'feature',feature:'extrude2',key:'flip'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/key');
 add('an unknown feature',swept({kind:'feature',feature:'extrude9',key:'depth'},[1,2]),'CAD_ID_UNKNOWN','/studies/1/parameter/feature');
 add('an unknown material',swept({kind:'material',material:'mat9',key:'density'},[1,2]),'CAD_ID_UNKNOWN','/studies/1/parameter/material');
 add('a material key not a property',swept({kind:'material',material:'mat4',key:'name'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/key');
 add('a condition field of another kind',swept({kind:'condition',condition:'bc5',key:'kelvin'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/key');
 const sized=swept({kind:'condition',condition:'bc9',key:'size'},[1,2]);
 sized.conditions.push({id:'bc9',kind:'mesh_size',size:1,faces:['body3/extrude2/sketch1/end'],unresolved:[]});sized.next_id=10;
 add('a mesh size condition',sized,'CAD_SCHEMA','/studies/1/parameter/key');
 add('a body without an entry',swept({kind:'body',body:'body9',key:'heat_source_density'},[1,2]),'CAD_ID_UNKNOWN','/studies/1/parameter/body');
 add('a body key not swept',swept({kind:'body',body:'body3',key:'mesh_size'},[1,2]),'CAD_SCHEMA','/studies/1/parameter/key');
 add('an unknown study',swept(dim,[1,2],{study:'study99'}),'CAD_ID_UNKNOWN','/studies/1/study');
 add('a study as a number',swept(dim,[1,2],{study:7}),'CAD_SCHEMA','/studies/1/study');
 const twice=busbar();twice.studies.push({...twice.studies[1],id:'study9',study:'study8'});twice.next_id=10;
 add('a sweep of a sweep',twice,'CAD_SCHEMA','/studies/2/study');
 // each value by the range of its field, with the field's code
 add('a negative length',swept(dim,[-1,20]),'CAD_RANGE','/studies/1/values/0');
 add('a length beyond 10^6 mm',swept(dim,[1,2e6]),'CAD_RANGE','/studies/1/values/1');
 add('an extrusion depth of zero',swept({kind:'feature',feature:'extrude2',key:'depth'},[0,1]),'CAD_RANGE','/studies/1/values/0');
 add('a conductivity of zero',swept({kind:'material',material:'mat4',key:'electrical_conductivity'},[0,1]),'CAD_RANGE','/studies/1/values/0');
 add('a potential beyond its bounds',swept({kind:'condition',condition:'bc5',key:'volts'},[0,2e6]),'CAD_RANGE','/studies/1/values/1');
 add('a negative heat source',swept({kind:'body',body:'body3',key:'heat_source_density'},[-1,1]),'CAD_RANGE','/studies/1/values/0');
 // version 11 has no sweeps
 const v11=busbar();v11.version=11;
 add('a sweep in version 11',v11,'CAD_SCHEMA','/studies/1/kind');
 return out;
}
module.exports.sweepRefusals=sweepRefusals;

test('sweep errors carry a stable code and a JSON pointer',()=>{
 for(const {name,doc,code,path:where} of sweepRefusals())
  assert.throws(()=>S.readCadDocument(doc),e=>{assert.deepEqual([e.code,e.path],[code,where],name);return true;},name);
});

test('sweeps are added and edited; what a sweep names cannot be deleted',()=>{
 const doc=S.readCadDocument(busbar()),before=text(doc);
 // the parameter's keys in their order whatever the order given
 const added=P.addStudy(doc,{values:[1e6,1e7],parameter:{key:'electrical_conductivity',material:'mat4',kind:'material'},kind:'sweep',name:'Sigma',study:'study7'});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.equal(text(added.doc.studies.at(-1)),text({id:'study9',name:'Sigma',kind:'sweep',study:'study7',
  parameter:{kind:'material',material:'mat4',key:'electrical_conductivity'},values:[1e6,1e7]}));
 assert.deepEqual(P.editStudy(doc,'study8',{kind:'electric'}).studies[1],{id:'study8',name:'Length sweep',kind:'electric'});
 assert.deepEqual(P.editStudy(doc,'study8',{study:null}).studies[1].study,undefined,'a sweep of the steady heat run');
 refused(()=>P.editStudy(doc,'study8',{values:[30,20]}),'CAD_SCHEMA','/studies/1/values/1',undefined);
 // in use: the base study, the feature and its sketch, the dimension, the material, the condition, the body entry
 refused(()=>P.deleteStudy(doc,'study7'),'CAD_FEATURE_IN_USE','/studies/0',{study:'study7',dependents:['study8']});
 assert.deepEqual(P.deleteStudy(doc,'study8').studies.map(x=>x.id),['study7']);
 refused(()=>F.deleteFeature(doc,'extrude2'),'CAD_FEATURE_IN_USE','/commands/1',{dependents:['study8']});
 assert.deepEqual(F.featureDependents(doc,'sketch1'),['extrude2','study8']);
 assert.throws(()=>K.removeConstraints(doc,'sketch1',['length']),e=>{
  assert.deepEqual([e.code,e.params],['CAD_FEATURE_IN_USE',{dimension:'sketch1/length',dependents:['study8']}]);return true;});
 assert.equal(K.removeConstraints(doc,'sketch1',['width']).commands[0].constraints.length,6,'a dimension no sweep names');
 const material=S.readCadDocument({...swept({kind:'material',material:'mat4',key:'thermal_conductivity'},[1,2]),bodies:[]});
 refused(()=>P.deleteMaterial(material,'mat4'),'CAD_FEATURE_IN_USE','/materials/0',{material:'mat4',dependents:['study8']});
 const body=S.readCadDocument(swept({kind:'body',body:'body3',key:'heat_source_density'},[0,1]));
 refused(()=>P.setBodySettings(body,['body3'],{material:null}),'CAD_FEATURE_IN_USE','/bodies/0',{body:'body3',dependents:['study8']});
 // a condition a sweep names keeps its entry without faces
 const volts=S.readCadDocument(swept({kind:'condition',condition:'bc5',key:'volts'},[0.01,0.02]));
 assert.deepEqual(P.removeConditionFaces(volts,[left],'electric').conditions[0],{id:'bc5',kind:'potential',volts:0.01,faces:[],unresolved:[]});
});

test('a unit change scales the values of a length sweep only',()=>{
 const doc=S.readCadDocument(busbar());
 assert.deepEqual(D.changeCadUnit(doc,'cm').studies[1].values,[1,2,4,8]);
 assert.deepEqual(D.changeCadUnit(D.changeCadUnit(doc,'cm'),'mm').studies[1].values,[10,20,40,80]);
 const sigma=S.readCadDocument(swept({kind:'material',material:'mat4',key:'electrical_conductivity'},[1e6,1e7]));
 assert.deepEqual(D.changeCadUnit(sigma,'m').studies[1].values,[1e6,1e7]);
 const angle=S.readCadDocument(swept({kind:'feature',feature:'extrude2',key:'depth'},[1,2]));
 assert.deepEqual(D.changeCadUnit(angle,'cm').studies[1].values,[0.1,0.2]);
});

test('a saved sweep compares what its study reads and itself',()=>{
 const doc=S.readCadDocument(busbar());
 const view=R.cadRecordView(doc,'study8');
 assert.deepEqual(view.studies.map(x=>x.id),['study7','study8'],'in document order');
 assert.deepEqual(view.conditions.map(c=>c.id),['bc5','bc6'],'the electric study reads the potentials');
 assert.notEqual(text(R.cadRecordView(P.editStudy(doc,'study8',{values:[10,20]}),'study8')),text(view));
 assert.equal(text(R.cadRecordView(P.renameStudy(doc,'study8','Other'),'study8')),text(view),'names are not read');
});
