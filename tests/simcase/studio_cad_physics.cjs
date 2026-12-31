// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 6 editing (docs/packages/simcase/cad_document_v6.md sections 4-7 and 9):
// materials, body settings, interface states, condition kinds per category, the consistency of body
// entries through feature edits, and the run material.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,P,F,H;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
 F=await import(root+'workspace-cad-features.mjs');H=await import(root+'workspace-model3d.mjs');
});
const text=doc=>JSON.stringify(doc);
const refused=(fn,code,path,params)=>assert.throws(fn,e=>{
 assert.ok(e instanceof S.CadDocumentError,e.message);
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path,params});return true;});

/** A sketch of a w × h rectangle at (x, y), fully constrained, with IDs from `n`. */
function rectangle(id,[x,y],[w,h]){
 const p=['a','b','c','d'].map(k=>id+k),l=['b','r','t','l'].map(k=>id+'_'+k);
 return {op:'sketch',id,plane:'XY',points:[[x,y],[x+w,y],[x+w,y+h],[x,y+h]].map((xy,i)=>({id:p[i],xy})),
  lines:l.map((lid,i)=>({id:lid,start:p[i],end:p[(i+1)%4]})),arcs:[],circles:[],
  constraints:[{id:id+'_f',kind:'fixed',point:p[0]},{id:id+'_h1',kind:'horizontal',line:l[0]},{id:id+'_v1',kind:'vertical',line:l[1]},
   {id:id+'_h2',kind:'horizontal',line:l[2]},{id:id+'_v2',kind:'vertical',line:l[3]},
   {id:id+'_w',kind:'length',line:l[0],value:w},{id:id+'_hh',kind:'length',line:l[1],value:h}]};
}
/** Two 20 × 10 × 5 blocks side by side (body3 and body6) with fixed temperatures on their caps. */
function twoBlocks(){
 return {format:'openphysics-cad',version:17,name:'Two blocks',unit:'mm',next_id:10,files:[],workplanes:[],
  commands:[rectangle('sketch1',[0,0],[20,10]),{op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:5,flip:false},
   rectangle('sketch4',[20,0],[20,10]),{op:'extrude',id:'extrude5',sketch:'sketch4',body:'body6',operation:'new',depth:5,flip:false}],
  materials:[],bodies:[],interfaces:[],
  conditions:[{id:'bc7',kind:'fixed_temperature',kelvin:300,faces:['body3/extrude2/sketch1/start'],unresolved:[]},
   {id:'bc8',kind:'fixed_temperature',kelvin:320,faces:['body6/extrude5/sketch4/end'],unresolved:[]}],studies:[]};
}
const A='body3/extrude2/sketch1/',B='body6/extrude5/sketch4/';

test('materials are added, renamed, changed and deleted; one in use is refused with its dependents',()=>{
 const doc=S.validateCadDocument(twoBlocks()),before=text(doc);
 const steel=P.addMaterial(doc,{name:'Steel',thermal_conductivity:45});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.equal(steel.id,'mat10');assert.equal(steel.doc.next_id,11);
 assert.deepEqual(steel.doc.materials,[{id:'mat10',name:'Steel',thermal_conductivity:45}]);
 const given=P.addMaterial(steel.doc,{id:'mat40',name:'Steel',thermal_conductivity:16});
 assert.equal(given.doc.next_id,41,'an ID given moves next_id past it');
 assert.equal(P.renameMaterial(steel.doc,'mat10','Steel')===steel.doc,true,'no change, no history entry');
 assert.equal(P.renameMaterial(steel.doc,'mat10','Carbon steel').materials[0].name,'Carbon steel');
 assert.equal(P.setMaterialConductivity(steel.doc,'mat10',50).materials[0].thermal_conductivity,50);
 refused(()=>P.setMaterialConductivity(steel.doc,'mat10',0),'CAD_RANGE','/materials/0/thermal_conductivity');
 refused(()=>P.renameMaterial(steel.doc,'mat10','   '),'CAD_SCHEMA','/materials/0/name');
 refused(()=>P.addMaterial(steel.doc,{name:'',thermal_conductivity:1}),'CAD_SCHEMA','/materials/1/name');
 refused(()=>P.renameMaterial(steel.doc,'mat9','x'),'CAD_ID_UNKNOWN','',{material:'mat9'});
 const used=P.setBodySettings(given.doc,['body6','body3'],{material:'mat10'});
 refused(()=>P.deleteMaterial(used,'mat10'),'CAD_FEATURE_IN_USE','/materials/0',{material:'mat10',dependents:['body3','body6']});
 assert.deepEqual(P.deleteMaterial(used,'mat40').materials.map(m=>m.id),['mat10'],'an unused material is deleted');
});

test('body settings create, change and clear entries; a value equal to its default is not written',()=>{
 let doc=P.addMaterial(S.validateCadDocument(twoBlocks()),{name:'Steel',thermal_conductivity:45}).doc;
 const set=P.setBodySettings(doc,['body6','body3'],{material:'mat10'});
 assert.deepEqual(set.bodies,[{body:'body3',material:'mat10'},{body:'body6',material:'mat10'}],'new entries in the order of the new features');
 const more=P.setBodySettings(set,['body6'],{heat_source_density:5e6,mesh_size:0.5});
 assert.deepEqual(more.bodies[1],{body:'body6',material:'mat10',heat_source_density:5e6,mesh_size:0.5},'the writer key order');
 assert.equal(P.setBodySettings(more,['body6'],{mesh_size:0.5}),more,'no change, no history entry');
 assert.deepEqual(P.setBodySettings(more,['body6'],{heat_source_density:0}).bodies[1],{body:'body6',material:'mat10',mesh_size:0.5});
 const cleared=P.setBodySettings(set,['body3'],{material:null});
 assert.deepEqual(cleared.bodies,[{body:'body6',material:'mat10'}],'an entry left with body alone is removed');
 doc=P.setBodySettings(cleared,['body3'],{mesh_size:2});
 assert.deepEqual(doc.bodies,[{body:'body6',material:'mat10'},{body:'body3',mesh_size:2}],'an entry without a material is allowed');
 refused(()=>P.setBodySettings(set,['body9'],{material:'mat10'}),'CAD_ID_UNKNOWN','/bodies/2/body');
 refused(()=>P.setBodySettings(set,['body3'],{material:'mat11'}),'CAD_ID_UNKNOWN','/bodies/0/material');
 refused(()=>P.setBodySettings(set,['body3'],{heat_source_density:-1}),'CAD_RANGE','/bodies/0/heat_source_density');
 refused(()=>P.setBodySettings(set,['body3'],{colour:'red'}),'CAD_SCHEMA','',{key:'colour'});
 assert.throws(()=>P.setBodySettings(set,[],{material:'mat10'}),e=>e.code==='CAD_SCHEMA');
});

test('an interface state is set per pair: separated is written in feature order, bonded is no entry',()=>{
 const doc=S.validateCadDocument(twoBlocks());
 const apart=P.setInterfaceState(doc,'body6','body3','separated');
 assert.deepEqual(apart.interfaces,[{bodies:['body3','body6'],state:'separated'}]);
 assert.equal(P.setInterfaceState(apart,'body3','body6','separated'),apart,'no change, no history entry');
 assert.deepEqual(P.setInterfaceState(apart,'body6','body3','bonded').interfaces,[],'bonded removes the entry in either order');
 assert.equal(P.setInterfaceState(doc,'body3','body6','bonded'),doc);
 assert.throws(()=>P.setInterfaceState(doc,'body3','body3','separated'),e=>e.code==='CAD_SCHEMA');
 assert.throws(()=>P.setInterfaceState(doc,'body3','body6','glued'),e=>e.code==='CAD_SCHEMA'&&e.params.state==='glued');
 refused(()=>P.setInterfaceState(doc,'body3','body9','separated'),'CAD_ID_UNKNOWN','/interfaces/0/bodies/1');
});

test('a condition kind is applied to a selection as version 4 applies one temperature, per category',()=>{
 const doc=S.validateCadDocument(twoBlocks());
 // a new convection condition, then the same selection takes a new value
 const conv=P.applyCondition(doc,[A+'end',A+'side/sketch1_t'],'convection',{coefficient:10,ambient_kelvin:290});
 assert.deepEqual(conv.conditions.at(-1),{id:'bc10',kind:'convection',coefficient:10,ambient_kelvin:290,faces:[A+'end',A+'side/sketch1_t'],unresolved:[]});
 const again=P.applyCondition(conv,[A+'side/sketch1_t',A+'end'],'convection',{coefficient:25,ambient_kelvin:290});
 assert.deepEqual([again.conditions.length,again.conditions.at(-1).coefficient],[3,25]);
 assert.equal(P.applyCondition(conv,[A+'end',A+'side/sketch1_t'],'convection',{coefficient:10,ambient_kelvin:290}),conv);
 // one condition's faces plus free faces: extended; a proper subset or two conditions: refused
 const extended=P.applyCondition(conv,[A+'end',A+'side/sketch1_t',A+'side/sketch1_b'],'convection',{coefficient:10,ambient_kelvin:290});
 assert.deepEqual(extended.conditions.at(-1).faces,[A+'end',A+'side/sketch1_t',A+'side/sketch1_b']);
 refused(()=>P.applyCondition(conv,[A+'end'],'convection',{coefficient:5,ambient_kelvin:290}),'CAD_CONDITION_OVERLAP','',
  {face:A+'end',condition:'bc10',kind:'convection'});
 // a face of a thermal condition of another kind is refused, naming that condition and its kind
 refused(()=>P.applyCondition(conv,[A+'side/sketch1_b',A+'start'],'heat_flux',{flux:100}),'CAD_CONDITION_OVERLAP','',
  {face:A+'start',condition:'bc7',kind:'fixed_temperature'});
 // the mesh size category is independent of the thermal one
 const sized=P.applyCondition(conv,[A+'start',A+'end'],'mesh_size',{size:0.5});
 assert.deepEqual(sized.conditions.at(-1),{id:'bc11',kind:'mesh_size',size:0.5,faces:[A+'start',A+'end'],unresolved:[]});
 refused(()=>P.applyCondition(sized,[A+'start'],'mesh_size',{size:0.2}),'CAD_CONDITION_OVERLAP','',{face:A+'start',condition:'bc11',kind:'mesh_size'});
 // values are checked by the reader; unknown kinds and value fields are refused
 refused(()=>P.applyCondition(doc,[B+'start'],'heat_flux',{flux:2e9}),'CAD_RANGE','/conditions/2/flux');
 refused(()=>P.applyCondition(doc,[B+'start'],'convection',{coefficient:10}),'CAD_SCHEMA','/conditions/2/ambient_kelvin');
 assert.throws(()=>P.applyCondition(doc,[B+'start'],'radiation',{}),e=>e.code==='CAD_SCHEMA'&&e.params.kind==='radiation');
 assert.throws(()=>P.applyCondition(doc,[B+'start'],'heat_flux',{flux:1,kelvin:3}),e=>e.code==='CAD_SCHEMA'&&e.params.key==='kelvin');
 assert.throws(()=>P.applyCondition(doc,[],'heat_flux',{flux:1}),e=>e.code==='CAD_REF_UNRESOLVED');
});

test('replacing a kind moves the faces out of the other kinds of the category in one step',()=>{
 let doc=S.validateCadDocument(twoBlocks());
 doc=P.applyCondition(doc,[A+'end',A+'side/sketch1_t'],'convection',{coefficient:10,ambient_kelvin:290});
 doc=P.applyCondition(doc,[A+'start'],'mesh_size',{size:0.5});
 const out=P.replaceCondition(doc,[A+'start',A+'end'],'heat_flux',{flux:-50});
 assert.deepEqual(P.cadOperationNotice(out),{left:['bc7','bc10']});
 assert.deepEqual(out.conditions.map(c=>[c.id,c.kind,c.faces]),[
  ['bc8','fixed_temperature',[B+'end']],['bc10','convection',[A+'side/sketch1_t']],['bc11','mesh_size',[A+'start']],
  ['bc12','heat_flux',[A+'start',A+'end']]],'bc7 is left with nothing and deleted; mesh sizes stay');
 assert.equal(P.cadOperationNotice(P.replaceCondition(doc,[B+'start'],'heat_flux',{flux:5})),null,'nothing left, no notice');
 // removing names a category; the other category keeps the face
 const removed=P.removeConditionFaces(doc,[A+'start'],'mesh_size');
 assert.deepEqual(removed.conditions.map(c=>c.id),['bc7','bc8','bc10']);
 assert.equal(P.removeConditionFaces(removed,[A+'start'],'mesh_size'),removed);
 assert.deepEqual(P.removeConditionFaces(doc,[A+'start'],'thermal').conditions.map(c=>c.id),['bc8','bc10','bc11']);
 assert.throws(()=>P.removeConditionFaces(doc,[A+'start'],'all'),e=>e.code==='CAD_SCHEMA');
});

test('an unresolved item is resolved against its own category only',()=>{
 const doc=S.validateCadDocument({...twoBlocks(),conditions:[...twoBlocks().conditions,
  {id:'bc9',kind:'mesh_size',size:1,faces:[],unresolved:[{face:A+'side/x',reason:'deleted',candidates:[]}]}]});
 const out=P.resolveConditionItem(doc,'bc9',0,[A+'start']);
 assert.deepEqual(out.conditions[2],{id:'bc9',kind:'mesh_size',size:1,faces:[A+'start'],unresolved:[]},'a thermal condition on the face does not count');
 const thermal=S.validateCadDocument({...doc,conditions:[...twoBlocks().conditions,
  {id:'bc9',kind:'heat_flux',flux:1,faces:[],unresolved:[{face:A+'side/x',reason:'deleted',candidates:[]}]}]});
 refused(()=>P.resolveConditionItem(thermal,'bc9',0,[A+'start']),'CAD_CONDITION_OVERLAP','',{face:A+'start',condition:'bc7',kind:'fixed_temperature'});
 assert.throws(()=>P.resolveConditionItem(doc,'bc9',3,[A+'start']),e=>e.code==='CAD_ID_UNKNOWN');
});

test('feature edits keep body entries and interfaces consistent, and undo restores them',()=>{
 let doc=P.addMaterial(S.validateCadDocument(twoBlocks()),{name:'Steel',thermal_conductivity:45}).doc;
 doc=P.setInterfaceState(P.setBodySettings(doc,['body3','body6'],{material:'mat10'}),'body3','body6','separated');
 const history=new H.Model3dHistory(doc),start=text(doc);
 // a boolean that consumes body6 removes its entry and the interface, and says so
 const {doc:joined}=F.addFeature(doc,{op:'boolean',body:'body3',operation:'union',tools:['body6']});
 assert.deepEqual(joined.bodies,[{body:'body3',material:'mat10'}]);assert.deepEqual(joined.interfaces,[]);
 assert.deepEqual(P.cadOperationNotice(joined),{bodies:[{body:'body6',material:'mat10'}],interfaces:[{bodies:['body3','body6'],state:'separated'}]});
 assert.ok(history.record(joined));
 // deleting the boolean makes body6 exist again without its entry
 const apart=F.deleteFeature(joined,'boolean11');
 assert.deepEqual([apart.bodies,apart.interfaces,P.cadOperationNotice(apart)],[[{body:'body3',material:'mat10'}],[],null]);
 assert.ok(history.record(apart));
 // undo restores the entry and the interface with the rest of the document, byte for byte
 history.undo();assert.equal(text(history.undo()),start);
 // renaming a new feature's body renames its entry and interfaces
 const renamed=F.editFeature(doc,'extrude5',{body:'body40'});
 assert.deepEqual(renamed.bodies,[{body:'body3',material:'mat10'},{body:'body40',material:'mat10'}]);
 assert.deepEqual(renamed.interfaces,[{bodies:['body3','body40'],state:'separated'}]);
 assert.equal(P.cadOperationNotice(renamed),null);assert.equal(renamed.next_id,doc.next_id,'a feature edit takes no new ID');
 // a new feature that becomes a join no longer makes its body
 const join=F.editFeature(doc,'extrude5',{operation:'join',body:'body3'});
 assert.deepEqual([join.bodies,join.interfaces],[[{body:'body3',material:'mat10'}],[]]);
 assert.deepEqual(P.cadOperationNotice(join).bodies,[{body:'body6',material:'mat10'}]);
 // deleting the new feature removes its body's entry
 const gone=F.deleteFeature(doc,'extrude5');
 assert.deepEqual([gone.bodies,gone.interfaces],[[{body:'body3',material:'mat10'}],[]]);
 assert.deepEqual(P.cadOperationNotice(gone).bodies,[{body:'body6',material:'mat10'}]);
 // edits that touch no body keep the lists and give no notice
 const deeper=F.editFeature(doc,'extrude2',{depth:7});
 assert.deepEqual([deeper.bodies,deeper.interfaces,P.cadOperationNotice(deeper)],[doc.bodies,doc.interfaces,null]);
});

/** The fixtures of the stage 3 corpus, as written. */
const CORPUS=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_parametric_cases.json'),'utf8'));

test('the run material of a version 1-5 document is exactly the contract\'s',()=>{
 const v4=CORPUS.fixtures.v4_plate_caps,before=text(v4);
 const out=P.assignRunMaterial(v4,10);
 assert.equal(text(v4),before,'the input is unchanged');
 assert.deepEqual([out.version,out.next_id,out.materials,out.bodies,out.interfaces],
  [17,7,[{id:'mat6',name:'Material',thermal_conductivity:10}],[{body:'body3',material:'mat6'}],[]]);
 // the document is the upgraded one plus these two lists and next_id; nothing else changes
 const up=S.readCadDocument(v4);
 assert.equal(text({...out,next_id:up.next_id,materials:[],bodies:[]}),text(up));
 assert.deepEqual(P.assignRunMaterial(v4,10,8e6).bodies,[{body:'body3',material:'mat6',heat_source_density:8e6}]);
 // several bodies of a version 5 document: one entry each, in the order of their new features; a
 // consumed body gets none
 const {files,materials,bodies,interfaces,studies,...rest}=twoBlocks(),v5={...rest,version:5};
 assert.deepEqual(P.assignRunMaterial(v5,1.5).bodies,[{body:'body3',material:'mat10'},{body:'body6',material:'mat10'}]);
 const union={...v5,commands:[...v5.commands,{op:'boolean',id:'boolean10',body:'body6',operation:'union',tools:['body3']}],next_id:11};
 assert.deepEqual(P.assignRunMaterial(union,1.5).bodies,[{body:'body6',material:'mat11'}]);
 // a version 6 to 11 document takes its materials from the document
 assert.throws(()=>P.assignRunMaterial(S.readCadDocument(v4),10),e=>e.code==='CAD_VERSION');
 for(const version of [7,8])assert.throws(()=>P.assignRunMaterial({...S.readCadDocument(v4),version},10),e=>e.code==='CAD_VERSION');
 const {files:none,...six}=S.readCadDocument(v4);
 assert.throws(()=>P.assignRunMaterial({...six,version:6},10),e=>e.code==='CAD_VERSION');
 // the material's value is checked by the reader
 assert.throws(()=>P.assignRunMaterial(v4,0),e=>e.code==='CAD_RANGE'&&e.path==='/materials/0/thermal_conductivity');
});

test('the boundary editor words every condition kind and the overlap kind, from params only',async()=>{
 const B=await import(root+'workspace-cad-boundaries.mjs'),en=e=>e,ko=(e,k)=>k;
 const c={fixed_temperature:{kind:'fixed_temperature',kelvin:300},convection:{kind:'convection',coefficient:10,ambient_kelvin:290},
  heat_flux:{kind:'heat_flux',flux:-500},mesh_size:{kind:'mesh_size',size:0.5}};
 assert.deepEqual(Object.values(c).map(x=>B.conditionValue(x,en,'cm')),['300 K','10 W/(m²·K) to 290 K','-500 W/m²','size 0.5 cm']);
 assert.equal(B.conditionValue(c.convection,ko),'10 W/(m²·K), 주위 290 K');
 const overlap={code:'CAD_CONDITION_OVERLAP',params:{face:A+'end',condition:'bc10',kind:'convection'},message:'ignored'};
 assert.equal(B.refusalText(overlap,en),`Face ${A}end belongs to condition bc10 (convection). Edit the whole condition, or remove these faces from it first.`);
 assert.match(B.refusalText(overlap,ko),/bc10 \(대류\)에 속합니다/);
 assert.equal(B.refusalText({...overlap,params:{face:'f',condition:'bc2'}},en),'Face f belongs to condition bc2. Edit the whole condition, or remove these faces from it first.');
 assert.equal(B.refusalText({code:'CAD_UNRESOLVED',params:{condition:'bc9'}},en),
  'Condition bc9 has an unresolved face. Choose its faces or delete the condition before meshing or solving.');
 assert.match(B.refusalText({code:'CAD_UNRESOLVED',params:{condition:'bc9',kelvin:300}},en),/^Condition bc9 \(300 K\) has/);
});

/** A cad-steady-heat-v3 record of the two blocks, as the heat route writes it (section 9; field
 * names confirmed by the heat track). Values are made up but consistent. */
function v3Record(){
 let doc=P.addMaterial(S.validateCadDocument(twoBlocks()),{name:'Steel',thermal_conductivity:45}).doc;
 doc=P.setBodySettings(doc,['body3','body6'],{material:'mat10'});
 doc=P.setBodySettings(doc,['body6'],{heat_source_density:1e6});
 doc=P.applyCondition(doc,[B+'side/sketch4_t'],'mesh_size',{size:1});
 const b64=bytes=>Buffer.alloc(bytes).toString('base64'),N=14,tets=8;
 const outward={[A+'start']:7,[B+'end']:-2,[A+'end']:0,[B+'side/sketch4_t']:0};
 const tris={[A+'start']:2,[B+'end']:2,[A+'end']:2,[B+'side/sketch4_t']:2};
 return {result:'cad-steady-heat-v3',run:'r',document:doc,settings:{h_mm:2},mesh_key:'b'.repeat(64),
  mesh:{nodes:12,tetrahedra:tets,volume_mm3:2000,cad_volume_mm3:2000,min_signed_volume_mm3:1,bodies:{}},
  versions:{cad_kernel:'k',cad_protocol:5,plc:2,adapter:2,meshloom:'1',meshloom_kernel:'1',galerkin:'1',heat_adapter:3},
  values:{outward_w:outward,conditions_w:{bc7:7,bc8:-2},interfaces:{'~body3|body6':{w:-3,area_mm2:50,state:'bonded'}},
   bodies:{body3:{generated_w:0,volume_mm3:1000,minimum_k:300,maximum_k:330},body6:{generated_w:1,volume_mm3:1000,minimum_k:310,maximum_k:340}},
   balance_w:4},
  maps:'kept',
  field:{nodes_m:b64(N*24),tetrahedra:b64(tets*16),regions:b64(tets*4),region_names:['body3','body6'],
   boundary_faces:Object.fromEntries(Object.entries(tris).map(([k,n])=>[k,b64(n*12)])),temperature_k:b64(N*8)},
  surface:{origin_m:[0,0,0],unit:'mm',counts:{vertices:10,triangles:9},positions:b64(120),indices:b64(108),triangle_faces:b64(36),temperature:b64(40),
   regions:[{name:'body3',void:false},{name:'body6',void:false}],temperature_min:{value:300,unit:'K'},temperature_max:{value:340,unit:'K'},
   faces:[...Object.entries(tris).map(([k,n],i)=>({id:i,axis:null,minus:[k.startsWith('body3')?'body3':'body6'],plus:[],names:[k],first_triangle:2*i,triangle_count:n})),
    {id:4,axis:null,minus:['body6'],plus:[],names:[],first_triangle:8,triangle_count:1}]}};
}

test('a cad-steady-heat-v3 record is read with exactly the fields of section 9',async()=>{
 const R=await import(root+'workspace-cad-heat-record.mjs'),Rec=await import(root+'workspace-model3d-recovery.mjs');
 const M=await import(root+'workspace-model3d-session.mjs');
 const good=v3Record();
 assert.ok(R.isCadHeatType('cad-steady-heat-v3'));assert.ok(R.isCadHeatRecord(good));
 assert.ok(R.isCadHeatRecord({...good,result:'cad-steady-heat-v4'}),'the new name of version 13 section 10, same shape');
 assert.ok(R.isCadHeatRecord({...good,settings:{h_mm:2,curve_tolerance_mm:0.1}}));
 assert.ok(R.isCadHeatRecord(Rec.valuesOnlyRecord(good)),'values only: no field and no surface');
 // the embedded document may be of version 6 to 17, each checked by its own version's rules
 // (cad_document_v13.md section 12); a record keeps its document at the version it had
 assert.equal(good.document.version,17);
 for(const version of [10,11,12])assert.ok(R.isCadHeatRecord({...good,document:{...good.document,version}}),'an embedded version '+version+' document');
 const {studies,...v9}=good.document,{files,...v6}=v9;
 for(const version of [7,8,9])assert.ok(R.isCadHeatRecord({...good,document:{...v9,version}}),'an embedded version '+version+' document');
 assert.ok(R.isCadHeatRecord({...good,document:{...v6,version:6}}),'an embedded version 6 document');
 assert.equal(R.isCadHeatRecord({...good,document:{...v9,version:6}}),false,'version 6 has no files list');
 assert.equal(R.isCadHeatRecord({...good,document:{...good.document,version:9}}),false,'version 9 has no studies list');
 assert.equal(R.isCadHeatRecord({...good,document:{...good.document,version:18}}),false,'a newer document');
 for(const version of [13,14,15,16])assert.ok(R.isCadHeatRecord({...good,document:{...good.document,version}}),'an embedded version '+version+' document');
 assert.equal(R.isCadHeatRecord({...good,document:{...good.document,version:5}}),false,'a version 5 document is never embedded in -v3');
 const file=JSON.parse(M.writeModel3dSession(good.document,null,[good]));
 assert.deepEqual(M.readModel3dSession(file).runs,[good],'a session keeps a -v3 run');
 const bad={
  'an unknown top-level field':r=>{r.note='x';},
  'a missing versions field':r=>{delete r.versions;},
  'a conductivity in the settings':r=>{r.settings.conductivity=45;},
  'a tolerance above the size':r=>{r.settings.curve_tolerance_mm=3;},
  'heat adapter 2':r=>{r.versions.heat_adapter=2;},
  'a version that is not the mesh key\'s':r=>{r.versions.extra=1;},
  'no plc version':r=>{delete r.versions.plc;},
  'a version 1 value':r=>{r.values.centre_k=310;},
  'an unknown field of a body':r=>{r.values.bodies.body3.mean_k=1;},
  'an unknown field of an interface':r=>{r.values.interfaces['~body3|body6'].k=1;},
  'a tag as a face':r=>{r.values.outward_w['?body3/4']=0;},
  'a face of a condition missing':r=>{delete r.values.outward_w[A+'start'];r.values.balance_w=-3;},
  'a condition sum that disagrees':r=>{r.values.conditions_w.bc7=6.9;},
  'a mesh size condition with a rate':r=>{r.values.conditions_w.bc11=0;},
  'a separated pair written as bonded':r=>{r.document=P.setInterfaceState(r.document,'body3','body6','separated');},
  'heat through a separated pair':r=>{r.document=P.setInterfaceState(r.document,'body3','body6','separated');r.values.interfaces['~body3|body6'].state='separated';},
  'a pair out of feature order':r=>{r.values.interfaces={'~body6|body3':r.values.interfaces['~body3|body6']};},
  'a body missing':r=>{delete r.values.bodies.body6;},
  'heat generated without a source':r=>{r.values.bodies.body3.generated_w=1;r.values.balance_w=3;},
  'a balance that is not the difference':r=>{r.values.balance_w=0;},
  'regions out of order':r=>{r.field.region_names=['body6','body3'];},
  'a boundary entry for an unnamed face':r=>{r.field.boundary_faces['?body6/4']=r.field.boundary_faces[A+'end'];},
  'a body without a material':r=>{r.document=P.setBodySettings(r.document,['body3'],{material:null});},
  'a version 5 document':r=>{const {materials,bodies,interfaces,...d}=r.document;r.document={...d,version:5};},
  'an unresolved condition':r=>{r.document={...r.document,conditions:[...r.document.conditions,{id:'bc12',kind:'heat_flux',flux:1,faces:[],unresolved:[{face:A+'x',reason:'deleted',candidates:[]}]}],next_id:13};},
 };
 for(const [name,change] of Object.entries(bad)){const r=structuredClone(good);change(r);assert.equal(R.isCadHeatRecord(r),false,name);}
 // a balance that is a difference is checked against the size of its terms, not against itself
 const tiny=structuredClone(good);tiny.values.balance_w=4+1e-12;assert.ok(R.isCadHeatRecord(tiny));
});
