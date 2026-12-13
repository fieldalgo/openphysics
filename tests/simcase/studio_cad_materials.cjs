// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 4 Studio model (cad_document_v6.md sections 4-7 and 9): bodies, touching pairs from the
// protocol 5 reply, covered faces, condition kinds and replacement, current and earlier runs, result
// rows. Fixtures follow the contract's example (a two-layer wall) and its protocol 5 reply shape.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(base+'workspace-cad-materials.mjs');});

const sketch=(id,plane)=>({op:'sketch',id,plane,points:[],lines:[],arcs:[],circles:[],constraints:[]});
const wall=()=>({format:'openphysics-cad',version:6,name:'Two-layer wall',unit:'mm',next_id:12,
 workplanes:[{id:'wp5',on_face:'body3/extrude2/sketch1/end',offset:0}],
 commands:[sketch('sketch1','XY'),{op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:5,flip:false},
  sketch('sketch4','wp5'),{op:'extrude',id:'extrude6',sketch:'sketch4',body:'body7',operation:'new',depth:3,flip:false}],
 materials:[{id:'mat8',name:'Steel',thermal_conductivity:45},{id:'mat9',name:'Insulation',thermal_conductivity:0.04}],
 bodies:[{body:'body3',material:'mat8'},{body:'body7',material:'mat9',mesh_size:1}],interfaces:[],
 conditions:[{id:'bc10',kind:'fixed_temperature',kelvin:400,faces:['body3/extrude2/sketch1/start'],unresolved:[]},
  {id:'bc11',kind:'convection',coefficient:10,ambient_kelvin:300,faces:['body7/extrude6/sketch4/end'],unresolved:[]}]});
// a protocol 5 reply: body3's end cap is covered by body7's start cap over 600 mm²
const reply=()=>({ok:true,protocol:5,bodies:[
  {id:'body3',face_table:[{index:0,reference:'body3/extrude2/sketch1/start',area_mm2:600,surface:'plane'},
   {index:1,reference:'body3/extrude2/sketch1/end',area_mm2:600,surface:'plane',exposed_area_mm2:0}]},
  {id:'body7',face_table:[{index:0,reference:'body7/extrude6/sketch4/start',area_mm2:900,surface:'plane',exposed_area_mm2:300},
   {index:1,reference:'body7/extrude6/sketch4/end',area_mm2:900,surface:'plane'}]}],
 contacts:[{bodies:['body3','body7'],tag:'~body3|body7',area_mm2:600,faces:[['body3/extrude2/sketch1/end','body7/extrude6/sketch4/start']]}]});

test('the bodies of the model, in the order of their new features, without consumed ones',()=>{
 const doc=wall();
 assert.deepEqual(M.modelBodies(doc),[{body:'body3',feature:'extrude2'},{body:'body7',feature:'extrude6'}]);
 assert.deepEqual(M.bodyRows(doc).map(r=>[r.body,r.material,r.name,r.heat_source_density,r.mesh_size]),
  [['body3','mat8','Steel',0,null],['body7','mat9','Insulation',0,1]]);
 const unioned={...doc,commands:[...doc.commands,{op:'boolean',id:'boolean12',body:'body3',operation:'union',tools:['body7']}]};
 assert.deepEqual(M.modelBodies(unioned).map(b=>b.body),['body3']);
 const joined=structuredClone(doc);joined.commands[3].operation='join';joined.commands[3].body='body3';
 assert.deepEqual(M.modelBodies(joined).map(b=>b.body),['body3'],'a join makes no body');
 // version 7: an imported body is a body of the model, listed for its material
 const imported={...doc,commands:[{op:'import',id:'import9',file:'file8',body:'body10',item:1,occurrence:[]},...doc.commands]};
 assert.deepEqual(M.modelBodies(imported).map(b=>[b.body,b.feature]),[['body10','import9'],['body3','extrude2'],['body7','extrude6']]);
 // version 9: a new sweep or loft makes a body; one that joins, cuts or intersects does not
 const swept={...doc,commands:[...doc.commands,{op:'sweep',id:'sweep11',sketch:'s',body:'body12',operation:'new',path:{sketch:'p'}},
  {op:'loft',id:'loft13',body:'body14',operation:'new',sections:[{sketch:'a'},{sketch:'b'}]},{op:'loft',id:'loft15',body:'body3',operation:'cut',sections:[{sketch:'c'},{sketch:'d'}]}]};
 assert.deepEqual(M.modelBodies(swept).map(b=>b.body),['body3','body7','body12','body14']);
 assert.deepEqual(M.materialUsers(doc,'mat9'),['body7']);assert.equal(M.bodyOfFace('body7/extrude6/sketch4/end'),'body7');
 assert.equal(M.bodyOfFace('?body3/4'),null);
});

test('touching pairs come from the reply; states from interfaces; stored pairs that no longer touch stay listed',()=>{
 const doc=wall();
 assert.deepEqual(M.pairRows(doc,reply()),[{bodies:['body3','body7'],tag:'~body3|body7',area_mm2:600,
  faces:[['body3/extrude2/sketch1/end','body7/extrude6/sketch4/start']],state:'bonded',touching:true,unknown:false}]);
 const separated={...doc,interfaces:[{bodies:['body7','body3'],state:'separated'}]};
 assert.equal(M.pairRows(separated,reply())[0].state,'separated','either order of the stored pair');
 const apart=M.pairRows(separated,{...reply(),contacts:[]});
 assert.deepEqual(apart,[{bodies:['body7','body3'],tag:null,area_mm2:0,faces:[],state:'separated',touching:false,unknown:false}]);
 assert.deepEqual(M.pairRows(doc,{bodies:[]}),[],'a protocol 4 reply has no contacts');
});

test('covered and partly covered faces from exposed_area_mm2',()=>{
 const faces=M.replyFaces(reply());
 assert.deepEqual(faces.map(f=>M.faceCover(f).state),['exposed','covered','partly','exposed']);
 assert.equal(M.faceCover(faces[2]).exposed_mm2,300);
 assert.deepEqual(M.coveredFaces(reply(),['body3/extrude2/sketch1/end','body7/extrude6/sketch4/start','nope']),['body3/extrude2/sketch1/end']);
});

test('a pair whose contact the worker could not compute: contact unknown, and its bodies\' faces cover unknown',()=>{
 // protocol 5 supplement: area_mm2 null, no faces, and no exposed_area_mm2 on the two bodies' faces,
 // which then does not mean fully exposed
 const r=reply();r.contacts=[{bodies:['body3','body7'],tag:'~body3|body7',area_mm2:null,faces:[]}];
 for(const b of r.bodies)for(const f of b.face_table)delete f.exposed_area_mm2;
 const row=M.pairRows(wall(),r)[0];
 assert.deepEqual([row.touching,row.unknown,row.state],[true,true,'bonded'],'the state can still be chosen');
 assert.deepEqual([...M.unknownCoverBodies(r)].sort(),['body3','body7']);
 assert.deepEqual(M.replyFaces(r).map(f=>M.faceCover(f,M.unknownCoverBodies(r)).state),['unknown','unknown','unknown','unknown']);
 assert.deepEqual(M.replyFaces(r).map(f=>M.faceCover(f).state),['exposed','exposed','exposed','exposed'],'without the pair set, absent means exposed');
 const plan=M.applyPlan(wall(),r,['body3/extrude2/sketch1/end'],'heat_flux');
 assert.deepEqual([plan.covered,plan.unknown],[[],['body3/extrude2/sketch1/end']],'Studio does not refuse a face of unknown cover');
 assert.deepEqual(M.applyPlan(wall(),reply(),['body3/extrude2/sketch1/start'],'heat_flux').unknown,[]);
});

test('applying a kind: faces of another kind in the same category ask for Replace; thermal kinds name covered faces',()=>{
 const doc=wall();
 const fix=M.applyPlan(doc,reply(),['body7/extrude6/sketch4/end','body3/extrude2/sketch1/end'],'fixed_temperature');
 assert.deepEqual(fix.others,[{face:'body7/extrude6/sketch4/end',condition:'bc11',kind:'convection'}]);
 assert.deepEqual(fix.covered,['body3/extrude2/sketch1/end']);
 // the same kind is not "another kind"; mesh_size is the other category and never meets a thermal kind
 assert.deepEqual(M.applyPlan(doc,reply(),['body7/extrude6/sketch4/end'],'convection').others,[]);
 const size=M.applyPlan(doc,reply(),['body7/extrude6/sketch4/end','body3/extrude2/sketch1/end'],'mesh_size');
 assert.deepEqual([size.others,size.covered],[[],[]],'a mesh size applies to covered faces too');
 assert.deepEqual(M.faceConditions(doc,'body3/extrude2/sketch1/start'),{thermal:doc.conditions[0],mesh_size:null});
 assert.deepEqual(['fixed_temperature','convection','heat_flux','mesh_size'].map(M.categoryOf),['thermal','thermal','thermal','mesh_size']);
 assert.equal(M.kindOf({kelvin:300,faces:[]}),'fixed_temperature','a version 4 condition is a fixed temperature');
 assert.deepEqual([doc.conditions[0],doc.conditions[1],{kind:'heat_flux',flux:-50},{kind:'mesh_size',size:0.5}].map(c=>M.conditionValue(c)),
  ['400 K','10 W/(m²·K), 300 K','−50 W/m²','0.5 mm']);
});

test('a run is current only for the same document (names aside) and settings; otherwise it says what differs',()=>{
 const doc=wall(),record={result:'cad-steady-heat-v3',document:wall(),settings:{h_mm:2}};
 assert.deepEqual(M.runStatus(record,doc,{h_mm:2}),{current:true,differs:[]});
 const renamed={...doc,name:'Wall B',materials:doc.materials.map(m=>({...m,name:m.name+' 2'}))};
 assert.equal(M.runStatus(record,renamed,{h_mm:2}).current,true,'renaming the model or a material keeps the result current');
 assert.deepEqual(M.runStatus(record,doc,{h_mm:1}),{current:false,differs:['mesh']});
 assert.deepEqual(M.runStatus(record,doc,{h_mm:2,curve_tolerance_mm:0.1}),{current:false,differs:['mesh']});
 const k=structuredClone(doc);k.materials[1].thermal_conductivity=0.05;
 assert.deepEqual(M.runStatus(record,k,{h_mm:2}),{current:false,differs:['physics']});
 const deeper=structuredClone(doc);deeper.commands[1].depth=6;
 assert.deepEqual(M.runStatus(record,deeper,{h_mm:2}),{current:false,differs:['geometry']});
 const size=structuredClone(doc);size.bodies[1].mesh_size=2;
 assert.deepEqual(M.runStatus(record,size,{h_mm:2}),{current:false,differs:['mesh']});
 const sep={...doc,interfaces:[{bodies:['body3','body7'],state:'separated'}]};
 assert.deepEqual(M.runStatus(record,sep,{h_mm:2}),{current:false,differs:['physics']});
 // cad_document_v10.md section 10 (amended): next_id is not part of the record view, so a new
 // next free ID alone keeps the result current
 const ids={...doc,next_id:13};
 assert.equal(M.runStatus(record,ids,{h_mm:2}).current,true,'next_id alone does not make a result history');
});

test('result rows per face, condition, interface and body, from the record alone',()=>{
 const record={result:'cad-steady-heat-v3',document:wall(),settings:{h_mm:2},values:{
  outward_w:{'body3/extrude2/sketch1/start':-1.2,'body7/extrude6/sketch4/end':1.2,'body7/extrude6/sketch4/start':0},
  conditions_w:{bc10:-1.2,bc11:1.2},interfaces:{'~body3|body7':{w:1.2,area_mm2:600,state:'bonded'}},
  bodies:{body3:{generated_w:0,volume_mm3:3000,minimum_k:399.9,maximum_k:400},body7:{generated_w:0,volume_mm3:2700,minimum_k:301,maximum_k:399.9}},balance_w:1e-12}};
 const rows=M.resultRows(record);
 assert.deepEqual(rows.faces[0],{face:'body3/extrude2/sketch1/start',w:-1.2,condition:'bc10'});
 assert.equal(rows.faces[2].condition,null,'an insulated face has no condition');
 assert.deepEqual(rows.conditions.map(c=>[c.condition,c.kind,c.value,c.w]),[['bc10','fixed_temperature','400 K',-1.2],['bc11','convection','10 W/(m²·K), 300 K',1.2]]);
 assert.deepEqual(rows.interfaces[0].bodies,['body3','body7']);
 assert.ok(Math.abs(rows.interfaces[0].flux_w_m2-2000)<1e-9,'1.2 W over 600 mm² is 2000 W/m²');
 assert.deepEqual(rows.bodies.map(b=>[b.body,b.maximum_k]),[['body3',400],['body7',399.9]]);
 assert.equal(rows.balance_w,1e-12);
});
