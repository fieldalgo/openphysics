// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7a instances in Studio (cad_document_v13.md sections 2 and 4), the pure part: the rigid
// motion of a placement (exact at whole quarter turns about x, y or z), a placement in its one written
// form, a drag composed with the placement, the instance tree's rows and instance-qualified references.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let I;
test.before(async()=>{I=await import(base+'workspace-cad-instances.mjs');});
const close=(a,b,e=1e-12)=>a.every((x,i)=>Math.abs(x-b[i])<=e);

test('quarter turns about the coordinate axes are exact; other turns are rotations',()=>{
 assert.deepEqual(I.rotationMatrix({axis:[0,0,1],angle:90}),[0,-1,0,1,0,0,0,0,1]);
 assert.deepEqual(I.rotationMatrix({axis:[0,0,2],angle:180}),[-1,0,0,0,-1,0,0,0,1],'a 180° turn leaves no rounding tail');
 assert.deepEqual(I.rotationMatrix({axis:[1,0,0],angle:90}),[1,0,0,0,0,-1,0,1,0]);
 const m=I.rotationMatrix({axis:[1,1,1],angle:120});
 assert.ok(close(m,[0,0,1,1,0,0,0,1,0],1e-15),'a third of a turn about the diagonal cycles x, y, z');
 assert.deepEqual(I.placePoint({translation:[5,5,10],rotation:{axis:[0,0,1],angle:90}},[1,0,0]),[5,6,10]);
 assert.deepEqual(I.placePoint({},[1,2,3]),[1,2,3],'the identity changes nothing');
 assert.deepEqual(I.placeDirection({translation:[9,9,9],rotation:{axis:[0,1,0],angle:90}},[1,0,0]),[0,0,-1]);
});

test('a placement has one written form',()=>{
 assert.deepEqual(I.canonicalRotation([0,0,1],270),{axis:[0,0,-1],angle:90},'more than 180°: the opposite axis');
 assert.deepEqual(I.canonicalRotation([0,-2,0],180),{axis:[0,2,0],angle:180},'at 180° the first nonzero component is positive, the length kept');
 assert.deepEqual(I.canonicalRotation([-1,0,0],-90),{axis:[1,0,0],angle:90});
 assert.equal(I.canonicalRotation([1,0,0],360),null);assert.equal(I.canonicalRotation([0,0,0],30),null);
 assert.deepEqual(I.placementOf([0,0,0],null),{});
 assert.deepEqual(I.placementOf([0,-0,5],{axis:[0,0,1],angle:0}),{translation:[0,0,5]},'-0 written 0, no rotation for 0°');
});

test('a drag turns about a pivot and moves, from the placement as it stands',()=>{
 const p=I.dragPlacement({translation:[10,0,0]},{axis:[0,0,1],angle:90,pivot:[0,0,0]});
 assert.ok(close(p.translation,[0,10,0]));assert.deepEqual(p.rotation.angle,90);assert.ok(close(p.rotation.axis,[0,0,1]));
 assert.deepEqual(I.dragPlacement({translation:[1,2,3],rotation:{axis:[0,0,1],angle:90}},{move:[1,0,0]}),{translation:[2,2,3],rotation:{axis:[0,0,1],angle:90}});
 const back=I.dragPlacement({rotation:{axis:[0,0,1],angle:90}},{axis:[0,0,1],angle:-90});
 assert.deepEqual(back,{},'turning back to where the part is writes the identity');
 const half=I.dragPlacement({},{axis:[0,1,0],angle:180});
 assert.equal(half.rotation.angle,180);assert.ok(close(half.rotation.axis,[0,1,0]));
 // the composed turn Rx(90°) Rz(90°) = [[0,-1,0],[0,0,-1],[1,0,0]]: trace 0, so 120°, about (1, -1, 1)
 const two=I.dragPlacement({rotation:{axis:[0,0,1],angle:90}},{axis:[1,0,0],angle:90});
 assert.ok(Math.abs(two.rotation.angle-120)<1e-9);assert.ok(close(two.rotation.axis,[1,-1,1].map(x=>x/Math.sqrt(3)),1e-12));
 assert.ok(close(I.rotationMatrix(two.rotation),[0,-1,0,0,0,-1,1,0,0],1e-12),'and it reproduces the composed matrix');
});

test('instance rows, placement words and qualified references',()=>{
 const doc={unit:'mm',parts:[{id:'partdef1',name:'Plate'},{id:'partdef2',name:'Heater'}],
  instances:[{id:'inst3',part:'partdef1'},{id:'inst4',part:'partdef2',placement:{translation:[5,5,10],rotation:{axis:[0,0,1],angle:90}}},{id:'inst5',part:'partdef1',name:'Lid',placement:{translation:[0,0,20]}}],
  constraints:[{id:'ac6',kind:'fixed',instance:'inst3'},{id:'ac7',kind:'mate',faces:['inst3:body3/extrude2/sketch1/end','inst4:body3/extrude2/sketch1/start']}]};
 const rows=I.instanceRows(doc);
 assert.deepEqual(rows.map(r=>[r.id,r.partName,r.constraints,r.shared]),[['inst3','Plate',['ac6','ac7'],['inst5']],['inst4','Heater',['ac7'],[]],['inst5','Plate',[],['inst3']]]);
 assert.deepEqual(rows[0].words,{en:'where the part is',ko:'부품 그대로의 자리'});
 assert.deepEqual(rows[1].words,{en:'at (5, 5, 10) mm, turned 90° about (0, 0, 1)',ko:'(5, 5, 10) mm 위치, (0, 0, 1) 축으로 90° 회전'});
 assert.deepEqual(I.splitQualified('inst4:body3/extrude2/sketch1/end'),{instance:'inst4',ref:'body3/extrude2/sketch1/end'});
 assert.deepEqual(I.splitQualified('?inst4:body3/7'),{instance:'inst4',ref:'?body3/7'});
 assert.deepEqual(I.splitQualified('body3/extrude2/sketch1/end'),{instance:null,ref:'body3/extrude2/sketch1/end'});
 assert.equal(I.qualify('inst4','body3/extrude2/sketch1/end'),'inst4:body3/extrude2/sketch1/end');
 assert.equal(I.qualify('inst4','?body3/7'),'?inst4:body3/7');
});

test('the panel picks a constraint\'s two faces from the selection and lists the faces to confirm',async()=>{
 const A=await import(base+'workspace-cad-assembly-panel.mjs');
 assert.deepEqual(A.constraintFaces(['inst3:body3/extrude2/sketch1/end','inst4:body3/extrude2/sketch1/start']),{faces:['inst3:body3/extrude2/sketch1/end','inst4:body3/extrude2/sketch1/start']});
 assert.match(A.constraintFaces(['inst3:a','inst3:b']).problem.en,/^Both faces are on inst3/);
 assert.match(A.constraintFaces(['inst3:a']).problem.en,/^Select exactly two faces/);
 assert.match(A.constraintFaces(['a','inst4:b']).problem.en,/each names its instance/);
 const doc={conditions:[{id:'bc9',unresolved:[{reason:'replaced',part:'partdef1',candidates:['inst4:body3/extrude2/sketch1/end']}]}],
  constraints:[{id:'ac7',unresolved:[{reason:'deleted',candidates:[]}]},{id:'ac8',unresolved:[]}]};
 assert.deepEqual(A.unresolvedItems(doc),[{owner:'bc9',kind:'condition',index:0,reason:'replaced',part:'partdef1',candidates:['inst4:body3/extrude2/sketch1/end']},
  {owner:'ac7',kind:'constraint',index:0,reason:'deleted',part:null,candidates:[]}]);
 assert.deepEqual(A.ASSEMBLY_LABELS.addConstraint('mate'),{en:'Add mate constraint',ko:'맞댐 구속 추가'});
});

test('a replacement is offered the new part\'s face names from the reply, unqualified',async()=>{
 const A=await import(base+'workspace-cad-assembly-panel.mjs');
 const reply={bodies:[{id:'inst3:body3',instance:'inst3',part:'partdef1',face_table:[{reference:'inst3:body3/extrude2/sketch1/start'},{reference:'?inst3:body3/7'}]},
  {id:'inst5:body3',instance:'inst5',part:'partdef1',face_table:[{reference:'inst5:body3/extrude2/sketch1/start'},{reference:'inst5:body3/extrude2/sketch1/end'}]},
  {id:'inst4:body3',instance:'inst4',part:'partdef2',face_table:[{reference:'inst4:body3/x'}]}]};
 assert.deepEqual(A.partReferences(reply,'partdef1'),['body3/extrude2/sketch1/start','body3/extrude2/sketch1/end'],'unique, unnamed faces left out');
 assert.deepEqual(A.partReferences(reply.bodies,'partdef2'),['body3/x']);
 assert.equal(A.partReferences(reply,'partdef9'),null,'no instance of it in the reply');
 assert.equal(A.partReferences(null,'partdef1'),null);
});

test('a part definition with no instance in the reply is replayed alone for its face names',async()=>{
 const A=await import(base+'workspace-cad-assembly-panel.mjs');
 const fs=require('node:fs'),path=require('node:path');
 const doc=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8'));
 const placed={bodies:[{id:'inst4:body3',instance:'inst4',part:'partdef2',face_table:[{reference:'inst4:body3/extrude2/sketch1/end'}]}]};
 const asked=[];
 const request=async(url,body)=>{asked.push([url,body]);return {ok:true,bodies:[{id:'body3',face_table:[{reference:'body3/extrude2/sketch1/start'},{reference:'body3/extrude2/sketch1/end'},{reference:'?body3/7'}]}]};};
 // a part placed in the reply: its references, no request
 assert.deepEqual(await A.partDefinitionReferences(doc,'partdef2',{faceTables:placed,request}),['body3/extrude2/sketch1/end']);
 assert.equal(asked.length,0);
 // no instance of partdef1 in the reply (as after Duplicate its part): one replay of it as a part document
 assert.deepEqual(await A.partDefinitionReferences(doc,'partdef1',{faceTables:placed,request}),['body3/extrude2/sketch1/start','body3/extrude2/sketch1/end']);
 assert.equal(asked.length,1);
 const [url,{doc:partDoc}]=asked[0],def=doc.parts.find(p=>p.id==='partdef1');
 assert.equal(url,'/api/model3d/cad/replay');
 assert.equal(partDoc.kind,undefined,'a part document');
 assert.equal(partDoc.version,13);assert.equal(partDoc.unit,doc.unit);assert.deepEqual(partDoc.commands,def.commands);
 // a refused or failed replay, no request function, or an unknown part: no candidates
 assert.equal(await A.partDefinitionReferences(doc,'partdef1',{request:async()=>({ok:false,refused:'x'})}),null);
 assert.equal(await A.partDefinitionReferences(doc,'partdef1',{request:async()=>{throw new Error('offline');}}),null);
 assert.equal(await A.partDefinitionReferences(doc,'partdef1',{}),null);
 assert.equal(await A.partDefinitionReferences(doc,'partdef9',{request}),null);
});

test('the panels drive the document operations: a move keeps free motions, an offset moves along the normal',async()=>{
 const A=await import(base+'workspace-cad-assembly.mjs'),I=await import(base+'workspace-cad-instances.mjs');
 const fs=require('node:fs'),path=require('node:path');
 // the version 13 fixture at the current version (16): operations take a document of the current version
 const doc={...JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8')),version:16};
 const faces=[['body3/extrude2/sketch1/start',{point_mm:[0,0,0],normal:[0,0,-1]}],['body3/extrude2/sketch1/end',{point_mm:[0,0,5],normal:[0,0,1]}]];
 const tables={bodies:doc.instances.map(x=>({id:`${x.id}:body3`,instance:x.id,part:x.part,face_table:faces.map(([r,g])=>({reference:`${x.id}:${r}`,surface:'plane',geometry:g}))}))};
 // what the placement form hands over (placementOf) and what the operation writes back
 const moved=A.setCadPlacement(doc,'inst4',I.placementOf([7,3,20],null),tables);
 assert.deepEqual(moved.instances.find(i=>i.id==='inst4').placement,{translation:[7,3,5]});
 const turned=A.setCadPlacement(doc,'inst4',I.placementOf([5,0,5],{axis:[0,0,1],angle:270}),tables);
 assert.deepEqual(turned.instances.find(i=>i.id==='inst4').placement,{translation:[5,0,5],rotation:{axis:[0,0,-1],angle:90}},'270° about z is written as 90° about -z, a free turn about the mate normal');
});

test('an assembly\'s bodies and their entries: part defaults overridden per instance',async()=>{
 const M=await import(base+'workspace-cad-materials.mjs');
 const fs=require('node:fs'),path=require('node:path');
 const doc=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8'));
 assert.deepEqual(M.modelBodies(doc).map(b=>b.body),['inst3:body3','inst4:body3','inst5:body3']);
 const a={...doc,bodies:[{body:'partdef1:body3',material:'mat9',heat_source_density:5},{body:'inst5:body3',heat_source_density:7}]};
 assert.deepEqual(M.bodyEntry(a,'inst3:body3'),{body:'inst3:body3',material:'mat9',heat_source_density:5},'the part default');
 assert.deepEqual(M.bodyEntry(a,'inst5:body3'),{body:'inst5:body3',material:'mat9',heat_source_density:7},'overridden field by field');
 assert.equal(M.bodyEntry(a,'inst4:body3'),null,'no entry for the heater');
 assert.deepEqual(M.bodyRows(a).map(r=>[r.body,r.material,r.heat_source_density]),[['inst3:body3','mat9',5],['inst4:body3',null,0],['inst5:body3','mat9',7]]);
});

test('an assembly edit is replayed as it is: no part-document face transfer, conditions kept',async()=>{
 const fs=require('node:fs'),path=require('node:path');
 const T=await import(base+'workspace-cad-tree.mjs'),D=await import(base+'workspace-cad-document.mjs');
 const M=await import(base+'workspace-model3d.mjs'),H=await import(base+'workspace-cad-history.mjs');
 const doc=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8'));
 const h=new M.Model3dHistory(doc,undefined,H.OPEN_LABEL);
 const asked=[],reply={ok:true,bodies:[]};
 const request=async(url,body)=>{asked.push(body.doc);return reply;};
 // the unit changes every length, so movesGeometry holds, but an assembly's references stay as they were
 const cm=D.changeCadUnit(doc,'cm');
 const out=await T.runCadEdit({history:h,doc,reply,request,label:{en:'cm',ko:'cm'}},cm);
 assert.equal(out.status,'recorded');
 assert.equal(asked.length,1,'one replay, of the edit itself');
 assert.deepEqual(out.doc.conditions,doc.conditions);
 assert.deepEqual(out.doc.conditions[0].unresolved,[]);
});

