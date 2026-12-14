// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 13 (docs/packages/simcase/cad_document_v13.md sections 6 and 8): the editing
// operations of an assembly from track A's module. Each leaves its input unchanged, returns {doc, id}
// when it makes a new ID, and its result is checked by the reader.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,A,P;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');A=await import(root+'workspace-cad-assembly.mjs');P=await import(root+'workspace-cad-physics.mjs');
});
// the version 13 fixture, read as Studio reads it: upgraded to the current version (14)
const fixture=()=>S.readCadDocument(JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8')));
const text=doc=>JSON.stringify(doc);
const refused=(fn,code,params)=>assert.throws(fn,e=>{assert.equal(e.code,code);if(params)assert.deepEqual(e.params,params);return true;});
/** A part document of the plate of the fixture, with physics, a condition and a sweep. */
function plateDocument(){
 const a=fixture(),p=a.parts[0];
 return {format:'openphysics-cad',version:S.CAD_DOCUMENT_VERSION,name:'Plate',unit:'mm',next_id:12,files:[],workplanes:[],commands:p.commands,
  materials:[{id:'mat4',name:'Copper',thermal_conductivity:390}],bodies:[{body:'body3',material:'mat4',heat_source_density:5}],interfaces:[],
  conditions:[{id:'bc5',kind:'fixed_temperature',kelvin:300,faces:['body3/extrude2/sketch1/start'],
   unresolved:[{face:'body3/extrude2/sketch1/side/left',reason:'split',candidates:['body3/extrude2/sketch1/end']}]}],
  studies:[{id:'study6',name:'Width',kind:'sweep',parameter:{kind:'dimension',sketch:'sketch1',constraint:'width'},values:[10,20]},
   {id:'study7',name:'Source',kind:'sweep',parameter:{kind:'body',body:'body3',key:'heat_source_density'},values:[1,2]}]};
}

test('makeCadAssembly: one part definition, one fixed instance at the identity, physics qualified by it',()=>{
 const part=plateDocument(),before=text(part);
 const doc=A.makeCadAssembly(part);
 assert.equal(text(part),before);
 assert.deepEqual(Object.keys(doc),['format','version','kind','name','unit','next_id','parts','instances','constraints','materials','bodies','interfaces','conditions','studies']);
 assert.deepEqual(doc.parts.map(p=>p.id),['partdef12']);
 assert.deepEqual(doc.instances,[{id:'inst13',part:'partdef12'}]);
 assert.deepEqual(doc.constraints,[{id:'ac14',kind:'fixed',instance:'inst13'}]);
 assert.equal(doc.next_id,15);
 assert.deepEqual(doc.parts[0].commands,part.commands);assert.equal(doc.parts[0].next_id,12);
 assert.deepEqual(doc.bodies,[{body:'inst13:body3',material:'mat4',heat_source_density:5}]);
 assert.deepEqual(doc.conditions[0].faces,['inst13:body3/extrude2/sketch1/start']);
 assert.deepEqual(doc.conditions[0].unresolved,[{face:'inst13:body3/extrude2/sketch1/side/left',reason:'split',candidates:['inst13:body3/extrude2/sketch1/end']}]);
 assert.deepEqual(doc.studies[0].parameter,{kind:'dimension',part:'partdef12',sketch:'sketch1',constraint:'width'});
 assert.deepEqual(Object.keys(doc.studies[0].parameter),['kind','part','sketch','constraint']);
 assert.deepEqual(doc.studies[1].parameter,{kind:'body',body:'inst13:body3',key:'heat_source_density'});
 refused(()=>A.makeCadAssembly(fixture()),'CAD_SCHEMA');
});

test('insertCadPart, duplicateCadPart and addCadInstance return {doc, id} with IDs from next_id',()=>{
 const doc=fixture(),before=text(doc);
 const inches={...plateDocument(),unit:'in',materials:[],bodies:[],conditions:[],studies:[]};
 const ins=A.insertCadPart(doc,inches);
 assert.equal(text(doc),before);
 assert.equal(ins.id,'partdef13');assert.equal(ins.doc.next_id,14);
 const added=ins.doc.parts.at(-1);
 assert.deepEqual(Object.keys(added),['id','name','next_id','files','workplanes','commands']);
 assert.equal(added.commands[1].depth,5*25.4,'converted to the assembly unit');
 const dup=A.duplicateCadPart(doc,'partdef1');
 assert.equal(dup.id,'partdef13');assert.deepEqual(dup.doc.parts.map(p=>p.id),['partdef1','partdef13','partdef2']);
 assert.deepEqual(dup.doc.parts[1].commands,doc.parts[0].commands);
 const inst=A.addCadInstance(doc,{part:'partdef2',placement:{translation:[1,2,3]}});
 assert.equal(inst.id,'inst13');
 assert.deepEqual(inst.doc.instances.at(-1),{id:'inst13',part:'partdef2',placement:{translation:[1,2,3]}});
 assert.deepEqual(A.addCadInstance(doc,{part:'partdef1',name:'Lid'}).doc.instances.at(-1),{id:'inst13',name:'Lid',part:'partdef1'});
 refused(()=>A.addCadInstance(doc,{part:'partdef9'}),'CAD_ID_UNKNOWN',{part:'partdef9'});
 assert.throws(()=>A.addCadInstance(doc,{part:'partdef1',placement:{rotation:{axis:[0,0,1],angle:0}}}),e=>e.code==='CAD_SCHEMA'&&e.path==='/instances/3/placement/rotation/angle');
});

test('deleting an instance or a part definition in use is refused with its direct referrers in document order',()=>{
 const doc=fixture();
 refused(()=>A.deleteCadInstance(doc,'inst4'),'CAD_FEATURE_IN_USE',{instance:'inst4',dependents:['ac7','ac8','inst4:body3','~inst4:body3|inst5:body3']});
 refused(()=>A.deleteCadPart(doc,'partdef1'),'CAD_FEATURE_IN_USE',{part:'partdef1',dependents:['inst3','inst5','partdef1:body3']});
 const free=A.addCadInstance(doc,{part:'partdef2'});
 assert.deepEqual(A.deleteCadInstance(free.doc,free.id).instances,doc.instances);
 const loose=A.duplicateCadPart(doc,'partdef2');
 assert.deepEqual(A.deleteCadPart(loose.doc,loose.id).parts,doc.parts);
 refused(()=>A.deleteCadInstance(doc,'inst9'),'CAD_ID_UNKNOWN');
});

test('replacing an instance\'s part leaves its faces unresolved as replaced, with same-named candidates only from the reply',()=>{
 const doc=fixture(),dup=A.duplicateCadPart(doc,'partdef1');
 const out=A.replaceCadInstancePart(dup.doc,'inst3',dup.id,['body3/extrude2/sketch1/start']);
 assert.equal(out.instances[0].part,dup.id);
 assert.deepEqual(out.conditions[0].faces,[]);
 assert.deepEqual(out.conditions[0].unresolved,[{face:'inst3:body3/extrude2/sketch1/start',reason:'replaced',
  candidates:['inst3:body3/extrude2/sketch1/start'],part:'partdef1'}]);
 assert.deepEqual(out.constraints[1].faces,doc.constraints[1].faces,'a constraint keeps its faces in place');
 assert.deepEqual(out.constraints[1].unresolved,[{face:'inst3:body3/extrude2/sketch1/end',reason:'replaced',candidates:[],part:'partdef1'}]);
 assert.deepEqual(A.cadAssemblyNotice(out),{unresolved:['inst3:body3/extrude2/sketch1/start','inst3:body3/extrude2/sketch1/end']});
 // the user's choice resolves a constraint face in place
 const chosen=A.resolveCadConstraintItem(out,'ac7',0,'inst3:body3/extrude2/sketch1/end');
 assert.deepEqual(chosen.constraints[1],doc.constraints[1]);
 refused(()=>A.resolveCadConstraintItem(out,'ac7',0,'inst4:body3/extrude2/sketch1/end'),'CAD_REF_UNRESOLVED');
 refused(()=>A.resolveCadConstraintItem(out,'ac7',1,'inst3:body3/x'),'CAD_ID_UNKNOWN');
 // a body the new part does not make drops the instance's entries and interfaces
 const other=A.replaceCadInstancePart(doc,'inst5','partdef2');
 assert.deepEqual(other.bodies,doc.bodies,'partdef2 also makes body3');
});

test('editing a part definition changes every instance and drops entries of bodies it no longer makes',()=>{
 const doc=fixture();
 const deeper=A.editCadPart(doc,'partdef1',p=>{p.commands[1].depth=7;return p;});
 assert.equal(deeper.parts[0].commands[1].depth,7);
 assert.deepEqual(A.cadAssemblyNotice(deeper),{instances:['inst3','inst5']});
 const renamed=A.editCadPart(doc,'partdef2',p=>{p.commands[1].body='body9';return p;});
 assert.deepEqual(renamed.bodies,[{body:'partdef1:body3',material:'mat9'}]);
 assert.deepEqual(renamed.interfaces,[]);
 assert.deepEqual(A.cadAssemblyNotice(renamed),{instances:['inst4'],bodies:['inst4:body3'],interfaces:[['inst4:body3','inst5:body3']]});
 refused(()=>A.editCadPart(doc,'partdef1',p=>({...p,unit:'m'})),'CAD_UNIT');
 refused(()=>A.editCadPart(doc,'partdef9',p=>p),'CAD_ID_UNKNOWN');
});

test('a part change record moves conditions and constraint faces of every instance through the one rule',()=>{
 const doc=fixture(),start='body3/extrude2/sketch1/start',end='body3/extrude2/sketch1/end';
 // the plate's end face splits in two: a constraint keeps its face in place and gains a split item
 const split=A.applyCadPartChangeRecord(doc,doc,'partdef1',[{from:[end],to:[end+'#1',end+'#2']}]);
 assert.deepEqual(split.constraints[1].faces,doc.constraints[1].faces);
 assert.deepEqual(split.constraints[1].unresolved,[{face:'inst3:'+end,reason:'split',candidates:['inst3:'+end+'#1','inst3:'+end+'#2']}]);
 // the start face is renamed: the condition on inst3 follows; inst4 is another part and is untouched
 const renamed=A.applyCadPartChangeRecord(doc,doc,'partdef1',[{from:[start],to:['body3/extrude2/sketch1/start2']}]);
 assert.deepEqual(renamed.conditions[0].faces,['inst3:body3/extrude2/sketch1/start2']);
 assert.deepEqual(renamed.constraints[2].faces,['inst4:body3/extrude2/sketch1/end','inst5:body3/extrude2/sketch1/start2']);
 // a deleted face: the condition's face becomes unresolved; nothing lands on another face
 const gone=A.applyCadPartChangeRecord(doc,doc,'partdef1',[{from:[start],to:[]}]);
 assert.deepEqual(gone.conditions[0].unresolved,[{face:'inst3:'+start,reason:'deleted',candidates:[]}]);
 assert.deepEqual(gone.constraints[2].unresolved,[{face:'inst5:'+start,reason:'deleted',candidates:[]}]);
});

test('the contact notice lists the pairs that appeared and those lost, in body order',()=>{
 const a={contacts:[{bodies:['inst3:body3','inst4:body3']},{bodies:['inst4:body3','inst5:body3']}]};
 const b={contacts:[{bodies:['inst4:body3','inst5:body3']},{bodies:['inst3:body3','inst5:body3']}]};
 assert.deepEqual(A.cadContactNotice(a,b),{appeared:[['inst3:body3','inst5:body3']],lost:[['inst3:body3','inst4:body3']]});
 assert.deepEqual(A.cadContactNotice(null,null),{appeared:[],lost:[]});
});

/** A protocol 9 reply's bodies for the fixture: each instance body's faces with their geometry in part
 * coordinates (plate and heater extruded 5 mm along +z from the XY plane); `extra` adds faces. */
function faceTables(doc,extra={}){
 const faces=[['body3/extrude2/sketch1/start',{point_mm:[0,0,0],normal:[0,0,-1]}],['body3/extrude2/sketch1/end',{point_mm:[0,0,5],normal:[0,0,1]}]];
 return {bodies:doc.instances.map(x=>({id:`${x.id}:body3`,instance:x.id,part:x.part,face_table:[
  ...faces.map(([r,g])=>({reference:`${x.id}:${r}`,surface:'plane',geometry:g})),
  ...(extra[x.id]??[]).map(([r,surface,g])=>({reference:`${x.id}:${r}`,surface,geometry:g}))]}))};
}

test('diagnostics: a fixed instance and two mates leave the in-plane motions of the mated instances',()=>{
 const doc=fixture();
 const d=A.cadAssemblyDiagnostics(doc,faceTables(doc));
 assert.deepEqual(d,{degrees_of_freedom:6,conflicting:[],redundant:[],free:[
  {instance:'inst4',degrees_of_freedom:3,motions:[{kind:'translation',axis:'x'},{kind:'translation',axis:'y'},{kind:'rotation',axis:'z',point_mm:[5,0,5]}]},
  {instance:'inst5',degrees_of_freedom:3,motions:[{kind:'translation',axis:'x'},{kind:'translation',axis:'y'},{kind:'rotation',axis:'z',point_mm:[0,0,10]}]}]});
 refused(()=>A.cadAssemblyDiagnostics(doc,null),'CAD_SCHEMA');
});

test('setCadPlacement keeps the free motions and puts back what the constraints hold, down the chain',()=>{
 const doc=fixture(),tables=faceTables(doc),before=text(doc);
 const moved=A.setCadPlacement(doc,'inst4',{translation:[7,3,20]},tables);
 assert.equal(text(doc),before);
 assert.deepEqual(moved.instances[1].placement,{translation:[7,3,5]});
 assert.deepEqual(moved.instances[2].placement,{translation:[0,0,10]},'already in place: written as it was');
 // a quarter turn about x is turned back by the smallest angle about the face's point
 const turned=A.setCadPlacement(doc,'inst4',{translation:[5,0,5],rotation:{axis:[1,0,0],angle:90}},tables);
 assert.deepEqual(turned.instances[1].placement,{translation:[5,0,5]});
 // a turn about the mate normal is a free motion and stays
 const spun=A.setCadPlacement(doc,'inst4',{translation:[5,0,5],rotation:{axis:[0,0,1],angle:90}},tables);
 assert.deepEqual(spun.instances[1].placement,{translation:[5,0,5],rotation:{axis:[0,0,1],angle:90}});
 // the identity placement is written as no placement
 const home=A.setCadPlacement(A.addCadInstance(doc,{part:'partdef2',placement:{translation:[1,1,1]}}).doc,'inst13',{},faceTables(A.addCadInstance(doc,{part:'partdef2'}).doc));
 assert.equal(Object.hasOwn(home.instances.at(-1),'placement'),false);
});

test('a constraint that adds nothing is redundant when it holds and conflicting when not; both are kept out',()=>{
 const doc=fixture(),tables=faceTables(doc);
 const twice=A.addCadConstraint(doc,{kind:'fixed',instance:'inst3'},tables);
 assert.equal(twice.id,'ac13');
 assert.deepEqual(twice.doc.constraints.at(-1),{id:'ac13',kind:'fixed',instance:'inst3'});
 assert.deepEqual(A.cadAssemblyDiagnostics(twice.doc,tables).redundant,['ac13']);
 const clash=A.addCadConstraint(doc,{kind:'mate',faces:['inst3:body3/extrude2/sketch1/end','inst5:body3/extrude2/sketch1/start']},tables);
 const d=A.cadAssemblyDiagnostics(clash.doc,tables);
 assert.deepEqual([d.conflicting,d.redundant],[['ac13'],[]]);
 assert.deepEqual(clash.doc.instances,doc.instances,'nothing moves for a conflicting constraint');
 // an offset moves the mated instance along the normal
 const apart=A.editCadConstraint(doc,'ac7',{offset:2},tables);
 assert.deepEqual(apart.constraints[1],{...doc.constraints[1],offset:2});
 assert.deepEqual(apart.instances[1].placement,{translation:[5,0,7]});
 assert.deepEqual(apart.instances[2].placement,{translation:[0,0,12]});
 assert.deepEqual(A.editCadConstraint(apart,'ac7',{offset:0},tables).constraints[1],doc.constraints[1],'an offset of 0 is not written');
 refused(()=>A.editCadConstraint(doc,'ac6',{offset:1},tables),'CAD_SCHEMA');
});

test('concentric axes: two translations and two turns held; a face of the wrong kind is refused',()=>{
 const doc=fixture(),hole='body3/extrude2/sketch1/side/right',pin='body3/extrude2/sketch1/side/left';
 const tables=faceTables(doc,{inst3:[[hole,'cylinder',{axis_point_mm:[10,5,0],axis:[0,0,1]}]],
  inst4:[[pin,'cylinder',{axis_point_mm:[5,5,0],axis:[0,0,-1]}]]});
 const free={...doc,constraints:[doc.constraints[0]]};
 const {doc:axial}=A.addCadConstraint(free,{kind:'concentric',faces:['inst3:'+hole,'inst4:'+pin]},tables);
 assert.deepEqual(axial.instances[1].placement,{translation:[5,0,5]},'pin axis (5,5) placed at x 10, y 5');
 const d=A.cadAssemblyDiagnostics(axial,tables);
 assert.deepEqual(d.free.find(f=>f.instance==='inst4'),{instance:'inst4',degrees_of_freedom:2,
  motions:[{kind:'translation',axis:'z'},{kind:'rotation',axis:'z',point_mm:[10,5,5]}]});
 refused(()=>A.addCadConstraint(free,{kind:'concentric',faces:['inst3:body3/extrude2/sketch1/end','inst4:'+pin]},tables),
  'CAD_ASSEMBLY_FACE',{constraint:'ac13',face:'inst3:body3/extrude2/sketch1/end',surface:'plane'});
});

test('body settings of an assembly: instance bodies override part-level defaults; new entries in that order',()=>{
 const doc=fixture(),before=text(doc);
 assert.deepEqual(P.liveBodies(doc),['inst3:body3','inst4:body3','inst5:body3']);
 const a=P.setBodySettings(doc,['inst5:body3','partdef2:body3'],{mesh_size:0.5});
 assert.equal(text(doc),before);
 assert.deepEqual(a.bodies,[...doc.bodies,{body:'partdef2:body3',mesh_size:0.5},{body:'inst5:body3',mesh_size:0.5}],
  'part-level defaults first, then instance bodies');
 // an entry of an instance body is changed in place; clearing its last field removes it
 const b=P.setBodySettings(doc,['inst4:body3'],{heat_source_density:null});
 assert.deepEqual(b.bodies,[doc.bodies[0]]);
 const c=P.setBodySettings(doc,['partdef1:body3'],{material:null});
 assert.deepEqual(c.bodies,[doc.bodies[1]]);
 refused(()=>P.setBodySettings(doc,['inst9:body3'],{mesh_size:1}),'CAD_ID_UNKNOWN');
 // an interface pair is written in body order (instance order)
 const d=P.setInterfaceState(doc,'inst4:body3','inst3:body3','separated');
 assert.deepEqual(d.interfaces.at(-1),{bodies:['inst3:body3','inst4:body3'],state:'separated'});
});

test('changing the unit of an assembly scales every part definition, translation, offset and length',()=>{
 return import(root+'workspace-cad-document.mjs').then(M=>{
  const doc=fixture();doc.constraints[2].offset=2;
  const cm=M.changeCadUnit(doc,'cm');
  assert.equal(cm.unit,'cm');
  assert.deepEqual(cm.parts.map(p=>p.commands[0].points.map(q=>q.xy)),doc.parts.map(p=>p.commands[0].points.map(q=>q.xy.map(v=>v/10))));
  assert.deepEqual(cm.parts.map(p=>p.commands[1].depth),[0.5,0.5]);
  assert.deepEqual(cm.instances.map(x=>x.placement?.translation??null),[null,[0.5,0,0.5],[0,0,1]]);
  assert.equal(cm.constraints[2].offset,0.2);
  assert.deepEqual(cm.studies[0].values,[1.5,2,2.5],'a sweep of a part dimension is a length');
  assert.deepEqual(cm.bodies,doc.bodies,'no body entry holds a length');
  S.validateCadDocument(cm);
  assert.equal(M.changeCadUnit(doc,'mm'),doc);
 });
});

test('an assembly operation\'s notice is read with cadOperationNotice as well',()=>{
 const doc=fixture(),{doc:withPart}=A.insertCadPart(doc,plateDocument());
 const out=A.replaceCadInstancePart(withPart,'inst3',withPart.parts.at(-1).id);
 assert.deepEqual(P.cadOperationNotice(out),A.cadAssemblyNotice(out));
 assert.notEqual(P.cadOperationNotice(out),null);
});

test('physics operations on an assembly take IDs from its own namespace and qualified faces',()=>{
 const doc=fixture(),before=text(doc);
 const applied=P.applyCondition(doc,['inst5:body3/extrude2/sketch1/end'],'fixed_temperature',{kelvin:350});
 const out=applied.doc??applied;
 assert.equal(text(doc),before);
 assert.deepEqual(out.conditions.at(-1),{id:'bc13',kind:'fixed_temperature',kelvin:350,faces:['inst5:body3/extrude2/sketch1/end'],unresolved:[]});
 assert.equal(out.next_id,14);
 const {doc:withMaterial,id}=P.addMaterial(out,{name:'Aluminium',thermal_conductivity:200});
 assert.equal(id,'mat14');
 const {doc:swept,id:sid}=P.addStudy(withMaterial,{name:'Heater width',kind:'sweep',
  parameter:{kind:'dimension',part:'partdef2',sketch:'sketch1',constraint:'width'},values:[8,10]});
 assert.equal(sid,'study15');
 S.validateCadDocument(swept);
});

/** Rodrigues' rotation matrix of `deg` degrees about `axis` (independent of the module's). */
function turn(axis,deg){
 const n=Math.hypot(...axis),[x,y,z]=axis.map(v=>v/n),a=deg*Math.PI/180,c=Math.cos(a),s=Math.sin(a),C=1-c;
 return [[c+x*x*C,x*y*C-z*s,x*z*C+y*s],[y*x*C+z*s,c+y*y*C,y*z*C-x*s],[z*x*C-y*s,z*y*C+x*s,c+z*z*C]];
}

test('a placement within 1e-9 rad of no turn is written without rotation; near a half turn the axis comes from R + Rᵀ',()=>{
 const P=A.cadPlacementOfMotion;
 // a rounding tail of a solve (E's AS11): no rotation, not a half turn about an arbitrary axis
 assert.deepEqual(P([[1,1.2e-17,-1.39e-17],[-1.2e-17,1,1.2e-17],[1.39e-17,-1.2e-17,1]],[0,0,5]),{translation:[0,0,5]});
 assert.deepEqual(P(turn([1,2,3],1e-8),[0,0,0]),{},'1.7e-10 rad: none');
 const small=P(turn([1,2,3],1e-6),[0,0,0]).rotation;
 assert.ok(Math.abs(small.angle-1e-6)<1e-12&&small.axis.every((v,i)=>Math.abs(v-[1,2,3][i]/Math.hypot(1,2,3))<1e-6));
 // half turns: exact about an axis, and about a slanted axis whose first component is made positive
 assert.deepEqual(P([[1,0,0],[0,-1,0],[0,0,-1]],[0,0,0]),{rotation:{axis:[1,0,0],angle:180}});
 const half=P(turn([-1,2,3],180),[0,0,0]).rotation;
 assert.equal(half.angle,180);
 assert.ok(half.axis.every((v,i)=>Math.abs(v-[1,-2,-3][i]/Math.hypot(1,2,3))<1e-12),JSON.stringify(half.axis));
 // close to a half turn, on both sides of the skew part's threshold, the turn and axis are kept
 for(const deg of [179.9999,179.99999999]){
  const r=P(turn([1,2,3],deg),[0,0,0]).rotation;
  assert.ok(Math.abs(r.angle-deg)<1e-7,`${deg}: ${r.angle}`);
  assert.ok(r.axis.every((v,i)=>Math.abs(v-[1,2,3][i]/Math.hypot(1,2,3))<1e-6),`${deg}: ${JSON.stringify(r.axis)}`);
 }
 assert.equal(P(turn([1,2,3],180-1e-8),[0,0,0]).rotation.angle,180,'within 1e-9 rad of a half turn');
 const mid=P(turn([0.3,-0.2,1],37),[1.25,-3,9]);
 assert.ok(Math.abs(mid.rotation.angle-37)<1e-12);
 assert.deepEqual(mid.translation,[1.25,-3,9]);
});

test('three orthogonal mates turn a 37° instance back to no rotation (AS11): written without rotation and determined',()=>{
 const doc=fixture(),s='body3/extrude2/sketch1/';
 doc.instances[1].placement={translation:[1,2,3],rotation:{axis:[1,2,3],angle:37}};
 doc.constraints=[doc.constraints[0],doc.constraints[1],
  {id:'ac13',kind:'mate',faces:[`inst3:${s}side/left`,`inst4:${s}side/right`],offset:-10},
  {id:'ac14',kind:'mate',faces:[`inst3:${s}side/bottom`,`inst4:${s}side/top`],offset:-10}];
 doc.next_id=15;
 const sides=(w,h)=>[[s+'side/left','plane',{point_mm:[0,0,0],normal:[-1,0,0]}],[s+'side/right','plane',{point_mm:[w,0,0],normal:[1,0,0]}],
  [s+'side/bottom','plane',{point_mm:[0,0,0],normal:[0,-1,0]}],[s+'side/top','plane',{point_mm:[0,h,0],normal:[0,1,0]}]];
 const tables=faceTables(doc,{inst3:sides(20,10),inst4:sides(10,10),inst5:sides(20,10)});
 const solved=A.solveCadAssembly(doc,tables);
 const placed=solved.instances[1].placement;
 assert.deepEqual(Object.keys(placed),['translation'],'no rotation is written');
 assert.ok(placed.translation.every((v,i)=>Math.abs(v-[0,0,5][i])<=1e-12),JSON.stringify(placed));
 const d=A.cadAssemblyDiagnostics(solved,tables);
 assert.deepEqual([d.conflicting,d.redundant],[[],[]]);
 assert.equal(d.free.find(f=>f.instance==='inst4'),undefined,'inst4 is determined');
 // solving again changes nothing
 assert.deepEqual(A.solveCadAssembly(solved,tables).instances,solved.instances);
});
