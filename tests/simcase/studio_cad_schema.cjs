// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 4 (docs/packages/simcase/cad_document_v4.md): reading, upgrading versions
// 1-3, refusal codes with JSON pointers, and the same answers from the native worker.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const root='../../packages/simcase/src/simcase/studio/static/';
const WORKER=process.env.OPENPHYSICS_CAD_WORKER;
let S,D,T,M;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');D=await import(root+'workspace-cad-document.mjs');
 T=await import(root+'workspace-cad-topology.mjs');M=await import(root+'workspace-model3d-session.mjs');
});
const prefix='body1/extrude1/sketch1/',side=id=>prefix+'side/'+id;

function plate(version=1,unit='mm'){
 const k=unit==='m'?1e-3:1;
 return {format:'openphysics-cad',version,name:'Plate',unit,commands:[
  {op:'sketch',id:'sketch1',plane:'XY',
   points:[['a',0,0],['b',20,0],['c',20,10],['d',0,10]].map(([id,x,y])=>({id,xy:[x*k,y*k]})),
   lines:[['bottom','a','b'],['right','b','c'],['top','c','d'],['left','d','a']].map(([id,start,end])=>({id,start,end})),
   constraints:[{id:'origin',kind:'origin',point:'a'},{id:'h-bottom',kind:'horizontal',line:'bottom'},{id:'v-right',kind:'vertical',line:'right'},
    {id:'h-top',kind:'horizontal',line:'top'},{id:'v-left',kind:'vertical',line:'left'},
    {id:'width',kind:'length',line:'bottom',value:20*k},{id:'height',kind:'length',line:'right',value:10*k}]},
  {op:'extrude',id:'extrude1',sketch:'sketch1',body:'body1',depth:5*k}]};
}
/** The version 1-3 documents the upgrade must keep: plain, dimension edits, conditions, split, pending, metres. */
function legacyFixtures(){
 const v1=plate(1),edited={...plate(1),commands:[...plate(1).commands,
  {op:'set_dimension',target:'width',value:30},{op:'set_dimension',target:'height',value:12},{op:'set_dimension',target:'width',value:25}]};
 const v2={...plate(2),fixed_temperatures:[{face:prefix+'start',kelvin:300},{face:prefix+'end',kelvin:320}]};
 const split={...plate(3),commands:[...plate(3).commands,{op:'split_side',line:'bottom',children:['part1','part2']}],
  fixed_temperatures:[{face:side('part2'),kelvin:300},{face:side('top'),kelvin:320}]};
 const pending={...plate(3),commands:[...plate(3).commands,{op:'split_side',line:'bottom',children:['part1','part2']}],
  fixed_temperatures:[{face:side('top'),kelvin:320}],
  pending_temperatures:[{face:side('bottom'),kelvin:300,reason:'split',candidates:[side('part1'),side('part2')]}]};
 const metres={...plate(2,'m'),fixed_temperatures:[{face:side('right'),kelvin:310}]};
 return {v1,edited,v2,split,pending,metres};
}

test('a version 1-3 file is upgraded in memory as the contract says',()=>{
 const f=legacyFixtures();
 const v1=S.readCadDocument(f.v1);
 assert.deepEqual(Object.keys(v1),['format','version','name','unit','next_id','workplanes','commands','conditions']);
 assert.equal(v1.version,4);assert.equal(v1.next_id,2);assert.deepEqual(v1.workplanes,[]);assert.deepEqual(v1.conditions,[]);
 assert.deepEqual(v1.commands,f.v1.commands);
 // the last set_dimension of each target is folded into its constraint and the commands are dropped
 const edited=S.readCadDocument(f.edited);
 assert.deepEqual(D.cadDimensions(edited),new Map([['width',25],['height',12]]));
 assert.ok(edited.commands.every(c=>c.op!=='set_dimension'));assert.equal(edited.commands.length,2);
 assert.equal(f.edited.commands.length,5,'the input is left unchanged');
 assert.deepEqual(S.readCadDocument(f.v2).conditions,[
  {id:'bc2',kind:'fixed_temperature',kelvin:300,faces:[prefix+'start'],unresolved:[]},
  {id:'bc3',kind:'fixed_temperature',kelvin:320,faces:[prefix+'end'],unresolved:[]}]);
 // next_id is one more than the largest integer suffix (part2), then the split and the conditions take IDs
 const pending=S.readCadDocument(f.pending);
 assert.deepEqual(pending.commands.at(-1),{op:'split_side',id:'split3',line:'bottom',children:['part1','part2']});
 assert.deepEqual(pending.conditions,[
  {id:'bc4',kind:'fixed_temperature',kelvin:320,faces:[side('top')],unresolved:[]},
  {id:'bc5',kind:'fixed_temperature',kelvin:300,faces:[],unresolved:[{face:side('bottom'),reason:'split',candidates:[side('part1'),side('part2')]}]}]);
 assert.equal(pending.next_id,6);
 // the per-face view gives back exactly the version 3 lists
 for(const doc of Object.values(f)){
  const items=S.conditionItems(S.readCadDocument(doc));
  assert.deepEqual(items.fixed.map(({face,kelvin})=>({face,kelvin})),doc.fixed_temperatures??[]);
  assert.deepEqual(items.pending.map(({id,...p})=>p),doc.pending_temperatures??[]);
 }
 // an imported suffix beyond 2^53-1 cannot collide with a generated name and does not raise next_id
 const big=plate(1);big.commands[0].id='sketch99999999999999999999';big.commands[1].sketch=big.commands[0].id;
 assert.equal(S.readCadDocument(big).next_id,2);
});

test('saving writes version 4 and reopening keeps the document byte for byte',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const upgraded=S.readCadDocument(doc),text=M.writeModel3dSession(upgraded);
  assert.equal(JSON.parse(text).document.version,4);
  const back=M.readModel3dSession(JSON.parse(text)).document;
  assert.equal(JSON.stringify(back),JSON.stringify(upgraded));
  assert.deepEqual(S.readCadDocument(back),upgraded,'reading a version 4 file is the identity');
 }
 // a session holding a version 1-3 document opens as version 4
 const old={format:'openphysics-studio-session',version:1,application:'model3d',document:legacyFixtures().pending};
 assert.equal(M.readModel3dSession(old).document.version,4);
 assert.throws(()=>M.writeModel3dSession(legacyFixtures().v2),e=>e.code==='CAD_VERSION'&&/unsupported CAD/.test(e.message));
});

test('a newer version is refused by version and nothing is loaded',()=>{
 const newer={...S.readCadDocument(plate(1)),version:5,anything:'new'};
 assert.throws(()=>S.readCadDocument(newer),e=>e.code==='CAD_VERSION_NEWER'&&e.path==='/version'&&/version 5/.test(e.message));
 const file={format:'openphysics-studio-session',version:1,application:'model3d',document:newer};
 assert.throws(()=>M.readModel3dSession(file),e=>e.code==='CAD_VERSION_NEWER'&&/newer Studio/.test(e.message));
 for(const version of [0,'4',4.5,null])
  assert.throws(()=>S.readCadDocument({...plate(1),version}),e=>e.code==='CAD_VERSION'&&e.path==='/version');
});

/** Documents with one error each, with the code and JSON pointer both readers must give. */
function refusals(){
 const v4=()=>S.readCadDocument(legacyFixtures().v2),out=[];
 const add=(name,change,code,path)=>{const doc=v4();change(doc);out.push({name,doc,code,path});};
 add('unknown top-level key',d=>{d.colour='red';},'CAD_SCHEMA','/colour');
 add('missing next_id',d=>{delete d.next_id;},'CAD_SCHEMA','/next_id');
 add('unknown point key',d=>{d.commands[0].points[1].z=0;},'CAD_SCHEMA','/commands/0/points/1/z');
 add('wrong coordinate type',d=>{d.commands[0].points[2].xy=[1,'2'];},'CAD_SCHEMA','/commands/0/points/2/xy/1');
 add('set_dimension in version 4',d=>{d.commands.push({op:'set_dimension',target:'width',value:3});},'CAD_SCHEMA','/commands/2/op');
 add('split_side without id',d=>{d.commands.push({op:'split_side',line:'bottom',children:['p8','p9']});},'CAD_SCHEMA','/commands/2/id');
 add('unknown condition key',d=>{d.conditions[1].note='x';},'CAD_SCHEMA','/conditions/1/note');
 add('unknown unresolved reason',d=>{d.conditions[0].unresolved=[{face:prefix+'end',reason:'moved',candidates:[]}];},'CAD_SCHEMA','/conditions/0/unresolved/0/reason');
 add('invalid id',d=>{d.commands[0].lines[3].id='left side';for(const r of d.commands[0].constraints)if(r.line==='left')r.line='left side';},'CAD_ID_INVALID','/commands/0/lines/3/id');
 add('slash in id',d=>{d.conditions[0].id='bc/2';},'CAD_ID_INVALID','/conditions/0/id');
 add('duplicate across kinds',d=>{d.conditions[1].id='width';},'CAD_ID_DUPLICATE','/conditions/1/id');
 add('dangling line end',d=>{d.commands[0].lines[0].end='z';},'CAD_ID_UNKNOWN','/commands/0/lines/0/end');
 add('dangling extrusion sketch',d=>{d.commands[1].sketch='sketch9';},'CAD_ID_UNKNOWN','/commands/1/sketch');
 add('dangling plane',d=>{d.commands[0].plane='wp7';},'CAD_ID_UNKNOWN','/commands/0/plane');
 add('unknown unit',d=>{d.unit='ft';},'CAD_UNIT','/unit');
 add('length below bounds',d=>{d.commands[0].constraints[5].value=1e-6;},'CAD_RANGE','/commands/0/constraints/5/value');
 add('point beyond bounds after conversion',d=>{d.unit='in';d.commands[0].points[1].xy=[50000,0];},'CAD_RANGE','/commands/0/points/1/xy');
 add('depth above bounds',d=>{d.commands[1].depth=2e6;},'CAD_RANGE','/commands/1/depth');
 add('temperature above bounds',d=>{d.conditions[1].kelvin=2001;},'CAD_RANGE','/conditions/1/kelvin');
 add('degenerate workplane',d=>{d.workplanes.push({id:'wp9',origin:[0,0,0],x_axis:[1,0,0],normal:[1,1e-12,0]});},'CAD_PLANE_INVALID','/workplanes/0');
 add('zero workplane axis',d=>{d.workplanes.push({id:'wp9',origin:[0,0,0],x_axis:[0,0,0],normal:[0,0,1]});},'CAD_PLANE_INVALID','/workplanes/0');
 add('face-attached workplane',d=>{d.workplanes.push({id:'wp9',on_face:prefix+'end'});},'CAD_PLANE_UNSUPPORTED','/workplanes/0/on_face');
 add('face in two conditions',d=>{d.conditions[1].faces.push(prefix+'start');},'CAD_CONDITION_OVERLAP','/conditions/1/faces/1');
 add('face listed twice',d=>{d.conditions[1].faces.push(prefix+'end');},'CAD_SCHEMA','/conditions/1/faces');
 return out;
}

test('document errors carry a stable code and a JSON pointer',()=>{
 for(const {name,doc,code,path} of refusals())
  assert.throws(()=>S.readCadDocument(doc),e=>e instanceof S.CadDocumentError&&e.code===code&&e.path===path,name);
 // legacy files: the version 1-3 rules and a dimension edit naming nothing
 const v1={...plate(1),fixed_temperatures:[{face:prefix+'end',kelvin:300}]};
 assert.throws(()=>S.readCadDocument(v1),e=>e.code==='CAD_VERSION'&&/boundary condition/.test(e.message));
 assert.throws(()=>S.readCadDocument({...plate(2),commands:[...plate(2).commands,{op:'split_side',line:'bottom',children:['x1','x2']}]}),
  e=>e.code==='CAD_VERSION'&&/face edits/.test(e.message));
 assert.throws(()=>S.readCadDocument({...plate(1),commands:[...plate(1).commands,{op:'set_dimension',target:'depth',value:3}]}),
  e=>e.code==='CAD_ID_UNKNOWN'&&e.path==='/commands/2/target');
 assert.throws(()=>S.readCadDocument({...plate(1),unit:'cm'}),e=>e.code==='CAD_UNIT','cm and in are version 4 units');
});

test('units, workplanes and multi-face conditions that version 4 allows are kept',()=>{
 const doc=S.readCadDocument(plate(1));
 for(const unit of Object.keys(S.CAD_UNITS))assert.deepEqual(S.validateCadDocument({...doc,unit}),{...doc,unit});
 assert.deepEqual(S.CAD_UNITS,{mm:1,cm:10,m:1000,in:25.4});
 const planes={...doc,workplanes:[{id:'wp2',origin:[1,2,3],x_axis:[0,2,0],normal:[0,0,-3]}],
  commands:[{...doc.commands[0],plane:'wp2'},doc.commands[1]]};
 for(const plane of ['XY','YZ','ZX','wp2']){
  const d=structuredClone(planes);d.commands[0].plane=plane;
  assert.deepEqual(M.readModel3dSession(JSON.parse(M.writeModel3dSession(d))).document,d);
 }
 // the built-in planes are right-handed: x × y = normal
 for(const {x_axis:[a,b,c],y_axis:[d,e,f],normal} of Object.values(S.CAD_PLANES))assert.deepEqual([b*f-c*e,c*d-a*f,a*e-b*d],normal);
 const both={...doc,conditions:[{id:'bc2',kind:'fixed_temperature',kelvin:300,faces:[side('bottom'),side('top')],unresolved:[]},
  {id:'bc3',kind:'fixed_temperature',kelvin:320,faces:[],unresolved:[]}]};
 assert.deepEqual(S.readCadDocument(both),both);
 assert.deepEqual(S.withConditionItems(both,S.conditionItems(both).fixed,[]),both,'the per-face view round-trips');
});

test('new IDs come from next_id and are never reused',()=>{
 let doc=D.extrudeCad(D.drawCadRectangle(D.blankCadDocument(),[0,0],[20,10]),5);
 assert.deepEqual([doc.commands[0].id,doc.commands[1].id,doc.commands[1].body,doc.next_id],['sketch1','extrude2','body3',4]);
 const pre=[doc.commands[1].body,doc.commands[1].id,doc.commands[0].id,''].join('/');
 const split=T.partitionSide(doc,pre+'side/bottom'),cmd=split.commands.at(-1);
 assert.deepEqual([cmd.id,...cmd.children,split.next_id],['split4','part5','part6',7]);
 const merged=T.partitionSide(split,pre+'side/part5'),again=T.partitionSide(merged,pre+'side/bottom');
 assert.deepEqual(again.commands.at(-1).children,['part8','part9'],'a merged split leaves its child IDs unused');
 const allocated=S.allocateIds({...doc,next_id:1},['sketch','x']);
 assert.deepEqual(allocated.ids,['sketch2','x3'],'an ID already in the document is skipped');
 doc=D.setCadTemperature(doc,pre+'end',300);
 assert.deepEqual(doc.conditions,[{id:'bc4',kind:'fixed_temperature',kelvin:300,faces:[pre+'end'],unresolved:[]}]);
 for(const d of [doc,split,merged,again])S.validateCadDocument(d);
});

test('saved heat runs keep their embedded document at version 2, 3 or 4',()=>{
 return import(root+'workspace-cad-heat-record.mjs').then(({isCadHeatRecord})=>{
  const f=legacyFixtures(),start=prefix+'start',end=prefix+'end';
  const record=document=>({result:'cad-steady-heat-v1',run:'r',mesh_key:'a'.repeat(64),document,settings:{h_mm:2,conductivity:10},
   mesh:{nodes:8,tetrahedra:6},maps:'not kept',values:{centre_k:310,centre_mm:[10,5,2.5],minimum_k:300,maximum_k:320,balance_w:0,
    outward_w:Object.fromEntries(S.conditionItems(document).fixed.map(c=>[c.face,1]))}});
  for(const doc of [f.v2,f.split,S.readCadDocument(f.v2),S.readCadDocument(f.split)])assert.ok(isCadHeatRecord(record(doc)));
  assert.equal(record(S.readCadDocument(f.v2)).values.outward_w[start],1);assert.ok(end);
  for(const doc of [f.pending,S.readCadDocument(f.pending),f.v1,{...S.readCadDocument(f.v2),version:5}])assert.equal(isCadHeatRecord(record(doc)),false);
 });
});

function replay(doc,plc=false){
 const job=spawnSync(WORKER,plc?['--plc']:[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}

test('the worker refuses each document error with the same code and pointer',{skip:!WORKER},()=>{
 for(const {name,doc,code,path} of refusals()){
  const r=replay(doc);assert.equal(r.ok,false,name);
  assert.deepEqual({code:r.code,path:r.path},{code,path},name);
 }
 const newer=replay({...S.readCadDocument(plate(1)),version:5});
 assert.deepEqual([newer.code,newer.path],['CAD_VERSION_NEWER','/version']);
});

test('an upgraded file replays with the same measures and resolved references as the original',{skip:!WORKER},()=>{
 for(const [name,doc] of Object.entries(legacyFixtures())){
  const before=replay(doc),upgraded=S.readCadDocument(doc),after=replay(upgraded);
  assert.ok(before.ok,name+': '+before.refused);
  assert.deepEqual(after,before,name);
  const resaved=M.readModel3dSession(JSON.parse(M.writeModel3dSession(upgraded))).document;
  assert.deepEqual(replay(resaved),before,name);
  if(name!=='pending')assert.deepEqual(replay(upgraded,true),replay(doc,true),name+' boundary');
 }
 const edited=replay(legacyFixtures().edited);assert.equal(edited.measure.volume,25*12*5);
});

test('the worker builds XY only and blocks meshing an unresolved condition',{skip:!WORKER},()=>{
 const doc=S.readCadDocument(plate(1));
 for(const plane of ['YZ','ZX']){
  const r=replay({...doc,commands:[{...doc.commands[0],plane},doc.commands[1]]});
  assert.deepEqual([r.ok,r.code,r.path],[false,'CAD_PLANE_UNSUPPORTED','/commands/0/plane']);
 }
 const wp={...doc,workplanes:[{id:'wp2',origin:[0,0,0],x_axis:[1,0,0],normal:[0,0,1]}],commands:[{...doc.commands[0],plane:'wp2'},doc.commands[1]]};
 assert.equal(replay(wp).code,'CAD_PLANE_UNSUPPORTED');
 for(const unit of ['cm','in']){
  const r=replay({...doc,unit});assert.ok(r.ok,r.refused);
  const k=S.CAD_UNITS[unit];assert.ok(Math.abs(r.measure.volume-1000*k**3)<=1e-9*1000*k**3);
 }
 const pending=S.readCadDocument(legacyFixtures().pending);
 assert.ok(replay(pending).ok);
 const mesh=replay(pending,true);
 assert.deepEqual([mesh.ok,mesh.code,mesh.path],[false,'CAD_UNRESOLVED','/conditions/1/unresolved']);
 assert.match(mesh.refused,/Reselect unresolved/);
 const stale=structuredClone(pending);stale.conditions[1].unresolved[0].candidates=[side('gone')];
 const r=replay(stale);assert.deepEqual([r.ok,r.code,r.path],[false,'CAD_REF_UNRESOLVED','/conditions/1/unresolved/0']);
});

const UNITS=['mm','cm','m','in'];
const rel=(a,b)=>Math.abs(a-b)/Math.max(Math.abs(b),1e-300);
/** Every stored length of a document, in document order, with its path. */
function lengths(doc){
 const out=[];
 doc.workplanes.forEach((w,i)=>w.origin.forEach((v,k)=>out.push([`/workplanes/${i}/origin/${k}`,v])));
 doc.commands.forEach((c,i)=>{
  if(c.op==='sketch'){c.points.forEach((p,j)=>p.xy.forEach((v,k)=>out.push([`/commands/${i}/points/${j}/xy/${k}`,v])));
   c.constraints.forEach((r,j)=>{if(r.kind==='length')out.push([`/commands/${i}/constraints/${j}/value`,r.value]);});}
  else if(c.op==='extrude')out.push([`/commands/${i}/depth`,c.depth]);
 });
 return out;
}

test('a unit change multiplies every stored length by the exact factor ratio and nothing else',()=>{
 const base=S.readCadDocument(legacyFixtures().pending);
 base.workplanes.push({id:'wp9',origin:[1.5,-2,3e3],x_axis:[1,0,0],normal:[0,0,1]});
 for(const to of UNITS){
  const doc=D.changeCadUnit(base,to);S.validateCadDocument(doc);
  assert.equal(doc.unit,to);
  const k=S.CAD_UNITS.mm/S.CAD_UNITS[to];
  for(const [[path,v],[,w]] of lengths(base).map((x,i)=>[x,lengths(doc)[i]]))
   assert.ok(rel(w,v*k)<=2*Number.EPSILON||v===0,`${to} ${path}: ${w} vs ${v*k}`);
  // directions, temperatures, IDs and references are unchanged
  const strip=d=>JSON.stringify({...d,unit:null,workplanes:d.workplanes.map(w=>({...w,origin:null})),
   commands:d.commands.map(c=>c.op==='sketch'?{...c,points:c.points.map(p=>({...p,xy:null})),
    constraints:c.constraints.map(r=>r.kind==='length'?{...r,value:null}:r)}:c.op==='extrude'?{...c,depth:null}:c)});
  assert.equal(strip(doc),strip(base),to);
 }
 assert.equal(D.changeCadUnit(base,'mm'),base,'the same unit is no edit');
 assert.throws(()=>D.changeCadUnit(base,'ft'),e=>e.code==='CAD_UNIT');
 for(const a of UNITS)for(const b of UNITS){
  const there=D.changeCadUnit(base,a),back=D.changeCadUnit(D.changeCadUnit(there,b),a);
  for(const [[path,v],[,w]] of lengths(there).map((x,i)=>[x,lengths(back)[i]]))
   assert.ok(v===w||rel(w,v)<=1e-12,`${a}->${b}->${a} ${path}`);
 }
});

test('a unit change is one undo step that restores the byte-identical document',async()=>{
 const {Model3dHistory}=await import(root+'workspace-model3d.mjs');
 const doc=S.readCadDocument(legacyFixtures().pending),history=new Model3dHistory(doc),text=JSON.stringify(doc);
 const inches=D.changeCadUnit(doc,'in');assert.ok(history.record(inches));
 assert.equal(JSON.stringify(history.undo()),text);assert.equal(history.canUndo,false);
 assert.equal(JSON.stringify(history.redo()),JSON.stringify(inches));
});

test('the worker gives the same vertices, faces, volume and conditions in every unit',{skip:!WORKER},()=>{
 const base=S.readCadDocument(legacyFixtures().split),mm=replay(base);assert.ok(mm.ok,mm.refused);
 const close=(a,b,what)=>assert.ok(rel(a,b)<=1e-12||Math.abs(a-b)<=1e-12*Math.max(...mm.measure.bbox.max.map(Math.abs)),`${what}: ${a} vs ${b}`);
 const same=(r,what)=>{
  assert.ok(r.ok,r.refused);close(r.measure.volume,mm.measure.volume,what+' volume');
  assert.deepEqual(r.prescribed_temperature,mm.prescribed_temperature,what);
  assert.deepEqual(r.face_table.map(f=>f.reference),mm.face_table.map(f=>f.reference),what);
  r.face_table.forEach((f,i)=>{close(f.area_mm2,mm.face_table[i].area_mm2,what+' area');
   f.centroid_mm.forEach((c,k)=>close(c,mm.face_table[i].centroid_mm[k],what+' centroid'));});
  assert.equal(r.mesh.vertices_mm.length,mm.mesh.vertices_mm.length,what);
  const flat=x=>x.flat(Infinity),mine=flat(r.mesh.vertices_mm),ref=flat(mm.mesh.vertices_mm);
  assert.equal(mine.length,ref.length,what);mine.forEach((v,i)=>close(v,ref[i],what+' vertex'));
 };
 for(const a of UNITS){
  const there=D.changeCadUnit(base,a);same(replay(there),'mm->'+a);
  for(const b of UNITS)same(replay(D.changeCadUnit(D.changeCadUnit(there,b),a)),`${a}->${b}->${a}`);
 }
});
