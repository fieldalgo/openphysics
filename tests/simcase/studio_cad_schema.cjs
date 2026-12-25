// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD documents of versions 6-8 (docs/packages/simcase/cad_document_v6.md to cad_document_v8.md):
// reading, upgrading versions 1-7, refusal codes with JSON pointers, and the same answers from the
// native worker.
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
/** {sha256, bytes} of a text's UTF-8 encoding, from Node's own SHA-256 (an independent check of the reader's). */
const stepDigest=text=>{const b=Buffer.from(text,'utf8');return {sha256:require('node:crypto').createHash('sha256').update(b).digest('hex'),bytes:b.length};};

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

/** A version 15 document from a version 16 one without the version 16 keys: only the version. */
function asV15(doc){
 return {...structuredClone(doc),version:15};
}
/** A version 14 document from a version 15 or 16 one without study meshes: only the version. */
function asV14(doc){
 return {...structuredClone(doc),version:14};
}
/** A version 13 document from a version 14 to 16 one without tables, coupling or study meshes: only the version. */
function asV13(doc){
 return {...structuredClone(doc),version:13};
}
/** A version 12 document from a version 13 to 16 part document: only the version. */
function asV12(doc){
 assert.ok(doc.kind===undefined,'asV12 takes a part document only');
 return {...structuredClone(doc),version:12};
}
/** A version 11 document from a version 12 to 16 one without sweeps: only the version. */
function asV11(doc){
 const out=doc.version>=13?asV12(doc):structuredClone(doc);
 assert.ok(!out.studies.some(x=>x.kind==='sweep'),'asV11 takes version 11 content only');
 return {...out,version:11};
}
/** A version 10 document from a version 11 or 12 one without structural conditions, structural studies,
 * elastic properties or sweeps: only the version. */
function asV10(doc){
 const out=doc.version>=12?asV11(doc):structuredClone(doc);
 assert.ok(!out.conditions.some(c=>S.CAD_STRUCTURAL_KINDS.includes(c.kind))
  &&!out.studies.some(x=>['structural','thermo_structural'].includes(x.kind))
  &&!out.materials.some(m=>S.CAD_ELASTIC_PROPERTIES.some(k=>Object.hasOwn(m,k))),'asV10 takes version 10 content only');
 return {...out,version:10};
}
/** A version 9 document from a version 10 to 12 one without studies or electric conditions: the empty
 * `studies` list is dropped and the version changes. */
function asV9(doc){
 const {studies,...out}=doc.version>=11?asV10(doc):structuredClone(doc);
 assert.ok(!studies.length&&!out.conditions.some(c=>c.kind==='potential')
  &&!out.materials.some(m=>S.CAD_MATERIAL_PROPERTIES.some(k=>Object.hasOwn(m,k))),'asV9 takes version 9 content only');
 return {...out,version:9};
}
/** A version 8 document from a version 9 to 11 one without sweeps or lofts: only the version. */
function asV8(doc){
 const out=doc.version>=10?asV9(doc):structuredClone(doc);
 assert.ok(!out.commands.some(c=>['sweep','loft'].includes(c.op)),'asV8 takes version 8 commands only');
 return {...out,version:8};
}
/** A version 7 document from a version 8 to 11 one without shells, patterns, drafts, sweeps or lofts. */
function asV7(doc){
 const out=doc.version>=9?asV8(doc):structuredClone(doc);
 assert.ok(!out.commands.some(c=>['shell','pattern','draft'].includes(c.op)),'asV7 takes version 7 commands only');
 return {...out,version:7};
}
/** A version 6 document from a version 7 to 11 one without files: the list is dropped. */
function asV6(doc){
 const {files,...out}=doc.version>=8?asV7(doc):structuredClone(doc);
 assert.ok(!files.length,'asV6 drops an empty list only');
 return {...out,version:6};
}
/** A version 5 document from a version 6 to 11 one without physics: the three lists are dropped. */
function asV5(doc){
 const {materials,bodies,interfaces,...out}=doc.version>=7?asV6(doc):structuredClone(doc);
 assert.ok(!materials.length&&!bodies.length&&!interfaces.length,'asV5 drops empty lists only');
 return {...out,version:5};
}
/** A version 4 document from a version 5-11 one: the keys that versions 5-11 add are dropped. */
function asV4(doc){
 const out=doc.version>=6?asV5(doc):structuredClone(doc);out.version=4;
 for(const c of out.commands){
  if(c.op==='sketch'){delete c.arcs;delete c.circles;}
  if(c.op==='extrude'){delete c.operation;delete c.flip;}
 }
 return out;
}
/** The version 5 form of version 1-4 commands (contract section 12), in the writer's key order. */
const v5Commands=commands=>commands.map(c=>c.op==='sketch'?{op:c.op,id:c.id,plane:c.plane,points:c.points,lines:c.lines,arcs:[],circles:[],constraints:c.constraints}
 :c.op==='extrude'?{op:c.op,id:c.id,sketch:c.sketch,body:c.body,operation:'new',depth:c.depth,flip:false}:c);

test('a version 1-3 file is upgraded in memory as the contract says',()=>{
 const f=legacyFixtures();
 const v1=S.readCadDocument(f.v1);
 assert.deepEqual(Object.keys(v1),['format','version','name','unit','next_id','files','workplanes','commands','materials','bodies','interfaces','conditions','studies']);
 assert.equal(v1.version,16);assert.deepEqual(v1.studies,[]);assert.deepEqual(v1.files,[]);assert.equal(v1.next_id,2);assert.deepEqual(v1.workplanes,[]);assert.deepEqual(v1.conditions,[]);
 assert.deepEqual([v1.materials,v1.bodies,v1.interfaces],[[],[],[]]);
 assert.equal(JSON.stringify(v1.commands),JSON.stringify(v5Commands(f.v1.commands)));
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

/** The version 6 form of a version 5 document (version 6 section 11), in the writer's key order. */
const v6Of=({conditions,...rest})=>({...rest,version:6,materials:[],bodies:[],interfaces:[],conditions});
/** The version 7 form of a version 6 document (version 7 section 11), in the writer's key order. */
const v7Of=({format,version,name,unit,next_id,...rest})=>({format,version:7,name,unit,next_id,files:[],...rest});
/** The version 8 form of a version 7 document (version 8 section 9): only the version. */
const v8Of=doc=>({...doc,version:8});
/** The version 9 form of a version 8 document (version 9 section 9): only the version. */
const v9Of=doc=>({...doc,version:9});
/** The version 10 form of a version 9 document (version 10 section 12): the version, and `studies` as []
 * after `conditions`. */
const v10Of=doc=>({...doc,version:10,studies:[]});
/** The version 11 form of a version 10 document (version 11 section 12): only the version. */
const v11Of=doc=>({...doc,version:11});
/** The version 12 form of a version 11 document (version 12 section 12): only the version. */
const v12Of=doc=>({...doc,version:12});
/** The current form of a version 12 document: a part document; versions 13, 14, 15 and 16 change only the version
 * (section 12 of each). */
const currentOf=doc=>({...doc,version:16});

test('a version 4 file is upgraded to version 5, then 6, 7, 8, 9, 10 and 11, exactly as the contracts say',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const v6=S.readCadDocument(doc),v4=asV4(v6),again=S.readCadDocument(v4);
  // version 5: arcs and circles [] on each sketch, operation new and flip false on each extrusion;
  // version 6: the three lists [] after commands; version 7: files [] after next_id; versions 8 and
  // 9: the version only; version 10: studies [] after conditions; version 11: the version only; in the
  // writer's key order; IDs, next_id, workplanes, references and conditions unchanged
  assert.equal(JSON.stringify(again),JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9Of(v8Of(v7Of(v6Of({...v4,version:5,commands:v5Commands(v4.commands)}))))))))));
  assert.equal(JSON.stringify(again),JSON.stringify(v6));
  assert.equal(JSON.stringify(S.upgradeCadDocument(v4)),JSON.stringify(v6));
  assert.equal(v4.version,4,'the input is left unchanged');
 }
 const planes={...asV4(S.readCadDocument(plate(1))),workplanes:[{id:'wp2',origin:[1,2,3],x_axis:[0,2,0],normal:[0,0,-3]}]};
 assert.deepEqual(S.readCadDocument(planes).workplanes,planes.workplanes);
});

test('a version 5 file is upgraded to version 6, then 7, 8, 9, 10 and 11, exactly as the contracts say',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const v6=S.readCadDocument(doc),v5=asV5(v6),again=S.readCadDocument(v5);
  assert.equal(JSON.stringify(again),JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9Of(v8Of(v7Of(v6Of(v5))))))))));
  assert.equal(JSON.stringify(again),JSON.stringify(v6));
  assert.equal(JSON.stringify(S.upgradeCadDocument(v5)),JSON.stringify(v6));
  assert.equal(v5.version,5,'the input is left unchanged');
  assert.ok(!('materials' in v5),'the input is left unchanged');
 }
 // a version 5 file is checked against the version 5 grammar first: a key that version 6 adds is refused
 const v5=asV5(S.readCadDocument(legacyFixtures().v2));
 for(const key of ['materials','bodies','interfaces'])
  assert.throws(()=>S.readCadDocument({...v5,[key]:[]}),e=>e.code==='CAD_SCHEMA'&&e.path==='/'+key,key);
 assert.throws(()=>S.readCadDocument({...v5,conditions:[{id:'bc9',kind:'mesh_size',size:1,faces:[],unresolved:[]}]}),
  e=>e.code==='CAD_SCHEMA'&&e.path==='/conditions/0/size','version 5 knows fixed temperatures only');
});

test('a version 6 file is upgraded to version 7, then 8, 9, 10 and 11, exactly as the contracts say',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const v11=S.readCadDocument(doc),v6=asV6(v11),again=S.readCadDocument(v6);
  assert.equal(JSON.stringify(again),JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9Of(v8Of(v7Of(v6)))))))));
  assert.equal(JSON.stringify(again),JSON.stringify(v11));
  assert.equal(JSON.stringify(S.upgradeCadDocument(v6)),JSON.stringify(v11));
  assert.ok(!('files' in v6),'the input is left unchanged');
 }
 // a version 6 file is checked against the version 6 grammar first: a key or command that version 7 adds is refused
 const v6=asV6(S.readCadDocument(legacyFixtures().v2));
 assert.throws(()=>S.readCadDocument({...v6,files:[]}),e=>e.code==='CAD_SCHEMA'&&e.path==='/files');
 assert.throws(()=>S.readCadDocument({...v6,commands:[...v6.commands,{op:'delete_faces',id:'delete9',body:'body1',faces:[prefix+'end']}]}),
  e=>e.code==='CAD_SCHEMA'&&e.path==='/commands/2/op');
});

test('a version 7 file is upgraded to version 8, then 9, 10 and 11, exactly as the contracts say',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const v11=S.readCadDocument(doc),v7=asV7(v11),again=S.readCadDocument(v7);
  // versions 8 and 9: only the version changes; version 10 adds studies []; version 11 the version
  // only; in the writer's key order
  assert.equal(JSON.stringify(again),JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9Of(v8Of(v7))))))));
  assert.equal(JSON.stringify(again),JSON.stringify(v11));
  assert.equal(JSON.stringify(S.upgradeCadDocument(v7)),JSON.stringify(v11));
  assert.equal(v7.version,7,'the input is left unchanged');
 }
 // files are kept as they are, text included
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',withFile={...asV7(S.readCadDocument(plate(1))),
  files:[{id:'file9',name:'part.step',...stepDigest(text),text}]};
 assert.equal(JSON.stringify(S.readCadDocument(withFile)),JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9Of(v8Of(withFile))))))));
 // a version 7 file is checked against the version 7 grammar first: a command that version 8 adds is refused
 const v7=asV7(S.readCadDocument(legacyFixtures().v2));
 for(const command of [{op:'shell',id:'shell9',body:'body1',thickness:1,open:[prefix+'end']},
  {op:'draft',id:'draft9',body:'body1',angle:2,neutral:'XY',flip:false,faces:[side('top')]},
  {op:'pattern',id:'pattern9',body:'body1',features:['extrude1'],kind:'mirror',plane:'YZ'}])
  assert.throws(()=>S.readCadDocument({...v7,commands:[...v7.commands,command]}),e=>e.code==='CAD_SCHEMA'&&e.path==='/commands/2/op',command.op);
});

test('a version 8 file is upgraded to version 9, then 10 and 11, exactly as the contracts say',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const v11=S.readCadDocument(doc),v8=asV8(v11),again=S.readCadDocument(v8);
  // version 9: only the version changes; version 10 adds studies []; version 11 the version only; in
  // the writer's key order
  assert.equal(JSON.stringify(again),JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9Of(v8)))))));
  assert.equal(JSON.stringify(again),JSON.stringify(v11));
  assert.equal(JSON.stringify(S.upgradeCadDocument(v8)),JSON.stringify(v11));
  assert.equal(v8.version,8,'the input is left unchanged');
 }
 // a version 8 file is checked against the version 8 grammar first: a command that version 9 adds is refused
 const v8=asV8(S.readCadDocument(legacyFixtures().v2));
 for(const command of [{op:'sweep',id:'sweep9',sketch:'sketch1',body:'body10',operation:'new',path:{sketch:'sketch1'}},
  {op:'loft',id:'loft9',body:'body10',operation:'new',sections:[{sketch:'sketch1'},{sketch:'sketch1'}]}])
  assert.throws(()=>S.readCadDocument({...v8,commands:[...v8.commands,command]}),e=>e.code==='CAD_SCHEMA'&&e.path==='/commands/2/op',command.op);
});

test('a version 9 file is upgraded to version 10, then 11, exactly as the contracts say',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const v11=S.readCadDocument(doc),v9=asV9(v11),again=S.readCadDocument(v9);
  // version 10: the version, and studies [] after conditions; version 11: the version; nothing else changes
  assert.equal(JSON.stringify(again),JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9))))));
  assert.equal(JSON.stringify(again),JSON.stringify(v11));
  assert.equal(JSON.stringify(S.upgradeCadDocument(v9)),JSON.stringify(v11));
  assert.equal(v9.version,9,'the input is left unchanged');assert.ok(!('studies' in v9),'the input is left unchanged');
 }
 // a version 9 file is checked against the version 9 grammar first: what version 10 adds is refused
 const v9=asV9(S.readCadDocument(legacyFixtures().v2));
 assert.throws(()=>S.readCadDocument({...v9,studies:[]}),e=>e.code==='CAD_SCHEMA'&&e.path==='/studies');
 assert.throws(()=>S.readCadDocument({...v9,conditions:[{id:'bc9',kind:'potential',volts:1,faces:[prefix+'end'],unresolved:[]}]}),
  e=>e.code==='CAD_SCHEMA'&&e.path==='/conditions/0/kind');
 assert.throws(()=>S.readCadDocument({...v9,materials:[{id:'mat9',name:'Copper',thermal_conductivity:390,density:8940}]}),
  e=>e.code==='CAD_SCHEMA'&&e.path==='/materials/0/density');
});

test('a version 10 file is upgraded to version 11, then 12, 13, 14, 15 and 16, exactly as the contracts say',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const v11=S.readCadDocument(doc),v10=asV10(v11),again=S.readCadDocument(v10);
  // versions 11, 12, 13, 14, 15 and 16: only the version changes
  assert.equal(JSON.stringify(again),JSON.stringify(currentOf(v12Of(v11Of(v10)))));
  assert.equal(JSON.stringify(S.upgradeCadDocument(v10)),JSON.stringify(v11));
  assert.equal(v10.version,10,'the input is left unchanged');
 }
 // a version 10 file is checked against the version 10 grammar first: what version 11 adds is refused
 const v10=asV10(S.readCadDocument(legacyFixtures().v2));
 for(const [kind,values] of [['fixed',{}],['displacement',{dx:0}],['symmetry',{}],['pressure',{pa:1}],['force',{fx:0,fy:0,fz:1}]])
  assert.throws(()=>S.readCadDocument({...v10,conditions:[{id:'bc9',kind,...values,faces:[prefix+'end'],unresolved:[]}]}),
   e=>e.code==='CAD_SCHEMA'&&e.path==='/conditions/0/kind',kind);
 for(const study of [{id:'study9',name:'Load',kind:'structural'},{id:'study9',name:'Hot',kind:'thermo_structural',reference_kelvin:300}])
  assert.throws(()=>S.readCadDocument({...v10,studies:[study]}),e=>e.code==='CAD_SCHEMA'&&e.path==='/studies/0/kind',study.kind);
 for(const key of S.CAD_ELASTIC_PROPERTIES)
  assert.throws(()=>S.readCadDocument({...v10,materials:[{id:'mat9',name:'Steel',thermal_conductivity:45,[key]:0.3}]}),
   e=>e.code==='CAD_SCHEMA'&&e.path==='/materials/0/'+key,key);
});

test('saving writes version 16 and reopening keeps the document byte for byte',()=>{
 for(const doc of Object.values(legacyFixtures())){
  const upgraded=S.readCadDocument(doc),text=M.writeModel3dSession(upgraded);
  assert.equal(JSON.parse(text).document.version,16);
  const back=M.readModel3dSession(JSON.parse(text)).document;
  assert.equal(JSON.stringify(back),JSON.stringify(upgraded));
  assert.deepEqual(S.readCadDocument(back),upgraded,'reading a version 16 file is the identity');
 }
 // a session holding a version 1-3 document opens as version 16
 const old={format:'openphysics-studio-session',version:1,application:'model3d',document:legacyFixtures().pending};
 assert.equal(M.readModel3dSession(old).document.version,16);
 assert.throws(()=>M.writeModel3dSession(legacyFixtures().v2),e=>e.code==='CAD_VERSION'&&/unsupported CAD/.test(e.message));
 for(const older of [asV4,asV5,asV6,asV7,asV8,asV9,asV10,asV11,asV12,asV13,asV14,asV15])
  assert.throws(()=>M.writeModel3dSession(older(S.readCadDocument(legacyFixtures().v2))),e=>e.code==='CAD_VERSION','a session saves version 16 only');
});

test('a newer version is refused by version and nothing is loaded',()=>{
 const newer={...S.readCadDocument(plate(1)),version:17,anything:'new'};
 assert.throws(()=>S.readCadDocument(newer),e=>e.code==='CAD_VERSION_NEWER'&&e.path==='/version'&&/version 17/.test(e.message));
 const file={format:'openphysics-studio-session',version:1,application:'model3d',document:newer};
 assert.throws(()=>M.readModel3dSession(file),e=>e.code==='CAD_VERSION_NEWER'&&/newer Studio/.test(e.message));
 for(const version of [0,'4',4.5,'5',5.5,'6',6.5,'7',7.5,'8',8.5,'9',9.5,'10',10.5,'11',11.5,'12',12.5,'13',13.5,'14',14.5,'15',15.5,'16',16.5,null])
  assert.throws(()=>S.readCadDocument({...plate(1),version}),e=>e.code==='CAD_VERSION'&&e.path==='/version');
});

/** Documents with one error each, with the code and JSON pointer both readers must give. */
function refusals(){
 const v5=()=>S.readCadDocument(legacyFixtures().v2),out=[];
 const add=(name,change,code,path,params)=>{const doc=v5();change(doc);out.push({name,doc,code,path,params});};
 // a version 4 file is checked against the version 4 grammar, then upgraded and checked as version 6
 const add4=(name,change,code,path)=>{const doc=asV4(v5());change(doc);out.push({name:'version 4: '+name,doc,code,path});};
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
 add('face-attached workplane without offset',d=>{d.workplanes.push({id:'wp9',on_face:prefix+'end'});},'CAD_SCHEMA','/workplanes/0/offset');
 add('face-attached workplane offset beyond bounds',d=>{d.unit='m';d.workplanes.push({id:'wp9',on_face:prefix+'end',offset:-1001});},'CAD_RANGE','/workplanes/0/offset');
 add('face reference that is no text',d=>{d.workplanes.push({id:'wp9',on_face:7,offset:0});},'CAD_SCHEMA','/workplanes/0/on_face');
 add('face in two conditions',d=>{d.conditions[1].faces.push(prefix+'start');},'CAD_CONDITION_OVERLAP','/conditions/1/faces/1',
  {face:prefix+'start',condition:'bc2',kind:'fixed_temperature'});
 add('face listed twice',d=>{d.conditions[1].faces.push(prefix+'end');},'CAD_SCHEMA','/conditions/1/faces');
 // version 5 keys and types (contract sections 1, 5 and 6)
 const rule=(d,r)=>{d.commands[0].constraints.push(r);};
 const circle=(d,r=2)=>{d.commands[0].circles.push({id:'circle9',center:'a',r});};
 const holeSketch=d=>{d.commands.push({op:'sketch',id:'sketch8',plane:'XY',points:[{id:'p9',xy:[5,5]}],lines:[],arcs:[],circles:[],constraints:[]});};
 const hole=(d,extra={})=>{holeSketch(d);d.commands.push({op:'hole',id:'hole10',sketch:'sketch8',body:'body1',diameter:2,depth:'through',...extra});};
 const second=(d,extra={})=>{
  d.commands.push({op:'sketch',id:'sketch8',plane:'XY',points:[{id:'q1',xy:[0,0]},{id:'q2',xy:[1,0]},{id:'q3',xy:[0,1]}],
   lines:[{id:'m1',start:'q1',end:'q2'},{id:'m2',start:'q2',end:'q3'},{id:'m3',start:'q3',end:'q1'}],arcs:[],circles:[],constraints:[]});
  const feature={op:'extrude',id:'extrude9',sketch:'sketch8',body:'body10',operation:'new',depth:1,flip:false,...extra};
  for(const k of Object.keys(feature))if(feature[k]===undefined)delete feature[k];
  d.commands.push(feature);
 };
 add('missing arcs',d=>{delete d.commands[0].arcs;},'CAD_SCHEMA','/commands/0/arcs');
 add('unknown extrusion operation',d=>{d.commands[1].operation='merge';},'CAD_SCHEMA','/commands/1/operation');
 add('flip that is not a boolean',d=>{d.commands[1].flip='no';},'CAD_SCHEMA','/commands/1/flip');
 add('construction that is not a boolean',d=>{d.commands[0].lines[0].construction=1;},'CAD_SCHEMA','/commands/0/lines/0/construction');
 add('unknown arc key',d=>{d.commands[0].arcs.push({id:'arc9',center:'a',start:'b',end:'d',r:1});},'CAD_SCHEMA','/commands/0/arcs/0/r');
 add('circle radius that is no number',d=>circle(d,'2'),'CAD_SCHEMA','/commands/0/circles/0/r');
 add('circle radius below bounds',d=>circle(d,0),'CAD_RANGE','/commands/0/circles/0/r');
 add('dangling arc centre',d=>{d.commands[0].arcs.push({id:'arc9',center:'z',start:'b',end:'d'});},'CAD_ID_UNKNOWN','/commands/0/arcs/0/center');
 add('duplicate across new kinds',d=>{d.commands[0].circles.push({id:'bottom',center:'a',r:2});},'CAD_ID_DUPLICATE','/commands/0/circles/0/id');
 add('unknown constraint kind',d=>rule(d,{id:'k9',kind:'symmetric',points:['a','b']}),'CAD_SCHEMA','/commands/0/constraints/7/kind');
 add('pair of one',d=>rule(d,{id:'k9',kind:'coincident',points:['a']}),'CAD_SCHEMA','/commands/0/constraints/7/points');
 add('coordinate axis z',d=>rule(d,{id:'k9',kind:'coordinate',point:'a',axis:'z',value:0}),'CAD_SCHEMA','/commands/0/constraints/7/axis');
 add('coordinate beyond bounds',d=>rule(d,{id:'k9',kind:'coordinate',point:'a',axis:'x',value:-2e6}),'CAD_RANGE','/commands/0/constraints/7/value');
 add('radius of a line',d=>rule(d,{id:'k9',kind:'radius',curve:'bottom',value:1}),'CAD_ID_UNKNOWN','/commands/0/constraints/7/curve');
 add('point on a point',d=>rule(d,{id:'k9',kind:'point_on',point:'a',curve:'b'}),'CAD_ID_UNKNOWN','/commands/0/constraints/7/curve');
 add('parallel with an unknown line',d=>rule(d,{id:'k9',kind:'parallel',lines:['bottom','mid']}),'CAD_ID_UNKNOWN','/commands/0/constraints/7/lines/1');
 add('concentric with a line',d=>{circle(d);rule(d,{id:'k9',kind:'concentric',curves:['circle9','top']});},'CAD_ID_UNKNOWN','/commands/0/constraints/7/curves/1');
 add('equal line and circle',d=>{circle(d);rule(d,{id:'k9',kind:'equal',curves:['bottom','circle9']});},'CAD_SCHEMA','/commands/0/constraints/7/curves');
 add('tangent lines',d=>rule(d,{id:'k9',kind:'tangent',curves:['bottom','right']}),'CAD_SCHEMA','/commands/0/constraints/7/curves');
 add('distance to a constraint',d=>rule(d,{id:'k9',kind:'distance',from:'a',to:'width',value:1}),'CAD_ID_UNKNOWN','/commands/0/constraints/7/to');
 add('distance below bounds',d=>rule(d,{id:'k9',kind:'distance',from:'a',to:'top',value:0}),'CAD_RANGE','/commands/0/constraints/7/value');
 add('straight angle',d=>rule(d,{id:'k9',kind:'angle',lines:['bottom','top'],value:180}),'CAD_RANGE','/commands/0/constraints/7/value');
 add('hole depth word',d=>hole(d,{depth:'blind'}),'CAD_SCHEMA','/commands/3/depth');
 add('hole diameter beyond bounds',d=>hole(d,{diameter:2e6}),'CAD_RANGE','/commands/3/diameter');
 add('hole in an unknown body',d=>hole(d,{body:'body9'}),'CAD_ID_UNKNOWN','/commands/3/body');
 add('revolve about an unknown axis',d=>second(d,{op:'revolve',operation:'new',axis:'k1',angle:90,depth:undefined,flip:false}),'CAD_ID_UNKNOWN','/commands/3/axis');
 add('revolve beyond a full turn',d=>second(d,{op:'revolve',operation:'new',axis:'m3',angle:360.5,depth:undefined}),'CAD_RANGE','/commands/3/angle');
 add('join of a body made nowhere',d=>second(d,{operation:'join',body:'body11'}),'CAD_ID_UNKNOWN','/commands/3/body');
 add('boolean with an unknown operation',d=>{second(d);d.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'join',tools:['body10']});},'CAD_SCHEMA','/commands/4/operation');
 add('boolean without tools',d=>{second(d);d.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'union',tools:[]});},'CAD_SCHEMA','/commands/4/tools');
 add('boolean with its own body as a tool',d=>{second(d);d.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'cut',tools:['body1']});},'CAD_SCHEMA','/commands/4/tools');
 add('boolean with a tool twice',d=>{second(d);d.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'cut',tools:['body10','body10']});},'CAD_SCHEMA','/commands/4/tools');
 // a body that an earlier boolean consumed no longer exists (contract section 6)
 const union=d=>{second(d);d.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'union',tools:['body10']});};
 add('a hole in a consumed body',d=>{union(d);d.commands.push({op:'sketch',id:'sketch12',plane:'XY',points:[{id:'p13',xy:[5,5]}],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'hole',id:'hole14',sketch:'sketch12',body:'body10',diameter:2,depth:'through'});},'CAD_FEATURE_ORDER','/commands/6',{body:'body10',consumed_by:'boolean11'});
 add('a boolean on a consumed body',d=>{union(d);d.commands.push({op:'boolean',id:'boolean12',body:'body10',operation:'cut',tools:['body1']});},
  'CAD_FEATURE_ORDER','/commands/5',{body:'body10',consumed_by:'boolean11'});
 add('a consumed body as a tool',d=>{union(d);d.commands.push({op:'sketch',id:'sketch12',plane:'XY',points:[{id:'q4',xy:[0,0]},{id:'q5',xy:[1,0]},{id:'q6',xy:[0,1]}],
  lines:[{id:'m4',start:'q4',end:'q5'},{id:'m5',start:'q5',end:'q6'},{id:'m6',start:'q6',end:'q4'}],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude13',sketch:'sketch12',body:'body14',operation:'new',depth:1,flip:false},
  {op:'boolean',id:'boolean15',body:'body14',operation:'cut',tools:['body10']});},'CAD_FEATURE_ORDER','/commands/7',{body:'body10',consumed_by:'boolean11'});
 add('boolean with an unknown tool',d=>{second(d);d.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'cut',tools:['body10','body12']});},'CAD_ID_UNKNOWN','/commands/4/tools/1');
 // the feature list (contract section 6): order and one feature per sketch
 add('a sketch used by two features',d=>{d.commands.push({op:'extrude',id:'extrude8',sketch:'sketch1',body:'body9',operation:'new',depth:3,flip:false});},'CAD_SKETCH_REUSED','/commands/2');
 add('an extrusion before its sketch',d=>{d.commands.reverse();},'CAD_FEATURE_ORDER','/commands/0');
 add('a hole before its body',d=>{hole(d);d.commands=[d.commands[0],d.commands[2],d.commands[3],d.commands[1]];},'CAD_FEATURE_ORDER','/commands/2');
 add('a join before the body it changes',d=>{second(d,{operation:'join',body:'body11'});d.commands.push({op:'sketch',id:'sketch12',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude13',sketch:'sketch12',body:'body11',operation:'new',depth:1,flip:false});},'CAD_FEATURE_ORDER','/commands/3');
 add('a boolean before its tool',d=>{d.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'union',tools:['body10']});second(d);},'CAD_FEATURE_ORDER','/commands/2');
 add('a sketch on a face of a later feature',d=>{d.workplanes.push({id:'wp9',on_face:prefix+'end',offset:0});d.commands[0].plane='wp9';},'CAD_FEATURE_ORDER','/commands/0');
 add('a split before its sketch line',d=>{d.commands.push({op:'split_side',id:'split11',line:'m1',children:['part12','part13']});second(d);},'CAD_FEATURE_ORDER','/commands/2');
 // version 6 (sections 3-6): materials, body entries, interfaces, condition kinds and overlap per category
 const steel={id:'mat8',name:'Steel',thermal_conductivity:45};
 const physics=(d,{materials=[steel],bodies=[],interfaces=[]}={})=>{d.materials=materials;d.bodies=bodies;d.interfaces=interfaces;};
 const condition=(d,c)=>{d.conditions.push({id:'bc9',faces:[],unresolved:[],...c});};
 add('missing materials',d=>{delete d.materials;},'CAD_SCHEMA','/materials');
 add('unknown material key',d=>physics(d,{materials:[{...steel,colour:'grey'}]}),'CAD_SCHEMA','/materials/0/colour');
 add('material name of spaces',d=>physics(d,{materials:[{...steel,name:' \u3000 '}]}),'CAD_SCHEMA','/materials/0/name');
 add('material name of 81 code points',d=>physics(d,{materials:[{...steel,name:'😀'.repeat(81)}]}),'CAD_SCHEMA','/materials/0/name');
 add('material conductivity as text',d=>physics(d,{materials:[{...steel,thermal_conductivity:'45'}]}),'CAD_SCHEMA','/materials/0/thermal_conductivity');
 add('material conductivity zero',d=>physics(d,{materials:[{...steel,thermal_conductivity:0}]}),'CAD_RANGE','/materials/0/thermal_conductivity');
 add('material conductivity above bounds',d=>physics(d,{materials:[{...steel,thermal_conductivity:1e5*1.0000001}]}),'CAD_RANGE','/materials/0/thermal_conductivity');
 add('material id that is invalid',d=>physics(d,{materials:[{...steel,id:'mat 8'}]}),'CAD_ID_INVALID','/materials/0/id');
 add('material id used by a condition',d=>physics(d,{materials:[{...steel,id:'bc2'}]}),'CAD_ID_DUPLICATE','/conditions/0/id');
 add('body entry of an unknown body',d=>physics(d,{bodies:[{body:'body9',material:'mat8'}]}),'CAD_ID_UNKNOWN','/bodies/0/body');
 add('body entry with an unknown key',d=>physics(d,{bodies:[{body:'body1',material:'mat8',colour:'red'}]}),'CAD_SCHEMA','/bodies/0/colour');
 add('body entry with body alone',d=>physics(d,{bodies:[{body:'body1'}]}),'CAD_SCHEMA','/bodies/0');
 add('second entry for a body',d=>physics(d,{bodies:[{body:'body1',material:'mat8'},{body:'body1',mesh_size:1}]}),'CAD_SCHEMA','/bodies/1');
 add('body entry of an unknown material',d=>physics(d,{bodies:[{body:'body1',material:'mat9'}]}),'CAD_ID_UNKNOWN','/bodies/0/material');
 add('unknown body before unknown material',d=>physics(d,{bodies:[{body:'body9',material:'mat9'}]}),'CAD_ID_UNKNOWN','/bodies/0/body');
 add('negative heat source density',d=>physics(d,{bodies:[{body:'body1',heat_source_density:-1}]}),'CAD_RANGE','/bodies/0/heat_source_density');
 add('heat source density above bounds',d=>physics(d,{bodies:[{body:'body1',heat_source_density:2e12}]}),'CAD_RANGE','/bodies/0/heat_source_density');
 add('mesh size below bounds after conversion',d=>{d.unit='m';physics(d,{bodies:[{body:'body1',mesh_size:1e-9}]});},'CAD_RANGE','/bodies/0/mesh_size');
 add('mesh size as text',d=>physics(d,{bodies:[{body:'body1',mesh_size:'1'}]}),'CAD_SCHEMA','/bodies/0/mesh_size');
 add('body entry of a consumed body',d=>{union(d);physics(d,{bodies:[{body:'body10',material:'mat8'}]});},'CAD_FEATURE_ORDER','/bodies/0',{body:'body10',consumed_by:'boolean11'});
 add('body entry naming a join',d=>{second(d,{operation:'join',body:'body1'});physics(d,{bodies:[{body:'body10',material:'mat8'}]});},'CAD_ID_UNKNOWN','/bodies/0/body');
 add('interface of one body',d=>{second(d);physics(d,{interfaces:[{bodies:['body1','body1'],state:'separated'}]});},'CAD_SCHEMA','/interfaces/0');
 add('interface pair twice in either order',d=>{second(d);physics(d,{interfaces:[{bodies:['body1','body10'],state:'separated'},{bodies:['body10','body1'],state:'separated'}]});},'CAD_SCHEMA','/interfaces/1');
 add('interface written as bonded',d=>{second(d);physics(d,{interfaces:[{bodies:['body1','body10'],state:'bonded'}]});},'CAD_SCHEMA','/interfaces/0/state');
 add('interface of three bodies',d=>{second(d);physics(d,{interfaces:[{bodies:['body1','body10','body1'],state:'separated'}]});},'CAD_SCHEMA','/interfaces/0/bodies');
 add('interface of an unknown body',d=>{second(d);physics(d,{interfaces:[{bodies:['body1','body12'],state:'separated'}]});},'CAD_ID_UNKNOWN','/interfaces/0/bodies/1');
 add('interface of a consumed body',d=>{union(d);physics(d,{interfaces:[{bodies:['body10','body1'],state:'separated'}]});},'CAD_FEATURE_ORDER','/interfaces/0',{body:'body10',consumed_by:'boolean11'});
 add('unknown condition kind',d=>condition(d,{kind:'radiation',emissivity:0.5}),'CAD_SCHEMA','/conditions/2/kind');
 add('convection without ambient',d=>condition(d,{kind:'convection',coefficient:10}),'CAD_SCHEMA','/conditions/2/ambient_kelvin');
 add('heat flux with a temperature',d=>condition(d,{kind:'heat_flux',flux:5,kelvin:300}),'CAD_SCHEMA','/conditions/2/kelvin');
 add('heat flux as text',d=>condition(d,{kind:'heat_flux',flux:'5'}),'CAD_SCHEMA','/conditions/2/flux');
 add('convection coefficient zero',d=>condition(d,{kind:'convection',coefficient:0,ambient_kelvin:300}),'CAD_RANGE','/conditions/2/coefficient');
 add('ambient temperature below bounds',d=>condition(d,{kind:'convection',coefficient:10,ambient_kelvin:0.5}),'CAD_RANGE','/conditions/2/ambient_kelvin');
 add('heat flux beyond bounds',d=>condition(d,{kind:'heat_flux',flux:-1.5e9}),'CAD_RANGE','/conditions/2/flux');
 add('mesh size condition beyond bounds',d=>condition(d,{kind:'mesh_size',size:2e6}),'CAD_RANGE','/conditions/2/size');
 add('a face in a fixed temperature and a convection',d=>condition(d,{kind:'convection',coefficient:10,ambient_kelvin:300,faces:[prefix+'end']}),
  'CAD_CONDITION_OVERLAP','/conditions/2/faces/0',{face:prefix+'end',condition:'bc3',kind:'fixed_temperature'});
 add('a face in two mesh size conditions',d=>{condition(d,{kind:'mesh_size',size:1,faces:[prefix+'end']});
  d.conditions.push({id:'bc10',kind:'mesh_size',size:2,faces:[side('top'),prefix+'end'],unresolved:[]});},
  'CAD_CONDITION_OVERLAP','/conditions/3/faces/1',{face:prefix+'end',condition:'bc9',kind:'mesh_size'});
 // version 7 (sections 3, 4, 6 and 7): files, imports, edge entries and face edits
 const step=(text='ISO-10303-21;\r\nEND-ISO-10303-21;\n',extra={})=>({id:'file9',name:'part.step',...stepDigest(text),text,...extra});
 const files=(d,list)=>{d.files=list;};
 const imp=(d,extra={})=>{files(d,[step()]);d.commands.push({op:'import',id:'import10',file:'file9',body:'body11',item:187,occurrence:[0,1],...extra});};
 const face=id=>prefix+id;
 const edge=(id,a,b)=>({id,faces:[a,b]});
 const fillet=(d,extra={})=>{d.commands.push({op:'fillet',id:'fillet12',body:'body1',radius:1,edges:[edge('e13',face('start'),side('top'))],...extra});};
 const faceEdit=(d,extra={})=>{d.commands.push({op:'offset_faces',id:'offset12',body:'body1',distance:-0.5,faces:[face('end')],...extra});};
 add('missing files',d=>{delete d.files;},'CAD_SCHEMA','/files');
 add('unknown file key',d=>files(d,[step(undefined,{colour:'red'})]),'CAD_SCHEMA','/files/0/colour');
 add('file without text',d=>{const f=step();delete f.text;files(d,[f]);},'CAD_SCHEMA','/files/0/text');
 add('empty file name',d=>files(d,[step(undefined,{name:''})]),'CAD_SCHEMA','/files/0/name');
 add('file name of 256 code points',d=>files(d,[step(undefined,{name:'😀'.repeat(256)})]),'CAD_SCHEMA','/files/0/name');
 add('uppercase hash',d=>{const f=step();f.sha256=f.sha256.toUpperCase();files(d,[f]);},'CAD_SCHEMA','/files/0/sha256');
 add('negative size',d=>files(d,[step(undefined,{bytes:-1})]),'CAD_SCHEMA','/files/0/bytes');
 add('file id used by a sketch',d=>files(d,[step(undefined,{id:'sketch1'})]),'CAD_ID_DUPLICATE','/commands/0/id');
 add('a control character in a file',d=>files(d,[step('ISO-10303-21;\u001b[0m\n')]),'CAD_IMPORT','/files/0',{reason:'encoding'});
 add('a file size that does not match',d=>files(d,[step(undefined,{bytes:3})]),'CAD_IMPORT','/files/0',{reason:'hash',field:'bytes'});
 add('a file hash that does not match',d=>files(d,[step(undefined,{sha256:'0'.repeat(64)})]),'CAD_IMPORT','/files/0',{reason:'hash',field:'sha256'});
 add('a text edited by hand',d=>{const f=step();f.text=f.text.replace('21','22');files(d,[f]);},'CAD_IMPORT','/files/0',{reason:'hash',field:'sha256'});
 add('import of an unknown file',d=>imp(d,{file:'file8'}),'CAD_ID_UNKNOWN','/commands/2/file');
 add('import without occurrence',d=>{imp(d);delete d.commands[2].occurrence;},'CAD_SCHEMA','/commands/2/occurrence');
 add('import item zero',d=>imp(d,{item:0}),'CAD_SCHEMA','/commands/2/item');
 add('import item not an integer',d=>imp(d,{item:1.5}),'CAD_SCHEMA','/commands/2/item');
 add('negative occurrence position',d=>imp(d,{occurrence:[0,-1]}),'CAD_SCHEMA','/commands/2/occurrence/1');
 add('occurrence of 65 positions',d=>imp(d,{occurrence:Array(65).fill(0)}),'CAD_SCHEMA','/commands/2/occurrence',{count:65,limit:64});
 add('import with an operation',d=>imp(d,{operation:'new'}),'CAD_SCHEMA','/commands/2/operation');
 add('import into an existing body',d=>imp(d,{body:'body1'}),'CAD_ID_DUPLICATE','/commands/2/body');
 add('fillet without edges',d=>fillet(d,{edges:[]}),'CAD_SCHEMA','/commands/2/edges');
 add('edge of one face',d=>fillet(d,{edges:[edge('e13',face('end'),face('end'))]}),'CAD_SCHEMA','/commands/2/edges/0/faces');
 add('edge of three faces',d=>fillet(d,{edges:[{id:'e13',faces:[face('end'),side('top'),side('left')]}]}),'CAD_SCHEMA','/commands/2/edges/0/faces');
 add('edge without id',d=>fillet(d,{edges:[{faces:[face('end'),side('top')]}]}),'CAD_SCHEMA','/commands/2/edges/0/id');
 add('the same edge twice in either order',d=>fillet(d,{edges:[edge('e13',face('end'),side('top')),edge('e14',side('top'),face('end'))]}),'CAD_SCHEMA','/commands/2/edges');
 add('edge face of no text',d=>fillet(d,{edges:[edge('e13',face('end'),7)]}),'CAD_SCHEMA','/commands/2/edges/0/faces/1');
 add('edge id that is invalid',d=>fillet(d,{edges:[edge('e 13',face('end'),side('top'))]}),'CAD_ID_INVALID','/commands/2/edges/0/id');
 add('edge id used by a point',d=>fillet(d,{edges:[edge('a',face('end'),side('top'))]}),'CAD_ID_DUPLICATE','/commands/2/edges/0/id');
 add('fillet radius as text',d=>fillet(d,{radius:'1'}),'CAD_SCHEMA','/commands/2/radius');
 add('fillet radius below bounds',d=>fillet(d,{radius:0.0009}),'CAD_RANGE','/commands/2/radius');
 add('fillet radius beyond bounds after conversion',d=>{d.unit='m';fillet(d,{radius:2});},'CAD_RANGE','/commands/2/radius');
 add('chamfer distance beyond bounds',d=>{d.commands.push({op:'chamfer',id:'chamfer12',body:'body1',distance:1001,edges:[edge('e13',face('end'),side('top'))]});},'CAD_RANGE','/commands/2/distance');
 add('fillet of an unknown body',d=>fillet(d,{body:'body9'}),'CAD_ID_UNKNOWN','/commands/2/body');
 add('fillet on a face of a later feature',d=>{fillet(d,{edges:[edge('e13',face('end'),'body1/extrude14/sketch1/end')]});
  d.commands.push({op:'extrude',id:'extrude14',sketch:'sketch15',body:'body1',operation:'join',depth:1,flip:false});},'CAD_FEATURE_ORDER','/commands/2');
 add('fillet of a consumed body',d=>{union(d);d.commands.push({op:'fillet',id:'fillet12',body:'body10',radius:1,edges:[edge('e13',face('end'),side('top'))]});},
  'CAD_FEATURE_ORDER','/commands/5',{body:'body10',consumed_by:'boolean11'});
 add('offset of zero',d=>faceEdit(d,{distance:0}),'CAD_RANGE','/commands/2/distance');
 add('offset beyond bounds',d=>faceEdit(d,{distance:-1500}),'CAD_RANGE','/commands/2/distance');
 add('offset of no face',d=>faceEdit(d,{faces:[]}),'CAD_SCHEMA','/commands/2/faces');
 add('offset of a face twice',d=>faceEdit(d,{faces:[face('end'),face('end')]}),'CAD_SCHEMA','/commands/2/faces');
 add('delete of an empty reference',d=>{d.commands.push({op:'delete_faces',id:'delete12',body:'body1',faces:['']});},'CAD_SCHEMA','/commands/2/faces/0');
 add('delete with a distance',d=>{d.commands.push({op:'delete_faces',id:'delete12',body:'body1',faces:[face('end')],distance:1});},'CAD_SCHEMA','/commands/2/distance');
 // version 8 (sections 3 and 4): patterns, shells and drafts; the pattern of a hole sits at index 4
 const pattern=(d,extra={})=>{hole(d);d.commands.push({op:'pattern',id:'pattern11',body:'body1',features:['hole10'],kind:'linear',
  direction:{plane:'XY',axis:'x',flip:false},spacing:3,count:3,...extra});};
 const circular=(d,extra={})=>pattern(d,{kind:'circular',direction:undefined,spacing:undefined,axis:{plane:'XY',axis:'normal',flip:false},angle:360,count:4,...extra});
 const mirror=(d,extra={})=>pattern(d,{kind:'mirror',direction:undefined,spacing:undefined,count:undefined,plane:'YZ',...extra});
 const clean=d=>{const c=d.commands.at(-1);for(const k of Object.keys(c))if(c[k]===undefined)delete c[k];};
 const pat=(f=pattern)=>(d,extra)=>{f(d,extra);clean(d);};
 const shell=(d,extra={})=>{d.commands.push({op:'shell',id:'shell12',body:'body1',thickness:1,open:[face('end')],...extra});};
 const draft=(d,extra={})=>{d.commands.push({op:'draft',id:'draft12',body:'body1',angle:2,neutral:'XY',flip:false,faces:[side('top')],...extra});};
 const later=d=>{d.commands.push({op:'extrude',id:'extrude14',sketch:'sketch15',body:'body1',operation:'join',depth:1,flip:false});};
 const onLater=d=>{d.workplanes.push({id:'wp9',on_face:'body1/extrude14/sketch15/end',offset:0});};
 add('pattern of an unknown kind',d=>pat()(d,{kind:'grid'}),'CAD_SCHEMA','/commands/4/kind');
 add('mirror with a count',d=>pat(mirror)(d,{count:2}),'CAD_SCHEMA','/commands/4/count');
 add('linear pattern without spacing',d=>pat()(d,{spacing:undefined}),'CAD_SCHEMA','/commands/4/spacing');
 add('circular pattern with a direction',d=>pat(circular)(d,{direction:{plane:'XY',axis:'x',flip:false}}),'CAD_SCHEMA','/commands/4/direction');
 add('pattern of no feature',d=>pat()(d,{features:[]}),'CAD_SCHEMA','/commands/4/features');
 add('pattern naming a feature twice',d=>pat()(d,{features:['hole10','hole10']}),'CAD_SCHEMA','/commands/4/features');
 add('pattern feature that is no text',d=>pat()(d,{features:[7]}),'CAD_SCHEMA','/commands/4/features/0');
 add('pattern of 65 features',d=>pat()(d,{features:Array.from({length:65},(_,k)=>'f'+k)}),'CAD_SCHEMA','/commands/4/features',{count:65,limit:64});
 // (one key of the other set: with two unknown keys the readers may name either; the worker's JSON
 // map is sorted, Studio's keeps the written order)
 add('direction with both key sets',d=>pat()(d,{direction:{face:face('end'),plane:'XY',flip:false}}),'CAD_SCHEMA','/commands/4/direction/plane');
 add('direction without flip',d=>pat()(d,{direction:{plane:'XY',axis:'x'}}),'CAD_SCHEMA','/commands/4/direction/flip');
 add('direction along z',d=>pat()(d,{direction:{plane:'XY',axis:'z',flip:false}}),'CAD_SCHEMA','/commands/4/direction/axis');
 add('direction flip as text',d=>pat()(d,{direction:{face:face('end'),flip:'yes'}}),'CAD_SCHEMA','/commands/4/direction/flip');
 add('direction that is a plane name',d=>pat()(d,{direction:'XY'}),'CAD_SCHEMA','/commands/4/direction');
 add('axis face that is no text',d=>pat(circular)(d,{axis:{face:7,flip:false}}),'CAD_SCHEMA','/commands/4/axis/face');
 add('mirror plane as an object',d=>pat(mirror)(d,{plane:{plane:'YZ'}}),'CAD_SCHEMA','/commands/4/plane');
 add('count of one',d=>pat()(d,{count:1}),'CAD_RANGE','/commands/4/count');
 add('count of 65',d=>pat()(d,{count:65}),'CAD_RANGE','/commands/4/count');
 add('count that is not whole',d=>pat()(d,{count:2.5}),'CAD_RANGE','/commands/4/count');
 add('count as text',d=>pat()(d,{count:'3'}),'CAD_SCHEMA','/commands/4/count');
 add('spacing below bounds',d=>pat()(d,{spacing:0.0009}),'CAD_RANGE','/commands/4/spacing');
 add('spacing beyond bounds after conversion',d=>{d.unit='m';pat()(d,{spacing:2});},'CAD_RANGE','/commands/4/spacing');
 add('circular angle below one degree',d=>pat(circular)(d,{angle:0.5}),'CAD_RANGE','/commands/4/angle');
 add('circular angle beyond a turn',d=>pat(circular)(d,{angle:361}),'CAD_RANGE','/commands/4/angle');
 add('direction on an unknown workplane',d=>pat()(d,{direction:{plane:'wp9',axis:'x',flip:false}}),'CAD_ID_UNKNOWN','/commands/4/direction/plane');
 add('axis on an unknown workplane',d=>pat(circular)(d,{axis:{plane:'wp9',axis:'normal',flip:false}}),'CAD_ID_UNKNOWN','/commands/4/axis/plane');
 add('mirror in an unknown plane',d=>pat(mirror)(d,{plane:'wp9'}),'CAD_ID_UNKNOWN','/commands/4/plane');
 add('mirror in a workplane on a later face',d=>{onLater(d);pat(mirror)(d,{plane:'wp9'});later(d);},'CAD_FEATURE_ORDER','/commands/4');
 add('direction along a later face',d=>{pat()(d,{direction:{face:'body1/extrude14/sketch15/end',flip:false}});later(d);},'CAD_FEATURE_ORDER','/commands/4');
 add('pattern of an unknown feature',d=>pat()(d,{features:['hole9']}),'CAD_ID_UNKNOWN','/commands/4/features/0');
 add('pattern of a later feature',d=>{d.commands.push({op:'pattern',id:'pattern11',body:'body1',features:['hole10'],kind:'mirror',plane:'YZ'});hole(d);},
  'CAD_FEATURE_ORDER','/commands/2');
 add('pattern of a sketch',d=>pat()(d,{features:['sketch8']}),'CAD_PATTERN','/commands/4',{reason:'feature',feature:'sketch8',cause:'kind'});
 add('pattern of a new extrusion',d=>pat()(d,{features:['hole10','extrude1']}),'CAD_PATTERN','/commands/4',{reason:'feature',feature:'extrude1',cause:'new'});
 // a hole on body1 whose sketch is sketch16, beside the second body's sketch8
 const hole16=d=>{hole(d);d.commands.at(-2).id='sketch16';d.commands.at(-1).sketch='sketch16';};
 add('pattern of a feature of another body',d=>{second(d);hole16(d);
  d.commands.push({op:'pattern',id:'pattern11',body:'body10',features:['hole10'],kind:'mirror',plane:'YZ'});},
  'CAD_PATTERN','/commands/6',{reason:'feature',feature:'hole10',cause:'body'});
 add('pattern of a consumed body',d=>{union(d);hole16(d);d.commands.push({op:'pattern',id:'pattern11',body:'body10',features:['hole10'],kind:'mirror',plane:'YZ'});},
  'CAD_FEATURE_ORDER','/commands/7',{body:'body10',consumed_by:'boolean11'});
 add('patterns past 256 applications',d=>{pat()(d,{count:64});
  for(let k=12;k<16;k++)d.commands.push({...d.commands[4],id:'pattern'+k});},
  'CAD_PATTERN','/commands/8',{reason:'limit',applications:315,limit:256});
 add('pattern id used by a sketch',d=>pat()(d,{id:'sketch1'}),'CAD_ID_DUPLICATE','/commands/4/id');
 add('shell thickness of zero',d=>shell(d,{thickness:0}),'CAD_RANGE','/commands/2/thickness');
 add('shell thickness beyond bounds',d=>shell(d,{thickness:1000.5}),'CAD_RANGE','/commands/2/thickness');
 add('shell thickness as text',d=>shell(d,{thickness:'1'}),'CAD_SCHEMA','/commands/2/thickness');
 add('closed shell',d=>shell(d,{open:[]}),'CAD_SCHEMA','/commands/2/open');
 add('shell opening a face twice',d=>shell(d,{open:[face('end'),face('end')]}),'CAD_SCHEMA','/commands/2/open');
 add('shell of 129 open faces',d=>shell(d,{open:Array.from({length:129},(_,k)=>side('s'+k))}),'CAD_SCHEMA','/commands/2/open',{count:129,limit:128});
 add('shell open face of no text',d=>shell(d,{open:[null]}),'CAD_SCHEMA','/commands/2/open/0');
 add('shell with a flip',d=>shell(d,{flip:false}),'CAD_SCHEMA','/commands/2/flip');
 add('shell of an unknown body',d=>shell(d,{body:'body9'}),'CAD_ID_UNKNOWN','/commands/2/body');
 add('shell opening a later face',d=>{shell(d,{open:['body1/extrude14/sketch15/end']});later(d);},'CAD_FEATURE_ORDER','/commands/2');
 add('draft angle below bounds',d=>draft(d,{angle:0.05}),'CAD_RANGE','/commands/2/angle');
 add('draft angle beyond bounds',d=>draft(d,{angle:45.5}),'CAD_RANGE','/commands/2/angle');
 add('draft flip as text',d=>draft(d,{flip:'no'}),'CAD_SCHEMA','/commands/2/flip');
 add('draft of no face',d=>draft(d,{faces:[]}),'CAD_SCHEMA','/commands/2/faces');
 add('draft neutral as a direction',d=>draft(d,{neutral:{plane:'XY',axis:'normal',flip:false}}),'CAD_SCHEMA','/commands/2/neutral');
 add('draft on an unknown neutral plane',d=>draft(d,{neutral:'wp9'}),'CAD_ID_UNKNOWN','/commands/2/neutral');
 add('draft on a workplane of a later face',d=>{onLater(d);draft(d,{neutral:'wp9'});later(d);},'CAD_FEATURE_ORDER','/commands/2');
 add('draft of a later face',d=>{draft(d,{faces:['body1/extrude14/sketch15/end']});later(d);},'CAD_FEATURE_ORDER','/commands/2');
 // version 9 (sections 3 and 4): sweeps and lofts. A sweep: its path sketch8 (index 2), its profile
 // sketch9 (3), the sweep (4); a loft: sections sketch12 and sketch13 (2, 3), the loft (4)
 const sk=(id,plane,{points=[],lines=[],arcs=[],circles=[],constraints=[]}={})=>({op:'sketch',id,plane,points,lines,arcs,circles,constraints});
 const pt=(id,x,y)=>({id,xy:[x,y]}),ln=(id,start,end,extra={})=>({id,start,end,...extra});
 const chain={points:[pt('p1',0,0),pt('p2',0,5),pt('p3',5,5)],lines:[ln('s1','p1','p2'),ln('s2','p2','p3')]};
 const ring=(c,x=0)=>({points:[pt('c'+c,x,0)],circles:[{id:'o'+c,center:'c'+c,r:1}]});
 const sweep=(d,{path={sketch:'sketch8'},pathSketch=chain,extra={}}={})=>{
  d.commands.push(sk('sketch8','ZX',pathSketch),sk('sketch9','XY',ring(9)),
   {op:'sweep',id:'sweep10',sketch:'sketch9',body:'body11',operation:'new',path,...extra});
  const c=d.commands.at(-1);for(const k of Object.keys(c))if(c[k]===undefined)delete c[k];
 };
 const helix=(extra={})=>({axis:{plane:'XY',axis:'normal',flip:false},pitch:4,turns:3,hand:'right',...extra});
 const loft=(d,{first=ring(12),second=ring(13,20),extra={}}={})=>{
  d.commands.push(sk('sketch12','XY',first),sk('sketch13','XY',second),
   {op:'loft',id:'loft14',body:'body15',operation:'new',sections:[{sketch:'sketch12'},{sketch:'sketch13'}],...extra});
 };
 add('sweep path with a helix key',d=>sweep(d,{path:{sketch:'sketch8',pitch:4}}),'CAD_SCHEMA','/commands/4/path/pitch');
 add('helix without a hand',d=>sweep(d,{path:{axis:helix().axis,pitch:4,turns:3}}),'CAD_SCHEMA','/commands/4/path/hand');
 add('helix of an unknown hand',d=>sweep(d,{path:helix({hand:'up'})}),'CAD_SCHEMA','/commands/4/path/hand');
 add('path as a sketch ID',d=>sweep(d,{path:'sketch8'}),'CAD_SCHEMA','/commands/4/path');
 add('sweep without a path',d=>sweep(d,{extra:{path:undefined}}),'CAD_SCHEMA','/commands/4/path');
 add('sweep of an unknown operation',d=>sweep(d,{extra:{operation:'merge'}}),'CAD_SCHEMA','/commands/4/operation');
 add('sweep with a flip',d=>sweep(d,{extra:{flip:false}}),'CAD_SCHEMA','/commands/4/flip');
 add('path sketch that does not exist',d=>sweep(d,{path:{sketch:'sketch7'}}),'CAD_ID_UNKNOWN','/commands/4/path/sketch');
 add('path sketch after the sweep',d=>{sweep(d);d.commands.push(d.commands.splice(2,1)[0]);},'CAD_FEATURE_ORDER','/commands/3');
 add('the profile as its own path',d=>sweep(d,{path:{sketch:'sketch9'}}),'CAD_SKETCH_REUSED','/commands/4');
 add('a path sketch an extrusion uses',d=>sweep(d,{path:{sketch:'sketch1'}}),'CAD_SKETCH_REUSED','/commands/4');
 add('path of construction lines only',d=>sweep(d,{pathSketch:{points:chain.points,lines:chain.lines.map(l=>({...l,construction:true}))}}),
  'CAD_SWEEP','/commands/4/path',{reason:'path',cause:'empty'});
 add('path with a circle',d=>sweep(d,{pathSketch:{...chain,points:[...chain.points,pt('m',9,9)],circles:[{id:'loop',center:'m',r:1}]}}),
  'CAD_SWEEP','/commands/4/path',{reason:'path',cause:'circle',curve:'loop'});
 add('path that branches',d=>sweep(d,{pathSketch:{points:[...chain.points,pt('p4',-5,5)],lines:[...chain.lines,ln('s3','p2','p4')]}}),
  'CAD_SWEEP','/commands/4/path',{reason:'path',cause:'branch',point:'p2'});
 add('closed path',d=>sweep(d,{pathSketch:{points:chain.points,lines:[...chain.lines,ln('s3','p3','p1')]}}),
  'CAD_SWEEP','/commands/4/path',{reason:'path',cause:'closed'});
 add('path of two chains',d=>sweep(d,{pathSketch:{points:[...chain.points,pt('p4',9,9),pt('p5',9,12)],lines:[...chain.lines,ln('s3','p4','p5')]}}),
  'CAD_SWEEP','/commands/4/path',{reason:'path',cause:'several'});
 add('path joined only by position',d=>sweep(d,{pathSketch:{points:[...chain.points,pt('p2b',0,5)],lines:[ln('s1','p1','p2'),ln('s2','p2b','p3')]}}),
  'CAD_SWEEP','/commands/4/path',{reason:'path',cause:'several'});
 add('helix pitch below bounds',d=>sweep(d,{path:helix({pitch:0.0005})}),'CAD_RANGE','/commands/4/path/pitch');
 add('helix pitch beyond bounds after conversion',d=>{d.unit='m';sweep(d,{path:helix({pitch:2})});},'CAD_RANGE','/commands/4/path/pitch');
 add('helix of too few turns',d=>sweep(d,{path:helix({turns:0.05})}),'CAD_RANGE','/commands/4/path/turns');
 add('helix of too many turns',d=>sweep(d,{path:helix({turns:21})}),'CAD_RANGE','/commands/4/path/turns');
 add('helix about an unknown plane',d=>sweep(d,{path:helix({axis:{plane:'wp9',axis:'normal',flip:false}})}),'CAD_ID_UNKNOWN','/commands/4/path/axis/plane');
 add('helix about a plane axis z',d=>sweep(d,{path:helix({axis:{plane:'XY',axis:'z',flip:false}})}),'CAD_SCHEMA','/commands/4/path/axis/axis');
 add('helix about a face of a later feature',d=>{sweep(d,{path:helix({axis:{face:'body1/extrude14/sketch15/end',flip:false}})});
  d.commands.push({op:'extrude',id:'extrude14',sketch:'sketch15',body:'body1',operation:'join',depth:1,flip:false});},'CAD_FEATURE_ORDER','/commands/4');
 add('sweep joining an unknown body',d=>sweep(d,{extra:{operation:'join',body:'body9'}}),'CAD_ID_UNKNOWN','/commands/4/body');
 add('sweep body that already exists',d=>sweep(d,{extra:{body:'body1'}}),'CAD_ID_DUPLICATE','/commands/4/body');
 add('loft of one section',d=>loft(d,{extra:{sections:[{sketch:'sketch12'}]}}),'CAD_SCHEMA','/commands/4/sections');
 add('loft of 17 sections',d=>loft(d,{extra:{sections:Array.from({length:17},(_,k)=>({sketch:'s'+k}))}}),'CAD_SCHEMA','/commands/4/sections',{count:17,limit:16});
 add('loft naming a section twice',d=>loft(d,{extra:{sections:[{sketch:'sketch12'},{sketch:'sketch12'}]}}),'CAD_SCHEMA','/commands/4/sections');
 add('section with a start point',d=>loft(d,{extra:{sections:[{sketch:'sketch12',start:'c12'},{sketch:'sketch13'}]}}),'CAD_SCHEMA','/commands/4/sections/0/start');
 add('section that is a sketch ID',d=>loft(d,{extra:{sections:['sketch12','sketch13']}}),'CAD_SCHEMA','/commands/4/sections/0');
 add('section that does not exist',d=>loft(d,{extra:{sections:[{sketch:'sketch7'},{sketch:'sketch13'}]}}),'CAD_ID_UNKNOWN','/commands/4/sections/0/sketch');
 add('section an extrusion uses',d=>loft(d,{extra:{sections:[{sketch:'sketch12'},{sketch:'sketch1'}]}}),'CAD_SKETCH_REUSED','/commands/4');
 add('section of no loop',d=>loft(d,{second:{points:[pt('e1',0,0),pt('e2',1,0)],lines:[ln('e',  'e1','e2')]}}),
  'CAD_LOFT','/commands/4/sections/1',{reason:'section',sketch:'sketch13',cause:'none'});
 add('section of two circles',d=>loft(d,{first:{points:[pt('c12',0,0)],circles:[{id:'a1',center:'c12',r:1},{id:'a2',center:'c12',r:2}]}}),
  'CAD_LOFT','/commands/4/sections/0',{reason:'section',sketch:'sketch12',cause:'several'});
 add('section of a square with a diagonal',d=>loft(d,{second:{points:[pt('q1',0,0),pt('q2',1,0),pt('q3',1,1),pt('q4',0,1)],
  lines:[ln('m1','q1','q2'),ln('m2','q2','q3'),ln('m3','q3','q4'),ln('m4','q4','q1'),ln('m5','q1','q3')]}}),
  'CAD_LOFT','/commands/4/sections/1',{reason:'section',sketch:'sketch13',cause:'several'});
 add('split side of a sweep profile',d=>{sweep(d,{pathSketch:chain});d.commands[3]=sk('sketch9','XY',{points:[pt('r1',0,0),pt('r2',1,0),pt('r3',0,1)],
  lines:[ln('t1','r1','r2'),ln('t2','r2','r3'),ln('t3','r3','r1')]});d.commands.push({op:'split_side',id:'split16',line:'t1',children:['part17','part18']});},
  'CAD_SCHEMA','/commands/5');
 add('split side of a loft first section',d=>{loft(d,{first:{points:[pt('r1',0,0),pt('r2',1,0),pt('r3',0,1)],lines:[ln('t1','r1','r2'),ln('t2','r2','r3'),ln('t3','r3','r1')]}});
  d.commands.push({op:'split_side',id:'split16',line:'t1',children:['part17','part18']});},'CAD_SCHEMA','/commands/5');
 add('pattern of a sweep',d=>{sweep(d,{extra:{operation:'join',body:'body1'}});d.commands.push({op:'pattern',id:'pattern16',body:'body1',features:['sweep10'],kind:'mirror',plane:'YZ'});},
  'CAD_PATTERN','/commands/5',{reason:'feature',feature:'sweep10',cause:'kind'});
 // version 4 files keep the version 4 grammar and its pointers
 add4('a version 5 key',d=>{d.commands[1].operation='new';},'CAD_SCHEMA','/commands/1/operation');
 add4('arcs',d=>{d.commands[0].arcs=[];},'CAD_SCHEMA','/commands/0/arcs');
 add4('a version 5 constraint',d=>rule(d,{id:'k9',kind:'coordinate',point:'a',axis:'x',value:0}),'CAD_SCHEMA','/commands/0/constraints/7/kind');
 add4('face-attached workplane',d=>{d.workplanes.push({id:'wp9',on_face:prefix+'end'});},'CAD_PLANE_UNSUPPORTED','/workplanes/0/on_face');
 add4('an extrusion before its sketch',d=>{d.commands.reverse();},'CAD_ID_UNKNOWN','/commands/0/sketch');
 add4('a sketch used by two extrusions',d=>{d.commands.push({op:'extrude',id:'extrude8',sketch:'sketch1',body:'body9',depth:3});},'CAD_SKETCH_REUSED','/commands/2');
 add4('dangling line end',d=>{d.commands[0].lines[0].end='z';},'CAD_ID_UNKNOWN','/commands/0/lines/0/end');
 // version 10 (sections 3-6): material properties, the electric category and studies
 const copper={id:'mat8',name:'Copper',thermal_conductivity:390,density:8940,specific_heat:385,electrical_conductivity:5.8e7};
 const potential=(d,c)=>{d.conditions.push({id:'bc9',kind:'potential',volts:1,faces:[],unresolved:[],...c});};
 const study=(d,x)=>{d.studies.push({id:'study9',name:'Run',...x});};
 const time={end_s:60,steps:10};
 add('density as text',d=>physics(d,{materials:[{...copper,density:'8940'}]}),'CAD_SCHEMA','/materials/0/density');
 add('density zero',d=>physics(d,{materials:[{...copper,density:0}]}),'CAD_RANGE','/materials/0/density');
 add('specific heat above bounds',d=>physics(d,{materials:[{...copper,specific_heat:1.5e5}]}),'CAD_RANGE','/materials/0/specific_heat');
 add('electrical conductivity above bounds',d=>physics(d,{materials:[{...copper,electrical_conductivity:2e9}]}),'CAD_RANGE','/materials/0/electrical_conductivity');
 add('electrical conductivity zero',d=>physics(d,{materials:[{...copper,electrical_conductivity:0}]}),'CAD_RANGE','/materials/0/electrical_conductivity');
 add('potential without volts',d=>{d.conditions.push({id:'bc9',kind:'potential',faces:[],unresolved:[]});},'CAD_SCHEMA','/conditions/2/volts');
 add('potential with amperes',d=>potential(d,{amperes:5}),'CAD_SCHEMA','/conditions/2/amperes');
 add('a current electrode',d=>{d.conditions.push({id:'bc9',kind:'current',amperes:5,faces:[],unresolved:[]});},'CAD_SCHEMA','/conditions/2/kind');
 add('potential beyond bounds',d=>potential(d,{volts:-2e6}),'CAD_RANGE','/conditions/2/volts');
 add('a face in two potentials',d=>{potential(d,{faces:[prefix+'end']});potential(d,{id:'bc10',volts:0,faces:[prefix+'end']});},
  'CAD_CONDITION_OVERLAP','/conditions/3/faces/0',{face:prefix+'end',condition:'bc9',kind:'potential'});
 add('missing studies',d=>{delete d.studies;},'CAD_SCHEMA','/studies');
 add('seventeen studies',d=>{for(let k=0;k<17;k++)d.studies.push({id:'study'+(20+k),name:'Run',kind:'electric'});},'CAD_SCHEMA','/studies',{count:17,limit:16});
 add('unknown study kind',d=>study(d,{kind:'modal'}),'CAD_SCHEMA','/studies/0/kind');
 add('study with an unknown key',d=>study(d,{kind:'electric',colour:'red'}),'CAD_SCHEMA','/studies/0/colour');
 add('electric study with a time grid',d=>study(d,{kind:'electric',time}),'CAD_SCHEMA','/studies/0/time');
 add('transient study without a time grid',d=>study(d,{kind:'transient_heat',initial_kelvin:300}),'CAD_SCHEMA','/studies/0/time');
 add('Joule study with a time grid alone',d=>study(d,{kind:'joule',time}),'CAD_SCHEMA','/studies/0');
 add('study name of spaces',d=>study(d,{kind:'electric',name:'  '}),'CAD_SCHEMA','/studies/0/name');
 add('study id used by a condition',d=>study(d,{kind:'electric',id:'bc2'}),'CAD_ID_DUPLICATE','/studies/0/id');
 add('time grid with an unknown key',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{...time,dt:1}}),'CAD_SCHEMA','/studies/0/time/dt');
 add('fractional steps',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{...time,steps:10.5}}),'CAD_SCHEMA','/studies/0/time/steps');
 add('initial temperature as text',d=>study(d,{kind:'transient_heat',initial_kelvin:'300',time}),'CAD_SCHEMA','/studies/0/initial_kelvin');
 add('initial temperature below bounds',d=>study(d,{kind:'joule',initial_kelvin:0.5,time}),'CAD_RANGE','/studies/0/initial_kelvin');
 add('end time zero',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{...time,end_s:0}}),'CAD_RANGE','/studies/0/time/end_s');
 add('ten thousand and one steps',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{...time,steps:10001,save_every:100}}),'CAD_RANGE','/studies/0/time/steps');
 add('zero steps',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{...time,steps:0}}),'CAD_RANGE','/studies/0/time/steps');
 add('two hundred and one steps saved every step',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{end_s:60,steps:201}}),'CAD_RANGE','/studies/0/time/save_every');
 add('202 saved times with a remainder',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{end_s:60,steps:401,save_every:2}}),'CAD_RANGE','/studies/0/time/save_every');
 add('saving beyond the last step',d=>study(d,{kind:'transient_heat',initial_kelvin:300,time:{...time,save_every:11}}),'CAD_RANGE','/studies/0/time/save_every');
 add('a condition range before a study range',d=>{potential(d,{volts:2e6});study(d,{kind:'transient_heat',initial_kelvin:0,time});},'CAD_RANGE','/conditions/2/volts');
 // version 11 (sections 3-6): elastic properties, the structural category and structural studies
 const elastic={id:'mat8',name:'Steel',thermal_conductivity:45,young_modulus:2e11,poisson_ratio:0.3,thermal_expansion:1.2e-5};
 const structural=(d,c)=>{d.conditions.push({id:'bc9',faces:[],unresolved:[],...c});};
 add('Young modulus as text',d=>physics(d,{materials:[{...elastic,young_modulus:'2e11'}]}),'CAD_SCHEMA','/materials/0/young_modulus');
 add('Young modulus zero',d=>physics(d,{materials:[{...elastic,young_modulus:0}]}),'CAD_RANGE','/materials/0/young_modulus');
 add('Young modulus above bounds',d=>physics(d,{materials:[{...elastic,young_modulus:2e13}]}),'CAD_RANGE','/materials/0/young_modulus');
 add('Poisson ratio of one half',d=>physics(d,{materials:[{...elastic,poisson_ratio:0.5}]}),'CAD_RANGE','/materials/0/poisson_ratio');
 add('negative Poisson ratio',d=>physics(d,{materials:[{...elastic,poisson_ratio:-0.1}]}),'CAD_RANGE','/materials/0/poisson_ratio');
 add('thermal expansion above bounds',d=>physics(d,{materials:[{...elastic,thermal_expansion:2e-3}]}),'CAD_RANGE','/materials/0/thermal_expansion');
 add('thermal expansion below bounds',d=>physics(d,{materials:[{...elastic,thermal_expansion:-2e-4}]}),'CAD_RANGE','/materials/0/thermal_expansion');
 add('displacement without components',d=>structural(d,{kind:'displacement'}),'CAD_SCHEMA','/conditions/2');
 add('displacement with an unknown component',d=>structural(d,{kind:'displacement',dx:0,dw:1}),'CAD_SCHEMA','/conditions/2/dw');
 add('displacement component as text',d=>structural(d,{kind:'displacement',dy:'1'}),'CAD_SCHEMA','/conditions/2/dy');
 add('fixed with a value',d=>structural(d,{kind:'fixed',kelvin:300}),'CAD_SCHEMA','/conditions/2/kelvin');
 add('force without fz',d=>structural(d,{kind:'force',fx:0,fy:1}),'CAD_SCHEMA','/conditions/2/fz');
 add('pressure without pa',d=>structural(d,{kind:'pressure'}),'CAD_SCHEMA','/conditions/2/pa');
 add('a buckle condition',d=>structural(d,{kind:'buckle'}),'CAD_SCHEMA','/conditions/2/kind');
 add('displacement beyond bounds',d=>structural(d,{kind:'displacement',dz:-1.5e6}),'CAD_RANGE','/conditions/2/dz');
 add('pressure beyond bounds',d=>structural(d,{kind:'pressure',pa:2e10}),'CAD_RANGE','/conditions/2/pa');
 add('force beyond bounds',d=>structural(d,{kind:'force',fx:0,fy:-2e9,fz:0}),'CAD_RANGE','/conditions/2/fy');
 add('a face in two structural conditions',d=>{structural(d,{kind:'fixed',faces:[prefix+'end']});structural(d,{id:'bc10',kind:'pressure',pa:1,faces:[prefix+'end']});},
  'CAD_CONDITION_OVERLAP','/conditions/3/faces/0',{face:prefix+'end',condition:'bc9',kind:'fixed'});
 add('structural study with a reference temperature',d=>study(d,{kind:'structural',reference_kelvin:300}),'CAD_SCHEMA','/studies/0/reference_kelvin');
 add('thermo-structural study without a reference temperature',d=>study(d,{kind:'thermo_structural'}),'CAD_SCHEMA','/studies/0/reference_kelvin');
 add('thermo-structural study with a time grid',d=>study(d,{kind:'thermo_structural',reference_kelvin:300,time}),'CAD_SCHEMA','/studies/0/time');
 add('reference temperature as text',d=>study(d,{kind:'thermo_structural',reference_kelvin:'300'}),'CAD_SCHEMA','/studies/0/reference_kelvin');
 add('heat as a number',d=>study(d,{kind:'thermo_structural',reference_kelvin:300,heat:12}),'CAD_SCHEMA','/studies/0/heat');
 add('reference temperature below bounds',d=>study(d,{kind:'thermo_structural',reference_kelvin:0.5}),'CAD_RANGE','/studies/0/reference_kelvin');
 add('heat naming no study',d=>study(d,{kind:'thermo_structural',reference_kelvin:300,heat:'study99'}),'CAD_ID_UNKNOWN','/studies/0/heat');
 add('heat naming an electric study',d=>{study(d,{kind:'electric'});study(d,{id:'study10',kind:'thermo_structural',reference_kelvin:300,heat:'study9'});},
  'CAD_SCHEMA','/studies/1/heat');
 add('heat naming a thermo-structural study',d=>{study(d,{kind:'thermo_structural',reference_kelvin:300,heat:'study9'});},'CAD_SCHEMA','/studies/0/heat');
 add('a reference range before a heat reference',d=>{study(d,{kind:'thermo_structural',reference_kelvin:2001,heat:'study99'});},'CAD_RANGE','/studies/0/reference_kelvin');
 return out;
}

test('document errors carry a stable code and a JSON pointer',()=>{
 for(const {name,doc,code,path,params} of refusals())
  assert.throws(()=>S.readCadDocument(doc),e=>{
   assert.ok(e instanceof S.CadDocumentError,name);assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path,params},name);return true;},name);
 // a boolean used in order is accepted, and the consumed body may be named before the boolean
 const ok=S.readCadDocument(legacyFixtures().v2);
 ok.commands.push({op:'sketch',id:'sketch8',plane:'XY',points:[{id:'q1',xy:[0,0]},{id:'q2',xy:[1,0]},{id:'q3',xy:[0,1]}],
  lines:[{id:'m1',start:'q1',end:'q2'},{id:'m2',start:'q2',end:'q3'},{id:'m3',start:'q3',end:'q1'}],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude9',sketch:'sketch8',body:'body10',operation:'join',depth:1,flip:false});
 ok.commands[3].operation='new';
 ok.commands.push({op:'boolean',id:'boolean11',body:'body1',operation:'union',tools:['body10']});
 assert.equal(S.validateCadDocument(ok),ok);
 // legacy files: the version 1-3 rules and a dimension edit naming nothing
 const v1={...plate(1),fixed_temperatures:[{face:prefix+'end',kelvin:300}]};
 assert.throws(()=>S.readCadDocument(v1),e=>e.code==='CAD_VERSION'&&/boundary condition/.test(e.message));
 assert.throws(()=>S.readCadDocument({...plate(2),commands:[...plate(2).commands,{op:'split_side',line:'bottom',children:['x1','x2']}]}),
  e=>e.code==='CAD_VERSION'&&/face edits/.test(e.message));
 assert.throws(()=>S.readCadDocument({...plate(1),commands:[...plate(1).commands,{op:'set_dimension',target:'depth',value:3}]}),
  e=>e.code==='CAD_ID_UNKNOWN'&&e.path==='/commands/2/target');
 assert.throws(()=>S.readCadDocument({...plate(1),unit:'cm'}),e=>e.code==='CAD_UNIT','cm and in are version 4 units');
});

/** The example of cad_document_v8.md section 1, as the page writes it. */
/** The example of section 1 of cad_document_v<version>.md, as the page writes it. */
function contractExample(version=8){
 const page=require('node:fs').readFileSync(require('node:path').join(__dirname,`../../docs/packages/simcase/cad_document_v${version}.md`),'utf8');
 return JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]);
}

test('version 8 shells, patterns and drafts that the contract allows are kept as written',()=>{
 // the version 8 page's own example: every key in the writer's order, read as version 11 (studies [] is
 // the only addition besides the version), and saved byte for byte
 const example=contractExample(8),text=JSON.stringify(currentOf(v12Of(v11Of(v10Of(v9Of(example))))));
 assert.equal(example.version,8);
 assert.equal(JSON.stringify(S.readCadDocument(example)),text);
 assert.equal(JSON.stringify(M.readModel3dSession(JSON.parse(M.writeModel3dSession(JSON.parse(text)))).document),text);
 for(const c of example.commands.filter(c=>['shell','pattern','draft'].includes(c.op)))
  assert.deepEqual(Object.keys(c),c.op==='pattern'?[...S.CAD_PATTERN_KEYS[c.kind]]:{shell:['op','id','body','thickness','open'],draft:['op','id','body','angle','neutral','flip','faces']}[c.op]);
 // the IDs of the new commands are in the one namespace and raise next_id
 assert.deepEqual(S.allocateIds({...example,next_id:9},['x']).ids,['x9']);
 assert.throws(()=>S.readCadDocument({...example,materials:[{id:'pattern11',name:'Steel',thermal_conductivity:45}],bodies:[]}),
  e=>e.code==='CAD_ID_DUPLICATE'&&e.path==='/materials/0/id');
 // every kind and both direction forms; a face of an earlier feature, of a copy or a workplane on a face
 const base=S.readCadDocument(legacyFixtures().v2);
 base.workplanes=[{id:'wp20',on_face:prefix+'end',offset:0}];
 base.commands.push({op:'sketch',id:'sketch8',plane:'XY',points:[{id:'p9',xy:[5,5]}],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'hole',id:'hole10',sketch:'sketch8',body:'body1',diameter:2,depth:'through'});
 const kinds=[
  {op:'pattern',id:'pattern11',body:'body1',features:['hole10'],kind:'linear',direction:{face:prefix+'end',flip:true},spacing:3,count:3},
  {op:'pattern',id:'pattern12',body:'body1',features:['hole10'],kind:'circular',axis:{plane:'wp20',axis:'normal',flip:false},angle:90,count:2},
  {op:'pattern',id:'pattern13',body:'body1',features:['hole10'],kind:'mirror',plane:'wp20'},
  {op:'draft',id:'draft14',body:'body1',angle:45,neutral:'wp20',flip:true,faces:[side('top'),'body1/pattern11/2/hole10/sketch8/wall/p9']},
  {op:'shell',id:'shell15',body:'body1',thickness:1000,open:[prefix+'end','body1/shell15x/inner/extrude1/sketch1/end']}];
 const all={...base,commands:[...base.commands,...kinds],next_id:16},again=JSON.stringify(all);
 assert.equal(JSON.stringify(S.readCadDocument(JSON.parse(again))),again);
 // a face of a feature that is no command (a copy's or an inner wall's tail) is left to the worker
 // exactly 256 applications are allowed; a mirror makes one per feature
 const limit={...base,commands:[...base.commands],next_id:30};
 for(let k=0;k<4;k++)limit.commands.push({op:'pattern',id:'pattern'+(11+k),body:'body1',features:['hole10'],kind:'linear',
  direction:{plane:'XY',axis:'x',flip:false},spacing:1,count:64});
 limit.commands.push({op:'pattern',id:'pattern15',body:'body1',features:['hole10'],kind:'linear',direction:{plane:'XY',axis:'y',flip:false},spacing:1,count:4});
 limit.commands.push({op:'pattern',id:'pattern16',body:'body1',features:['hole10'],kind:'mirror',plane:'YZ'});
 assert.ok(S.readCadDocument(limit),'4 × 63 + 3 + 1 = 256 applications');
 limit.commands[8].count=5;
 assert.throws(()=>S.readCadDocument(limit),e=>{
  assert.deepEqual([e.code,e.path,e.params],['CAD_PATTERN','/commands/9',{reason:'limit',applications:257,limit:256}]);return true;});
 assert.equal(S.CAD_PATTERN_LIMIT,256);
});

test('version 9 sweeps and lofts that the contract allows are kept as written',()=>{
 // the version 9 page's own example: read as version 11 (studies [] is the only addition besides the
 // version) and saved byte for byte, keys in the writers' order
 const example=contractExample(9),text=JSON.stringify(currentOf(v12Of(v11Of(v10Of(example)))));
 assert.equal(example.version,9);
 assert.equal(JSON.stringify(S.readCadDocument(example)),text);
 assert.equal(JSON.stringify(M.readModel3dSession(JSON.parse(M.writeModel3dSession(JSON.parse(text)))).document),text);
 for(const c of example.commands.filter(c=>c.op==='sweep'||c.op==='loft')){
  assert.deepEqual(Object.keys(c),c.op==='sweep'?['op','id','sketch','body','operation','path']:['op','id','body','operation','sections']);
  if(c.op==='sweep')assert.deepEqual(Object.keys(c.path),[...S.CAD_SWEEP_PATH_KEYS[Object.hasOwn(c.path,'sketch')?'sketch':'helix']]);
 }
 // the bodies they make are bodies of the model; an arc's centre is not a node of the path's chain
 assert.deepEqual(['body4','body8','body13','body20'].map(b=>example.commands.some(c=>c.body===b&&S.cadCreatesBody(c))),[true,true,true,true]);
 assert.equal(S.pathChain(example.commands[0]),null);
 assert.deepEqual(example.commands.filter(c=>c.op==='sketch').map(S.closedLoops),[0,2,1,1,1,1,1,1]);
 // a path joined through a coincident constraint; a helix about a face, left-handed, at the bounds;
 // a sweep that cuts an earlier body; a loft of 16 sections
 const base=S.readCadDocument(legacyFixtures().v2);
 const sk=(id,plane,more)=>({op:'sketch',id,plane,points:[],lines:[],arcs:[],circles:[],constraints:[],...more});
 const circle=(c,x=0)=>({points:[{id:'c'+c,xy:[x,0]}],circles:[{id:'o'+c,center:'c'+c,r:1}]});
 const doc={...base,next_id:60,commands:[...base.commands,
  sk('sketch8','ZX',{points:[{id:'p1',xy:[0,0]},{id:'p2',xy:[0,5]},{id:'p2b',xy:[0,5]},{id:'p3',xy:[5,5]}],
   lines:[{id:'s1',start:'p1',end:'p2'},{id:'s2',start:'p2b',end:'p3'},{id:'aid',start:'p1',end:'p3',construction:true}],
   constraints:[{id:'join',kind:'coincident',points:['p2','p2b']}]}),
  sk('sketch9','XY',circle(9,5)),
  {op:'sweep',id:'sweep10',sketch:'sketch9',body:'body1',operation:'cut',path:{sketch:'sketch8'}},
  sk('sketch11','ZX',circle(11,40)),
  {op:'sweep',id:'sweep12',sketch:'sketch11',body:'body13',operation:'new',
   path:{axis:{face:prefix+'end',flip:true},pitch:0.001,turns:20,hand:'left'}},
  sk('sketch14','XY',circle(14,80)),
  {op:'sweep',id:'sweep15',sketch:'sketch14',body:'body16',operation:'new',
   path:{axis:{plane:'YZ',axis:'y',flip:false},pitch:1000,turns:0.1,hand:'right'}},
  ...Array.from({length:16},(_,k)=>sk('sketch'+(20+k),'XY',circle(20+k,120))),
  {op:'loft',id:'loft40',body:'body41',operation:'new',sections:Array.from({length:16},(_,k)=>({sketch:'sketch'+(20+k)}))}]};
 const again=JSON.stringify(doc);
 assert.equal(JSON.stringify(S.readCadDocument(JSON.parse(again))),again);
});

/** A version 6 document with two bodies and every list in use (version 6 sections 1 and 4-6). The
 * second body stands apart from the plate, so the plate's faces are the same as alone. */
function twoBodies(){
 const doc=S.readCadDocument(legacyFixtures().v2);
 doc.commands.push({op:'sketch',id:'sketch8',plane:'XY',points:[{id:'q1',xy:[30,0]},{id:'q2',xy:[31,0]},{id:'q3',xy:[30,1]}],
  lines:[{id:'m1',start:'q1',end:'q2'},{id:'m2',start:'q2',end:'q3'},{id:'m3',start:'q3',end:'q1'}],arcs:[],circles:[],
  constraints:[{id:'k1',kind:'fixed',point:'q1'},{id:'k2',kind:'horizontal',line:'m1'},{id:'k3',kind:'vertical',line:'m3'},
   {id:'k4',kind:'length',line:'m1',value:1},{id:'k5',kind:'length',line:'m3',value:1}]},
  {op:'extrude',id:'extrude9',sketch:'sketch8',body:'body10',operation:'new',depth:1,flip:true});
 doc.next_id=16;
 doc.materials=[{id:'mat11',name:'Steel',thermal_conductivity:45},{id:'mat12',name:'Steel',thermal_conductivity:1e5},
  {id:'mat13',name:'  Glass wool  ',thermal_conductivity:0.04}];
 doc.bodies=[{body:'body10',mesh_size:0.5},{body:'body1',material:'mat11',heat_source_density:0}];
 doc.interfaces=[{bodies:['body10','body1'],state:'separated'}];
 doc.conditions.push({id:'bc14',kind:'mesh_size',size:0.25,faces:[prefix+'start'],unresolved:[]},
  {id:'bc15',kind:'heat_flux',flux:-1e9,faces:[side('top')],unresolved:[]});
 return doc;
}

test('version 10 material properties, electric conditions and studies that the contract allows are kept as written',()=>{
 // the version 10 page's own example: read as version 11 (only the version changes) and saved byte for
 // byte, keys in the writers' order
 const example=contractExample(10),text=JSON.stringify(currentOf(v12Of(v11Of(example))));
 assert.equal(example.version,10);
 assert.equal(JSON.stringify(S.readCadDocument(example)),text);
 assert.equal(JSON.stringify(M.readModel3dSession(JSON.parse(M.writeModel3dSession(JSON.parse(text)))).document),text);
 assert.deepEqual(Object.keys(example).slice(-2),['conditions','studies']);
 assert.deepEqual(Object.keys(example.materials[0]),['id','name','thermal_conductivity',...S.CAD_MATERIAL_PROPERTIES]);
 assert.deepEqual(example.studies.map(x=>Object.keys(x)),[['id','name','kind'],['id','name','kind','initial_kelvin','time'],
  ['id','name','kind','initial_kelvin','time']]);
 // a face in one thermal, one electric and one mesh size condition; a material with some properties
 // only; a steady Joule study; the bounds of every new field; a default save_every kept as written
 const doc=S.readCadDocument(legacyFixtures().v2);
 doc.materials=[{id:'mat9',name:'Board',thermal_conductivity:0.3,specific_heat:1e5},
  {id:'mat10',name:'Wire',thermal_conductivity:1e5,density:1e5,electrical_conductivity:1e9}];
 doc.bodies=[{body:'body1',material:'mat10'}];
 doc.conditions.push({id:'bc11',kind:'potential',volts:-1e6,faces:[prefix+'end'],unresolved:[]},
  {id:'bc12',kind:'potential',volts:1e6,faces:[side('top')],unresolved:[]},
  {id:'bc13',kind:'mesh_size',size:1,faces:[prefix+'end'],unresolved:[]});
 doc.studies=[{id:'study14',name:'Steady',kind:'joule'},{id:'study15',name:'Short',kind:'joule',initial_kelvin:1,time:{end_s:1e-6,steps:1,save_every:1}},
  {id:'study16',name:'Long',kind:'transient_heat',initial_kelvin:2000,time:{end_s:1e9,steps:10000,save_every:50}},
  {id:'study18',name:'Every step',kind:'transient_heat',initial_kelvin:300,time:{end_s:1,steps:200}},
  {id:'study19',name:'Remainder',kind:'transient_heat',initial_kelvin:300,time:{end_s:1,steps:399,save_every:2}},
  {id:'study17',name:'  Resistance  ',kind:'electric'}];
 doc.next_id=20;
 const again=JSON.stringify(doc);
 assert.equal(JSON.stringify(S.readCadDocument(JSON.parse(again))),again);
 // studies take IDs from next_id in the one namespace
 assert.deepEqual(S.allocateIds(doc,['study']).ids,['study20']);
 assert.throws(()=>S.readCadDocument({...doc,studies:[...doc.studies,{id:'mat9',name:'x',kind:'electric'}]}),
  e=>e.code==='CAD_ID_DUPLICATE'&&e.path==='/studies/6/id');
 assert.equal(S.CAD_STUDY_LIMIT,16);assert.equal(S.CAD_STEP_LIMIT,10000);assert.equal(S.CAD_SAVED_LIMIT,201);
 // the saved times: t_0, every save_every-th step and t_end, once
 assert.deepEqual([[200,1],[399,2],[400,2],[10000,50],[7,3],[1,1]].map(([n,k])=>S.cadSavedTimes(n,k)),[201,201,201,201,4,2]);
});

test('version 11 elastic properties, structural conditions and studies that the contract allows are kept as written',()=>{
 // the version 11 page's own example: read as the current version (only the version changes) and saved byte for
 // byte, keys in the writers' order
 const example=contractExample(11),text=JSON.stringify(currentOf(v12Of(example)));
 assert.equal(example.version,11);
 assert.equal(JSON.stringify(S.readCadDocument(example)),text);
 assert.equal(JSON.stringify(M.readModel3dSession(JSON.parse(M.writeModel3dSession(JSON.parse(text)))).document),text);
 assert.deepEqual(Object.keys(example.materials[0]),['id','name','thermal_conductivity','density','specific_heat',...S.CAD_ELASTIC_PROPERTIES]);
 assert.deepEqual(example.studies.map(x=>Object.keys(x)),[['id','name','kind'],['id','name','kind','reference_kelvin'],
  ['id','name','kind','initial_kelvin','time'],['id','name','kind','reference_kelvin','heat']]);
 assert.deepEqual(S.CAD_STRUCTURAL_KINDS,['fixed','displacement','symmetry','pressure','force']);
 assert.deepEqual(S.CAD_SUPPORT_KINDS,['fixed','displacement','symmetry']);
 // a face in one thermal, one electric, one structural and one mesh size condition; a displacement
 // with one or two components, zero allowed; the bounds of every new field; a heat naming a Joule study
 const doc=S.readCadDocument(legacyFixtures().v2);
 doc.unit='m';
 doc.materials=[{id:'mat9',name:'Rubber',thermal_conductivity:0.2,young_modulus:1e-3,poisson_ratio:0.4999,thermal_expansion:-1e-4},
  {id:'mat10',name:'Stiff',thermal_conductivity:1,electrical_conductivity:1,young_modulus:1e13,poisson_ratio:0,thermal_expansion:1e-3}];
 doc.bodies=[{body:'body1',material:'mat10'}];
 doc.conditions.push({id:'bc11',kind:'displacement',dz:1e3,faces:[prefix+'end'],unresolved:[]},
  {id:'bc12',kind:'potential',volts:1,faces:[prefix+'end'],unresolved:[]},
  {id:'bc13',kind:'mesh_size',size:0.001,faces:[prefix+'end'],unresolved:[]},
  {id:'bc14',kind:'displacement',dx:0,dy:-1e3,faces:[side('top')],unresolved:[]},
  {id:'bc15',kind:'pressure',pa:-1e10,faces:[side('bottom')],unresolved:[]},
  {id:'bc16',kind:'force',fx:1e9,fy:-1e9,fz:0,faces:[side('left')],unresolved:[]},
  {id:'bc17',kind:'symmetry',faces:[side('right')],unresolved:[]},
  {id:'bc18',kind:'fixed',faces:[],unresolved:[]});
 doc.studies=[{id:'study19',name:'Joule',kind:'joule'},{id:'study20',name:'Hot',kind:'thermo_structural',reference_kelvin:1,heat:'study19'},
  {id:'study21',name:'Cold',kind:'thermo_structural',reference_kelvin:2000},{id:'study22',name:'Load',kind:'structural'}];
 doc.next_id=23;
 const again=JSON.stringify(doc);
 assert.equal(JSON.stringify(S.readCadDocument(JSON.parse(again))),again);
 // a heat named before or after its study: the reference is to the document's studies, in any order
 const later={...doc,studies:[doc.studies[1],doc.studies[0],...doc.studies.slice(2)]};
 assert.ok(S.readCadDocument(later));
 // 10^6 mm is the bound after the unit: 1000 m is allowed, 1000.001 m is not
 assert.throws(()=>S.readCadDocument({...doc,conditions:doc.conditions.map(c=>c.id==='bc11'?{...c,dz:1000.001}:c)}),
  e=>e.code==='CAD_RANGE'&&e.path==='/conditions/2/dz');
});

test('version 6 lists and condition kinds that the contract allows are kept as written',()=>{
 const doc=twoBodies(),text=JSON.stringify(doc);
 // names need not be unique, a material need not be used, a body entry need not name a material, a
 // default value is kept as written, an interface keeps the order it was written in, a face may be in
 // one thermal and one mesh size condition
 assert.equal(JSON.stringify(S.readCadDocument(JSON.parse(text))),text);
 assert.equal(JSON.stringify(M.readModel3dSession(JSON.parse(M.writeModel3dSession(doc))).document),text);
 assert.deepEqual(S.CAD_CONDITION_FIELDS,{fixed_temperature:['kelvin'],convection:['coefficient','ambient_kelvin'],heat_flux:['flux'],mesh_size:['size'],
  potential:['volts'],fixed:[],displacement:[],symmetry:[],pressure:['pa'],force:['fx','fy','fz']});
 assert.deepEqual(['fixed_temperature','convection','heat_flux','mesh_size','potential','fixed','force'].map(S.conditionCategory),
  ['thermal','thermal','thermal','mesh_size','electric','structural','structural']);
 // a material name is counted in code points: 80 four-byte characters are allowed
 assert.ok(S.readCadDocument({...doc,materials:[...doc.materials,{id:'mat16',name:'😀'.repeat(80),thermal_conductivity:1}],next_id:17}));
 // the identifiers of materials are in the one namespace and raise next_id on an allocation
 assert.deepEqual(S.allocateIds({...doc,next_id:11},['mat']).ids,['mat14']);
});

test('the worker reads version 6 lists and the new condition kinds',{skip:!WORKER},()=>{
 const doc=twoBodies(),reply=replay(doc);
 assert.ok(reply.ok,reply.refused);assert.equal(reply.bodies.length,2);
 // only fixed temperatures are prescribed; the other kinds are read by the mesh and the solve
 assert.deepEqual(reply.prescribed_temperature,{[prefix+'start']:'300 K',[prefix+'end']:'320 K'});
 const v5=replay(asV5(S.readCadDocument(legacyFixtures().v2)));
 assert.deepEqual(reply.bodies.find(b=>b.id==='body1')??reply.bodies[0],v5.bodies[0]);
 // a face of any kind of condition must resolve, as the faces of a fixed temperature must
 for(const kind of ['convection','heat_flux','mesh_size']){
  const values={convection:{coefficient:10,ambient_kelvin:300},heat_flux:{flux:1},mesh_size:{size:1}}[kind];
  const bad=twoBodies();bad.conditions.push({id:'bc16',kind,...values,faces:[side('nowhere')],unresolved:[]});bad.next_id=17;
  const r=replay(bad);assert.deepEqual([r.ok,r.code],[false,'CAD_REF_UNRESOLVED'],kind);
  // the mesh request too (one body: the mesh refusals of several bodies come first)
  const one=S.readCadDocument(legacyFixtures().v2);one.conditions.push({id:'bc9',kind,...values,faces:[side('nowhere')],unresolved:[]});
  const m=replay(one,true);assert.deepEqual([m.ok,m.code],[false,'CAD_REF_UNRESOLVED'],kind+' mesh');
 }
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

test('saved heat runs keep their embedded document at version 2, 3, 4 or 5',()=>{
 return import(root+'workspace-cad-heat-record.mjs').then(({isCadHeatRecord})=>{
  const f=legacyFixtures(),start=prefix+'start',end=prefix+'end';
  const record=document=>({result:'cad-steady-heat-v1',run:'r',mesh_key:'a'.repeat(64),document,settings:{h_mm:2,conductivity:10},
   mesh:{nodes:8,tetrahedra:6},maps:'not kept',values:{centre_k:310,centre_mm:[10,5,2.5],minimum_k:300,maximum_k:320,balance_w:0,
    outward_w:Object.fromEntries(S.conditionItems(document).fixed.map(c=>[c.face,1]))}});
  const v4=doc=>asV4(S.readCadDocument(doc));
  // a version 1 or 2 record embeds the document it was made from, of version 5 at most (version 6
  // section 11); a version 6 document is embedded only by a -v3 record
  const v5=doc=>asV5(S.readCadDocument(doc));
  for(const doc of [f.v2,f.split,v4(f.v2),v4(f.split),v5(f.v2),v5(f.split)]){
   const r=record(doc),text=JSON.stringify(r);
   assert.ok(isCadHeatRecord(r));assert.equal(JSON.stringify(r),text,'the record and its embedded document are not changed');
  }
  assert.equal(record(v5(f.v2)).values.outward_w[start],1);assert.ok(end);
  // a version 5 document labelled 4, a version 4 one labelled 5, a version 6 one: refused
  for(const doc of [f.pending,v5(f.pending),v4(f.pending),f.v1,{...v5(f.v2),version:4},
   {...v4(f.v2),version:5},S.readCadDocument(f.v2),{...v5(f.v2),version:6}])assert.equal(isCadHeatRecord(record(doc)),false);
 });
});

test('a saved heat run with maps keeps no tag for a face without a reference (version 5 section 10)',async()=>{
 const {isCadHeatRecord}=await import(root+'workspace-cad-heat-record.mjs');
 const b64=bytes=>Buffer.alloc(bytes).toString('base64');
 const doc=asV5(S.readCadDocument(legacyFixtures().v2)),start=prefix+'start',end=prefix+'end';
 // four faces: the two caps with references and conditions, and two faces without a reference
 const tris=[2,2,4,4],faces=[[start],[end],[],[]];
 const record=(names=faces,boundary=null)=>({result:'cad-steady-heat-v1',run:'r',mesh_key:'a'.repeat(64),document:doc,
  settings:{h_mm:2,conductivity:10},mesh:{nodes:8,tetrahedra:6},maps:'kept',
  values:{centre_k:310,centre_mm:[10,5,2.5],minimum_k:300,maximum_k:320,balance_w:0,outward_w:{[start]:1,[end]:-1}},
  field:{temperature_k:b64(64),nodes_m:b64(192),tetrahedra:b64(96),regions:b64(24),region_names:['body1'],
   boundary_faces:boundary??Object.fromEntries(names.flatMap((n,i)=>n.map(name=>[name,b64(tris[i]*12)])))},
  surface:{origin_m:[0,0,0],unit:'mm',regions:[{name:'body1'}],temperature_min:{value:300},temperature_max:{value:320},
   counts:{vertices:8,triangles:12},positions:b64(96),temperature:b64(32),indices:b64(144),triangle_faces:b64(48),
   faces:names.map((n,i)=>({id:i,names:n,minus:['body1'],plus:[],triangle_count:tris[i]}))}});
 assert.ok(isCadHeatRecord(record()),'faces without a reference have no name and no boundary entry');
 assert.ok(isCadHeatRecord(record([[start],[end],['body1/extrude1/sketch1/side/top'],['body1/extrude1/sketch1/side/bottom']])),'all named, as before');
 // a tag written for an unnamed face, a boundary entry of the wrong size, two names, or a name used twice are refused
 // ... and so is a tag written as a face's name, with its boundary entry: '#' or '?' tags, a name
 // outside the reference grammar, or one whose feature is not in the run's document
 const bad=[record(faces,{[start]:b64(24),[end]:b64(24),'#body1/2':b64(48)}),record(faces,{[start]:b64(24),[end]:b64(12)}),
  record([[start],[end,'x'],[],[]]),record([[start],[start],[],[]]),
  record([[start],[end],['#body1/2'],[]]),record([[start],[end],['?body1/extrude1/sketch1/side/a'],[]]),
  record([[start],[end],['body1/2'],[]]),record([[start],[end],['body1/extrude9/sketch1/end'],[]])];
 bad.forEach((r,i)=>assert.equal(isCadHeatRecord(r),false,'bad record '+i));
 const wrongCount=record();wrongCount.surface.faces[2].triangle_count=0;assert.equal(isCadHeatRecord(wrongCount),false,'triangle_count is still checked');
});

function replay(doc,plc=false){
 const job=spawnSync(WORKER,plc?['--plc']:[],{input:JSON.stringify(doc),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}

test('the worker refuses each document error with the same code and pointer',{skip:!WORKER},()=>{
 for(const {name,doc,code,path,params} of refusals()){
  const r=replay(doc);assert.equal(r.ok,false,name);
  assert.deepEqual({code:r.code,path:r.path,params:r.params},{code,path,params},name);
 }
 const newer=replay({...S.readCadDocument(plate(1)),version:17});
 assert.deepEqual([newer.code,newer.path],['CAD_VERSION_NEWER','/version']);
 // a version 4 to 15 file and its version 16 upgrade replay identically
 for(const doc of Object.values(legacyFixtures())){const v11=S.readCadDocument(doc);
  for(const older of [asV4,asV5,asV6,asV7,asV8,asV9,asV10,asV11,asV12,asV13,asV14,asV15])assert.deepEqual(replay(older(v11)),replay(v11),older.name);}
 // the page's example builds as written: the copies, the drafted pin and the shell's inner walls are
 // named as section 5 names them
 const example=contractExample();
 const r=replay(example);assert.equal(r.ok,true,r.refused);
 const refs=r.bodies.flatMap(b=>b.face_table.map(f=>f.reference));
 for(const ref of ['body3/pattern11/3/extrude10/sketch5/side/pin','body3/extrude10/sketch5/side/pin',
  'body15/shell16/inner/extrude14/sketch13/start'])assert.ok(refs.includes(ref),ref);
 assert.ok(!refs.includes('body15/extrude14/sketch13/end'),'the open face is gone');
 assert.ok(Math.abs(r.bodies[1].measure.volume-(30*20*15-27*17*13.5))<1e-6,'the shell: abc - (a - 2t)(b - 2t)(c - t)');
 // the version 9 page's example builds with its conditions: the tube 5pi(20 + 10pi) (an annulus of
 // area 5pi along a straight run of 20 and a quarter bend of radius 20), the wire 30pi^2 (a circle of
 // radius 1 in a plane through the axis, at radius 5, 3 turns: area times 2pi * 5 * 3) and the
 // ruled fin 330; the vase's skin has no closed form and is checked by name only
 const v9=replay(contractExample(9));assert.equal(v9.ok,true,v9.refused);
 const volume=Object.fromEntries(v9.bodies.map(b=>[b.id,b.measure.volume]));
 assert.ok(Math.abs(volume.body4-5*Math.PI*(20+10*Math.PI))<1e-6,'the tube');
 assert.ok(Math.abs(volume.body8-30*Math.PI**2)<1e-6,'the wire');
 assert.ok(Math.abs(volume.body13-330)<1e-6,'the ruled fin');
 const named=new Set(v9.bodies.flatMap(b=>b.face_table.map(f=>f.reference)));
 for(const ref of ['body4/sweep3/sketch2/start','body4/sweep3/sketch2/end','body4/sweep3/sketch2/side/outer',
  'body4/sweep3/sketch2/side/inner','body8/sweep7/sketch6/side/wire','body8/sweep7/sketch6/start',
  'body13/loft12/sketch10/start','body13/loft12/sketch10/end','body13/loft12/sketch10/side/base-2',
  'body20/loft19/sketch16/side/foot','body20/loft19/sketch16/end'])assert.ok(named.has(ref),ref);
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
 const edited=replay(legacyFixtures().edited);assert.equal(edited.bodies[0].measure.volume,25*12*5);
});

test('the worker builds the version 5 constructs that the stage 2 worker refused, or refuses them by the contract',{skip:!WORKER},()=>{
 // Each was CAD_REPLAY before the feature steps. Now: an extruded circle and a flipped
 // extrusion build; a revolve about a profile line is CAD_REVOLVE (the axis must be x, y or a
 // construction line); a hole or an extrusion on an under-constrained sketch is
 // CAD_SKETCH_CONSTRAINTS (contract section 5); a plane on the plate's end face resolves.
 const base=()=>S.readCadDocument(plate(1)),cases=[];
 const add=(name,change,code,path)=>{const d=base();change(d);S.validateCadDocument(d);cases.push([name,d,code,path]);};
 add('extruded circle',d=>{d.commands[0]={op:'sketch',id:'sketch1',plane:'XY',points:[{id:'a',xy:[0,0]}],lines:[],arcs:[],
  circles:[{id:'rim',center:'a',r:5}],constraints:[{id:'origin',kind:'origin',point:'a'},{id:'dia',kind:'diameter',curve:'rim',value:10}]};},
  null,null);
 add('flipped extrusion',d=>{d.commands[1].flip=true;},null,null);
 add('revolve about a profile line',d=>{d.commands[1]={op:'revolve',id:'extrude1',sketch:'sketch1',body:'body1',operation:'new',axis:'left',angle:90,flip:false};},'CAD_REVOLVE','/commands/1');
 add('hole on a free point',d=>{d.commands.push({op:'sketch',id:'sketch8',plane:'XY',points:[{id:'p9',xy:[5,5]}],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'hole',id:'hole10',sketch:'sketch8',body:'body1',diameter:2,depth:'through'});},'CAD_SKETCH_CONSTRAINTS','/commands/3');
 add('second extrusion of a free triangle',d=>{d.commands.push({op:'sketch',id:'sketch8',plane:'XY',points:[{id:'q1',xy:[0,0]},{id:'q2',xy:[1,0]},{id:'q3',xy:[0,1]}],
  lines:[{id:'m1',start:'q1',end:'q2'},{id:'m2',start:'q2',end:'q3'},{id:'m3',start:'q3',end:'q1'}],arcs:[],circles:[],constraints:[]});
  d.commands.splice(1,0,d.commands.pop());d.commands.push({op:'extrude',id:'extrude9',sketch:'sketch8',body:'body10',operation:'new',depth:1,flip:false});},'CAD_SKETCH_CONSTRAINTS','/commands/3');
 add('face-attached plane',d=>{d.workplanes.push({id:'wp9',on_face:'body1/extrude1/sketch1/end',offset:0});
  d.commands.push({op:'sketch',id:'sketch8',plane:'wp9',points:[{id:'p9',xy:[5,5]}],lines:[],arcs:[],circles:[],constraints:[]});},null,null);
 for(const [name,doc,code,path] of cases){
  const r=replay(doc);
  if(code===null)assert.equal(r.ok,true,`${name}: ${r.refused}`);
  else assert.deepEqual([r.ok,r.code,r.path],[false,code,path],name);
 }
 const cut=base();cut.commands.push({op:'boolean',id:'boolean9',body:'body1',operation:'union',tools:['body1x']});
 assert.throws(()=>S.validateCadDocument(cut),e=>e.code==='CAD_ID_UNKNOWN');
});

test('the worker builds the plate on YZ, ZX and an explicit plane and blocks meshing an unresolved condition',{skip:!WORKER},()=>{
 const doc=S.readCadDocument(plate(1));
 // The 20 x 10 x 5 plate on each plane (contract section 4 frames): volume 1000 mm3 and its box.
 const built=(r,min,max,name)=>{assert.ok(r.ok,r.refused);assert.ok(Math.abs(r.bodies[0].measure.volume-1000)<=1e-9*1000,name);
  for(const i of [0,1,2])assert.ok(Math.abs(r.bodies[0].measure.bbox.min[i]-min[i])<=1e-9&&Math.abs(r.bodies[0].measure.bbox.max[i]-max[i])<=1e-9,`${name} ${JSON.stringify(r.bodies[0].measure.bbox)}`);};
 for(const [plane,max] of [['YZ',[5,20,10]],['ZX',[10,5,20]]])
  built(replay({...doc,commands:[{...doc.commands[0],plane},doc.commands[1]]}),[0,0,0],max,plane);
 const wp={...doc,workplanes:[{id:'wp2',origin:[0,0,7.5],x_axis:[1,0,0],normal:[0,0,1]}],commands:[{...doc.commands[0],plane:'wp2'},doc.commands[1]]};
 built(replay(wp),[0,0,7.5],[20,10,12.5],'explicit plane');
 for(const unit of ['cm','in']){
  const r=replay({...doc,unit});assert.ok(r.ok,r.refused);
  const k=S.CAD_UNITS[unit];assert.ok(Math.abs(r.bodies[0].measure.volume-1000*k**3)<=1e-9*1000*k**3);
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
 // version 6 section 3: body mesh sizes and the size of mesh size conditions are lengths
 (doc.bodies??[]).forEach((b,i)=>{if(b.mesh_size!==undefined)out.push([`/bodies/${i}/mesh_size`,b.mesh_size]);});
 doc.conditions.forEach((c,i)=>{if(c.kind==='mesh_size')out.push([`/conditions/${i}/size`,c.size]);});
 return out;
}

test('a unit change multiplies every stored length by the exact factor ratio and nothing else',()=>{
 const base=S.readCadDocument(legacyFixtures().pending);
 base.workplanes.push({id:'wp9',origin:[1.5,-2,3e3],x_axis:[1,0,0],normal:[0,0,1]});
 // version 6: physical values in SI units stay, mesh sizes are lengths
 base.materials=[{id:'mat10',name:'Steel',thermal_conductivity:45}];
 base.bodies=[{body:'body1',material:'mat10',heat_source_density:5e6,mesh_size:0.75}];
 base.conditions.push({id:'bc11',kind:'mesh_size',size:0.3,faces:[prefix+'start'],unresolved:[]},
  {id:'bc12',kind:'convection',coefficient:25,ambient_kelvin:290,faces:[prefix+'end'],unresolved:[]});
 base.next_id=13;
 assert.equal(lengths(base).filter(([p])=>/mesh_size|size$/.test(p)).length,2);
 for(const to of UNITS){
  const doc=D.changeCadUnit(base,to);S.validateCadDocument(doc);
  assert.equal(doc.unit,to);
  const k=S.CAD_UNITS.mm/S.CAD_UNITS[to];
  for(const [[path,v],[,w]] of lengths(base).map((x,i)=>[x,lengths(doc)[i]]))
   assert.ok(rel(w,v*k)<=2*Number.EPSILON||v===0,`${to} ${path}: ${w} vs ${v*k}`);
  // directions, temperatures, IDs and references are unchanged
  const strip=d=>JSON.stringify({...d,unit:null,workplanes:d.workplanes.map(w=>({...w,origin:null})),
   commands:d.commands.map(c=>c.op==='sketch'?{...c,points:c.points.map(p=>({...p,xy:null})),
    constraints:c.constraints.map(r=>r.kind==='length'?{...r,value:null}:r)}:c.op==='extrude'?{...c,depth:null}:c),
   bodies:d.bodies.map(b=>({...b,mesh_size:null})),conditions:d.conditions.map(c=>c.kind==='mesh_size'?{...c,size:null}:c)});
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
 const close=(a,b,what)=>assert.ok(rel(a,b)<=1e-12||Math.abs(a-b)<=1e-12*Math.max(...mm.bodies[0].measure.bbox.max.map(Math.abs)),`${what}: ${a} vs ${b}`);
 const same=(r,what)=>{
  assert.ok(r.ok,r.refused);close(r.bodies[0].measure.volume,mm.bodies[0].measure.volume,what+' volume');
  assert.deepEqual(r.prescribed_temperature,mm.prescribed_temperature,what);
  assert.deepEqual(r.bodies[0].face_table.map(f=>f.reference),mm.bodies[0].face_table.map(f=>f.reference),what);
  r.bodies[0].face_table.forEach((f,i)=>{close(f.area_mm2,mm.bodies[0].face_table[i].area_mm2,what+' area');
   f.centroid_mm.forEach((c,k)=>close(c,mm.bodies[0].face_table[i].centroid_mm[k],what+' centroid'));});
  assert.equal(r.bodies[0].mesh.vertices_mm.length,mm.bodies[0].mesh.vertices_mm.length,what);
  const flat=x=>x.flat(Infinity),mine=flat(r.bodies[0].mesh.vertices_mm),ref=flat(mm.bodies[0].mesh.vertices_mm);
  assert.equal(mine.length,ref.length,what);mine.forEach((v,i)=>close(v,ref[i],what+' vertex'));
 };
 for(const a of UNITS){
  const there=D.changeCadUnit(base,a);same(replay(there),'mm->'+a);
  for(const b of UNITS)same(replay(D.changeCadUnit(D.changeCadUnit(there,b),a)),`${a}->${b}->${a}`);
 }
});
