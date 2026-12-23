// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 16 clean-up and region features (docs/packages/simcase/cad_document_v16.md sections 5
// to 7, 9 and 11) in Studio: the reader's answers for the shared cases of cad_v16_features.json (the worker
// gives the same, tests/simcase/test_studio_cad_v16_features.py), the writers' key order, the dependents,
// deletion and moving of the four commands and the bodies they name, the unit change of a margin, and the
// words of the new faces. The worker refuses the features at replay until the worker side lands.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const CASES=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v16_features.json'),'utf8'));
let S,F,D,B,T,C;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');F=await import(root+'workspace-cad-features.mjs');
 D=await import(root+'workspace-cad-document.mjs');B=await import(root+'workspace-cad-boundaries.mjs');
 T=await import(root+'workspace-cad-tree.mjs');C=await import(root+'workspace-cad-changes.mjs');
});
/** A case's document (cad_v16_features.json): a number among the commands is a base command. */
function document(c){
 const commands=c.commands.map(x=>structuredClone(typeof x==='number'?CASES.base_commands[x]:x));
 if(c.assembly)return {format:'openphysics-cad',version:16,kind:'assembly',name:'Regions in a part',unit:'mm',next_id:20,
  parts:[{id:'part1',name:'Plates',next_id:20,files:[],workplanes:[],commands}],instances:[{id:'i1',part:'part1'}],
  constraints:[],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
 return Object.assign({format:'openphysics-cad',version:16,name:'Clean-up and regions',unit:'mm',next_id:20,files:[],workplanes:[],
  commands,materials:[],bodies:[],interfaces:[],conditions:[],studies:[]},structuredClone(c.top??{}));
}
const answer=doc=>{
 try{return {ok:S.readCadDocument(doc)};}
 catch(e){if(!(e instanceof S.CadDocumentError))throw e;return {error:{code:e.code,path:e.path,params:e.params}};}
};
const refused=(fn,code,pathTo,params)=>assert.throws(fn,e=>{
 assert.ok(e instanceof S.CadDocumentError,e.message);
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path:pathTo,params});return true;});
const base=extra=>document({commands:[0,1,2,3,...extra]});

test('the shared cases: Studio reads each version 16 document as the fixture says',()=>{
 assert.ok(CASES.cases.length>=60);
 for(const c of CASES.cases){
  const doc=document(c),got=answer(doc);
  if(c.expect===null){
   assert.ok(got.ok,`${c.name}: ${JSON.stringify(got.error)}`);
   assert.equal(JSON.stringify(got.ok),JSON.stringify(doc),c.name);  // read as written, keys in their order
  }else{
   assert.ok(got.error,`${c.name}: read`);
   const want={code:c.expect.code,path:c.expect.path};
   assert.deepEqual({code:got.error.code,path:got.error.path},want,c.name);
   if(Object.hasOwn(c.expect,'params'))assert.deepEqual(got.error.params,c.expect.params,c.name);
  }
 }
});

test('the four commands are unknown before version 16, and only those four are new',()=>{
 for(const op of ['repair','defeature','enclosure','cavity']){
  const c=CASES.cases.find(x=>x.name===`${op} in a version 15 document`);
  assert.ok(c,op);
  assert.deepEqual(answer(document(c)).error,{code:'CAD_SCHEMA',path:'/commands/4/op',params:undefined});
 }
 assert.deepEqual(Object.keys(S.CAD_OPTIONAL_KEYS),['repair','defeature','enclosure','cavity']);
 assert.equal(S.CAD_V16_LIMITS.keep,128);assert.equal(S.CAD_V16_LIMITS.around,64);
 assert.ok(S.cadCreatesBody({op:'enclosure'})&&S.cadCreatesBody({op:'cavity'}));
 assert.ok(!S.cadCreatesBody({op:'repair'})&&!S.cadCreatesBody({op:'defeature'}));
});

test('the writers order each command as the contract writes it (addFeature; the worker alike)',()=>{
 for(const w of CASES.writer){
  const {doc:out,id}=F.addFeature(base([]),structuredClone(w.command));
  const made=out.commands.find(c=>c.id===id);
  assert.deepEqual(Object.keys(made),w.keys,w.command.op);
  if(w.margin)assert.deepEqual(Object.keys(made.margin),w.margin);
 }
 // an ID from next_id with the op's prefix, and a region's body too
 const {doc:out,id}=F.addFeature(base([]),{op:'enclosure',shape:'sphere',around:'all',margin:1});
 assert.equal(id,'enclosure20');
 assert.deepEqual(out.commands.at(-1),{op:'enclosure',id:'enclosure20',body:'body21',shape:'sphere',around:'all',margin:1});
 assert.equal(F.CAD_COMMAND_PREFIXES.repair,'repair');assert.equal(F.CAD_COMMAND_PREFIXES.cavity,'cavity');
});

test('a body edited or named by a version 16 feature makes it a dependent; deleting is refused until it goes',()=>{
 const doc=base([{op:'repair',id:'repair10',body:'body3',gap_mm:0.01,patch_holes:true},
  {op:'defeature',id:'defeature11',body:'body3',holes_mm:1,keep:['body3/repair10/patch/0']},
  {op:'enclosure',id:'enclosure12',body:'body13',shape:'box',around:['body6'],margin:2},
  {op:'repair',id:'repair14',body:'body13',gap_mm:0.1},
  {op:'cavity',id:'cavity15',body:'body16',from:'body13'}]);
 S.validateCadDocument(doc);
 assert.deepEqual(F.featureDependents(doc,'extrude2'),['repair10','defeature11']);
 assert.deepEqual(F.featureDependents(doc,'extrude5'),['enclosure12']);
 assert.deepEqual(F.featureDependents(doc,'repair10'),['defeature11']);    // its patch is kept
 assert.deepEqual(F.featureDependents(doc,'enclosure12'),['repair14','cavity15']);
 refused(()=>F.deleteFeature(doc,'extrude5'),'CAD_FEATURE_IN_USE','/commands/3',{dependents:['enclosure12']});
 refused(()=>F.deleteFeature(doc,'repair10'),'CAD_FEATURE_IN_USE','/commands/4',{dependents:['defeature11']});
 refused(()=>F.deleteFeature(doc,'enclosure12'),'CAD_FEATURE_IN_USE','/commands/6',{dependents:['repair14','cavity15']});
 // from the end of the chain
 let next=F.deleteFeature(doc,'cavity15');next=F.deleteFeature(next,'repair14');next=F.deleteFeature(next,'enclosure12');
 next=F.deleteFeature(next,'extrude5');
 assert.deepEqual(next.commands.map(c=>c.id),['sketch1','extrude2','repair10','defeature11']);
 assert.deepEqual(F.featureDependents(doc,'cavity15'),[]);
 // around "all" names no body: the enclosure keeps any body before it
 const all=base([{op:'enclosure',id:'enclosure10',body:'body11',shape:'box',around:'all',margin:2}]);
 assert.deepEqual(F.featureDependents(all,'extrude5'),[]);
 assert.deepEqual(F.deleteFeature(all,'extrude5').commands.map(c=>c.id),['sketch1','extrude2','enclosure10']);
});

test('moving a version 16 feature before what it names is refused by the reader',()=>{
 const doc=base([{op:'repair',id:'repair10',body:'body6',gap_mm:0.01},
  {op:'enclosure',id:'enclosure11',body:'body12',shape:'box',around:['body6'],margin:2},
  {op:'cavity',id:'cavity13',body:'body14',from:'body12'},
  {op:'defeature',id:'defeature15',body:'body3',holes_mm:1,keep:['body3/repair16/patch/0']},
  {op:'repair',id:'repair16',body:'body3',gap_mm:0.01}]);
 assert.throws(()=>S.validateCadDocument(doc),e=>e.code==='CAD_FEATURE_ORDER'&&e.path==='/commands/7');
 const fine=F.moveFeature({...doc,commands:doc.commands.slice(0,7)},'repair10',4);
 assert.equal(fine.commands[4].id,'repair10');
 refused(()=>F.moveFeature(fine,'repair10',2),'CAD_FEATURE_ORDER','/commands/2',undefined);
 refused(()=>F.moveFeature(fine,'enclosure11',3),'CAD_FEATURE_ORDER','/commands/3',undefined);
 refused(()=>F.moveFeature(fine,'cavity13',4),'CAD_FEATURE_ORDER','/commands/4',undefined);
 // the keep of a later patch: moving the repair first makes the document whole
 assert.equal(F.moveFeature(doc,'repair16',7).commands[8].id,'defeature15');
});

test('editing a version 16 feature: its fields, not its body; the reader checks the values',()=>{
 const doc=base([{op:'repair',id:'repair10',body:'body3',gap_mm:0.01},
  {op:'enclosure',id:'enclosure11',body:'body12',shape:'box',around:'all',margin:2}]);
 assert.equal(F.editFeature(doc,'repair10',{gap_mm:0.5,patch_holes:true}).commands[4].patch_holes,true);
 refused(()=>F.editFeature(doc,'repair10',{body:'body6'}),'CAD_SCHEMA','/commands/4/body',undefined);
 refused(()=>F.editFeature(doc,'repair10',{gap_mm:2}),'CAD_RANGE','/commands/4/gap_mm',undefined);
 const cylinder=F.editFeature(doc,'enclosure11',{shape:'cylinder',margin:{axial:[0,1],radial:4},axis:'y'}).commands[5];
 assert.deepEqual(Object.keys(cylinder.margin),['radial','axial']);
 // only a cylinder has an axis (version 16 section 6.1): back to a box drops it; a box given one is refused
 const cyl=F.editFeature(doc,'enclosure11',{shape:'cylinder',margin:{axial:[0,1],radial:4},axis:'y'});
 assert.equal(Object.hasOwn(F.editFeature(cyl,'enclosure11',{shape:'box',margin:2}).commands[5],'axis'),false);
 refused(()=>F.editFeature(doc,'enclosure11',{axis:'z'}),'CAD_SCHEMA','/commands/5/axis',undefined);
 refused(()=>F.editFeature(doc,'enclosure11',{shape:'cylinder'}),'CAD_SCHEMA','/commands/5/margin',undefined);
 assert.deepEqual(T.FEATURE_PARAMETERS.enclosure,F.CAD_FEATURE_PARAMETERS.enclosure);
 for(const op of ['repair','defeature','enclosure','cavity'])assert.ok(T.FEATURE_OPS.includes(op)&&!T.FEATURE_PARAMETERS[op].includes('body'));
});

test('a unit change scales an enclosure margin and leaves the sizes in mm',()=>{
 const doc=base([{op:'repair',id:'repair10',body:'body3',gap_mm:0.5,short_edge_mm:0},
  {op:'defeature',id:'defeature11',body:'body3',fillets_mm:2},
  {op:'enclosure',id:'enclosure12',body:'body13',shape:'box',around:'all',margin:{x:[10,20],y:[0,5],z:[1,1]}},
  {op:'enclosure',id:'enclosure14',body:'body15',shape:'cylinder',around:['body3'],margin:{radial:30,axial:[10,0]}},
  {op:'enclosure',id:'enclosure16',body:'body17',shape:'sphere',around:['body6'],margin:40}]);
 const cm=D.changeCadUnit(doc,'cm'),at=id=>cm.commands.find(c=>c.id===id);
 assert.equal(at('repair10').gap_mm,0.5);assert.equal(at('defeature11').fillets_mm,2);
 assert.deepEqual(at('enclosure12').margin,{x:[1,2],y:[0,0.5],z:[0.1,0.1]});
 assert.deepEqual(at('enclosure14').margin,{radial:3,axial:[1,0]});
 assert.equal(at('enclosure16').margin,4);
});

test('the new faces in words, by the op of the command their reference names',()=>{
 const word=(en)=>en;
 const doc=base([{op:'repair',id:'repair10',body:'body3',gap_mm:0.01,patch_holes:true},
  {op:'enclosure',id:'enclosure11',body:'body12',shape:'box',around:'all',margin:2},
  {op:'cavity',id:'cavity13',body:'body14',from:'body3'}]);
 assert.equal(B.cadFaceLabel('body3/repair10/patch/0',word,doc),'Repair patch 0');
 assert.equal(B.cadFaceLabel('body12/enclosure11/z_high',word,doc),'Enclosure · z high');
 assert.equal(B.cadFaceLabel('body14/cavity13/wall/3',word,doc),'Cavity wall 3');
 assert.equal(B.cadFaceLabel('body12/enclosure11/top',word,doc),'body12/enclosure11/top');
 const ko=(en,k)=>k;
 assert.equal(B.cadFaceLabel('body12/enclosure11/side',ko,doc),'외곽 영역 · 옆면');
 assert.deepEqual(S.CAD_ENCLOSURE_FACES.box,['x_low','x_high','y_low','y_high','z_low','z_high']);
 assert.equal(T.featureText(doc,doc.commands[5]),'enclosure11 · new body12 · box around all bodies');
 assert.equal(T.featureText(doc,doc.commands[6]),'cavity13 · new body14 · void 1 of body3');
 assert.equal(T.featureText(doc,doc.commands[4]),'repair10 · repair body3 · gaps up to 0.01 mm · holes patched');
});

test('the refusals of a feature not built yet and of an enclosure around nothing, in words',async()=>{
 const K=await import(root+'workspace-cad-ko.mjs');
 const doc=base([{op:'repair',id:'repair10',body:'body3',gap_mm:0.01}]);
 const words=K.cadRefusal({code:'CAD_WORKER',path:'/commands/4',params:{reason:'not_implemented',op:'repair'}},doc);
 assert.match(words.en,/does not build repair features yet/);assert.match(words.ko,/아직 repair 형상을/);
 const empty=K.cadRefusal({code:'CAD_ENCLOSURE',path:'/commands/4',params:{reason:'empty'}},doc);
 assert.match(empty.en,/has no body to be built around/);assert.match(empty.ko,/둘러쌀 바디가 없습니다/);
});
