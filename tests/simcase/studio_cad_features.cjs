// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The document side of the CAD feature tree (cad_document_v5.md section 9) and the unit change of
// every version 5 length (section 3): workspace-cad-features.mjs and changeCadUnit. The fixtures are
// those of the stage 3 corpus (cad_parametric_cases.json). These are pure document operations; the
// replay, change record and history are composed by the caller and tested with them.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const CORPUS=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_parametric_cases.json'),'utf8'));
let F,S,D;
test.before(async()=>{
 F=await import(root+'workspace-cad-features.mjs');S=await import(root+'workspace-cad-schema.mjs');
 D=await import(root+'workspace-cad-document.mjs');
});
const fixture=name=>S.readCadDocument(structuredClone(CORPUS.fixtures[name]));
/** The error of `run`, as {code, path, params}. */
function refusal(run){
 try{run();}catch(e){assert.ok(e instanceof S.CadDocumentError,e.message);return {code:e.code,path:e.path,params:e.params};}
 assert.fail('not refused');
}
/** Run `operation` on a frozen copy check that its input is left as it was. */
function pure(doc,operation){
 const text=JSON.stringify(doc);
 try{return operation(doc);}finally{assert.equal(JSON.stringify(doc),text,'the input document is not changed');}
}

test('a part built from a blank document takes the IDs of the corpus fixture',()=>{
 const plate=CORPUS.fixtures.plate.commands[0],hole=CORPUS.fixtures.plate_hole.commands[2];
 let doc=D.blankCadDocument(),made;
 made=pure(doc,d=>F.addSketch(d,{plane:'XY',points:plate.points,lines:plate.lines,constraints:plate.constraints}));
 assert.equal(made.id,'sketch1');doc=made.doc;
 made=pure(doc,d=>F.addFeature(d,{op:'extrude',sketch:'sketch1',depth:6}));
 assert.equal(made.id,'extrude2');doc=made.doc;
 assert.deepEqual(doc.commands[1],{op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:6,flip:false});
 made=pure(doc,d=>F.addSketch(d,{on_face:'body3/extrude2/sketch1/end',points:[{xy:[20.2,9.7]}],
  constraints:hole.constraints.map(({id,...r})=>({...r,point:'p6'}))}));
 assert.deepEqual([made.id,made.workplane],['sketch5','wp4']);doc=made.doc;
 assert.deepEqual(doc.workplanes,[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:0}]);
 assert.deepEqual(doc.commands[2].points,[{id:'p6',xy:[20.2,9.7]}]);
 assert.deepEqual(doc.commands[2].constraints.map(r=>r.id),['k7','k8'],'constraints without an ID take one');
 made=pure(doc,d=>F.addFeature(d,{op:'hole',sketch:'sketch5',body:'body3',diameter:8,depth:'through'}));
 assert.equal(made.id,'hole9');doc=made.doc;
 // the same commands, entity IDs aside, as the fixture, in the writer's key order
 const fixtureDoc=fixture('plate_hole');
 assert.deepEqual(doc.commands.map(c=>Object.keys(c)),fixtureDoc.commands.map(c=>Object.keys(c)));
 assert.deepEqual(doc.commands[3],{...fixtureDoc.commands[3],id:'hole9',sketch:'sketch5'});
 // an ID given by the caller is kept; one already in use is refused by the reader
 assert.equal(F.addFeature(doc,{op:'split_side',id:'cut-a',line:'bottom',children:['h1','h2']}).id,'cut-a');
 assert.equal(refusal(()=>F.addSketch(doc,{points:[{id:'p6',xy:[0,0]}]})).code,'CAD_ID_DUPLICATE');
 assert.equal(refusal(()=>F.addFeature(doc,{op:'loft'})).code,'CAD_SCHEMA');
});

test('adding a command keeps the contract checks of the reader',()=>{
 const plate=fixture('plate');
 // R8: a sketch used by two features
 assert.deepEqual(refusal(()=>F.addCommands(plate,[{op:'extrude',id:'extrude4',sketch:'sketch1',body:'body5',operation:'new',depth:3,flip:false}])),
  {code:'CAD_SKETCH_REUSED',path:'/commands/2',params:undefined});
 // a join names a body that exists; a new feature its own
 assert.equal(refusal(()=>F.addFeature(plate,{op:'hole',sketch:'sketch1',body:'body9',diameter:2,depth:'through'})).code,'CAD_SKETCH_REUSED');
 const two=F.addSketch(plate,{points:[{id:'q1',xy:[1,1]}]}).doc;
 assert.deepEqual(refusal(()=>F.addFeature(two,{op:'hole',sketch:'sketch4',body:'body9',diameter:2,depth:'through'})),
  {code:'CAD_ID_UNKNOWN',path:'/commands/3/body',params:undefined});
});

test('editing a feature changes only its parameters, each checked by the reader',()=>{
 const doc=fixture('plate_hole');
 const edited=pure(doc,d=>F.editFeature(d,'hole7',{diameter:3,depth:4}));
 assert.deepEqual(edited.commands[3],{...doc.commands[3],diameter:3,depth:4});
 assert.deepEqual({...edited,commands:null},{...doc,commands:null});
 assert.deepEqual(refusal(()=>F.editFeature(doc,'hole7',{angle:90})),{code:'CAD_SCHEMA',path:'/commands/3/angle',params:undefined});
 assert.deepEqual(refusal(()=>F.editFeature(doc,'hole7',{diameter:0})),{code:'CAD_RANGE',path:'/commands/3/diameter',params:undefined});
 assert.deepEqual(refusal(()=>F.editFeature(doc,'sketch5',{depth:1})),{code:'CAD_SCHEMA',path:'/commands/2',params:undefined});
 assert.equal(refusal(()=>F.editFeature(doc,'extrude99',{depth:1})).code,'CAD_ID_UNKNOWN');
 assert.equal(F.editFeature(doc,'extrude2',{depth:8,flip:true}).commands[1].flip,true);
 assert.equal(refusal(()=>F.editFeature(doc,'extrude2',{operation:'sideways'})).code,'CAD_SCHEMA');
 const tube=fixture('tube_sector');
 assert.equal(F.editFeature(tube,'revolve2',{angle:360}).commands[1].angle,360);
 assert.deepEqual(refusal(()=>F.editFeature(tube,'revolve2',{angle:0})),{code:'CAD_RANGE',path:'/commands/1/angle',params:undefined});
 assert.deepEqual(refusal(()=>F.editFeature(tube,'revolve2',{axis:'nowhere'})),{code:'CAD_ID_UNKNOWN',path:'/commands/1/axis',params:undefined});
});

test('moving a command keeps every reference to an earlier command (R9, F7)',()=>{
 const doc=fixture('plate_hole');
 assert.deepEqual(refusal(()=>F.moveFeature(doc,'hole7',2)),{code:'CAD_FEATURE_ORDER',path:'/commands/2',params:undefined});
 assert.deepEqual(refusal(()=>F.moveFeature(doc,'extrude2',3)),{code:'CAD_FEATURE_ORDER',path:'/commands/1',params:undefined});
 assert.equal(refusal(()=>F.moveFeature(doc,'hole7',4)).code,'CAD_RANGE');
 assert.equal(F.moveFeature(doc,'hole7',3),doc,'a move to its own place is no edit');
 // F7's moves: the second hole's sketch, then the hole, go before the first hole
 const two=fixture('two_holes'),ids=d=>d.commands.map(c=>c.id);
 const moved=pure(two,d=>F.moveFeature(F.moveFeature(d,'sketch8',2),'hole10',4));
 assert.deepEqual(ids(moved),['sketch1','extrude2','sketch8','sketch5','hole10','hole7']);
 assert.deepEqual(refusal(()=>F.moveFeature(two,'hole10',2)),{code:'CAD_FEATURE_ORDER',path:'/commands/2',params:undefined});
 // a body consumed by a boolean: a feature that names it must come before the boolean
 const union=fixture('boolean_union');
 const user=F.addSketch(union,{points:[{id:'z1',xy:[1,1]}]}).doc;
 assert.deepEqual(refusal(()=>F.addFeature(user,{op:'hole',sketch:'sketch8',body:'body6',diameter:1,depth:'through'})),
  {code:'CAD_FEATURE_ORDER',path:'/commands/6',params:{body:'body6',consumed_by:'boolean7'}});
 // the same hole placed before the boolean is valid; moving it, or the boolean, across is refused
 const valid=S.validateCadDocument({...user,next_id:10,commands:[...user.commands.slice(0,4),user.commands[5],
  {op:'hole',id:'hole9',sketch:'sketch8',body:'body6',diameter:1,depth:'through'},user.commands[4]]});
 assert.deepEqual(ids(valid),['sketch1','extrude2','sketch4','extrude5','sketch8','hole9','boolean7']);
 const consumed={code:'CAD_FEATURE_ORDER',path:'/commands/6',params:{body:'body6',consumed_by:'boolean7'}};
 assert.deepEqual(refusal(()=>F.moveFeature(valid,'hole9',6)),consumed);
 assert.deepEqual(refusal(()=>F.moveFeature(valid,'boolean7',4)),consumed);
});

test('deleting a feature removes its sketch and names its direct referrers (R10, R10b)',async()=>{
 assert.deepEqual(refusal(()=>F.deleteFeature(fixture('stacked'),'extrude2')),
  {code:'CAD_FEATURE_IN_USE',path:'/commands/1',params:{dependents:['wp4']}});
 const doc=fixture('plate_hole');
 assert.deepEqual(refusal(()=>F.deleteFeature(doc,'extrude2')),
  {code:'CAD_FEATURE_IN_USE',path:'/commands/1',params:{dependents:['wp4','hole7']}});
 assert.deepEqual(F.featureDependents(doc,'sketch5'),['hole7'],'a sketch is used by its feature');
 const noHole=pure(doc,d=>F.deleteFeature(d,'hole7'));
 assert.deepEqual(noHole.commands.map(c=>c.id),['sketch1','extrude2']);
 assert.deepEqual(noHole.workplanes,doc.workplanes,'a workplane is kept: deleting it is its own action');
 assert.equal(noHole.next_id,doc.next_id,'deleted IDs are never reused');
 assert.deepEqual(F.featureDependents(noHole,'extrude2'),['wp4']);
 // from the end of the chain: hole, then the face plane, then the extrusion
 const bare=F.deleteFeature({...noHole,workplanes:[]},'extrude2');
 assert.deepEqual(bare.commands,[]);
 // a split side and a boolean tool are referrers too
 const split=F.addFeature(fixture('plate'),{op:'split_side',line:'bottom',children:['part4','part5']}).doc;
 assert.deepEqual(split.commands.at(-1),{op:'split_side',id:'split4',line:'bottom',children:['part4','part5']});
 assert.deepEqual(F.featureDependents(split,'extrude2'),['split4']);
 // without children, a split names them as the version 4 split does: split4, part5, part6
 const T=await import(root+'workspace-cad-topology.mjs'),plate=fixture('plate');
 const mine=F.addFeature(plate,{op:'split_side',line:'bottom'}).doc;
 assert.deepEqual(mine,T.partitionSide(plate,'body3/extrude2/sketch1/side/bottom'));
 const union=fixture('boolean_union'),boolean=union.commands.find(c=>c.op==='boolean');
 const maker=union.commands.find(c=>c.op==='extrude'&&c.body===boolean.tools[0]);
 assert.deepEqual(F.featureDependents(union,maker.id),[boolean.id]);
 assert.deepEqual(F.featureDependents(union,boolean.id),[]);
 assert.ok(F.deleteFeature(union,boolean.id).commands.every(c=>c.op!=='boolean'));
});

const UNITS=['mm','cm','m','in'];
const rel=(a,b)=>Math.abs(a-b)/Math.max(Math.abs(b),1e-300);
/** Every stored length of a version 5 document with its path, and every angle. */
function measures(doc){
 const lengths=[],angles=[];
 doc.workplanes.forEach((w,i)=>{
  w.origin?.forEach((v,k)=>lengths.push([`/workplanes/${i}/origin/${k}`,v]));
  if(w.offset!==undefined)lengths.push([`/workplanes/${i}/offset`,w.offset]);
 });
 doc.commands.forEach((c,i)=>{
  const p='/commands/'+i;
  if(c.op==='sketch'){
   c.points.forEach((q,j)=>q.xy.forEach((v,k)=>lengths.push([`${p}/points/${j}/xy/${k}`,v])));
   c.circles.forEach((o,j)=>lengths.push([`${p}/circles/${j}/r`,o.r]));
   c.constraints.forEach((r,j)=>{
    if(['length','coordinate','distance','radius','diameter'].includes(r.kind))lengths.push([`${p}/constraints/${j}/value`,r.value]);
    if(r.kind==='angle')angles.push([`${p}/constraints/${j}/value`,r.value]);
   });
  }else if(c.op==='extrude')lengths.push([p+'/depth',c.depth]);
  else if(c.op==='hole'){lengths.push([p+'/diameter',c.diameter]);if(c.depth!=='through')lengths.push([p+'/depth',c.depth]);}
  else if(c.op==='revolve')angles.push([p+'/angle',c.angle]);
 });
 return {lengths,angles};
}

test('a unit change scales every version 5 length exactly and leaves angles alone',()=>{
 const names=Object.keys(CORPUS.fixtures).filter(n=>CORPUS.fixtures[n].version===5&&CORPUS.fixtures[n].commands.length);
 let lengthsSeen=new Set(),anglesSeen=0;
 for(const name of names){
  const base=fixture(name);
  base.workplanes.push({id:'wp999',origin:[1.5,-2,3e3],x_axis:[1,0,0],normal:[0,0,1]});
  const before=measures(base);
  for(const to of UNITS){
   const doc=pure(base,d=>D.changeCadUnit(d,to));S.validateCadDocument(doc);
   const k=S.CAD_UNITS[base.unit]/S.CAD_UNITS[to],after=measures(doc);
   assert.equal(after.lengths.length,before.lengths.length);
   before.lengths.forEach(([path,v],i)=>{
    assert.equal(after.lengths[i][0],path);
    assert.ok(v===0?after.lengths[i][1]===0:rel(after.lengths[i][1],v*k)<=2*Number.EPSILON,`${name} ${to} ${path}`);
    lengthsSeen.add(path.replace(/\/\d+/g,'/#'));
   });
   assert.deepEqual(after.angles,before.angles,`${name} ${to}: angles are unchanged`);
   anglesSeen+=before.angles.length;
   // only the unit and the lengths change
   const strip=d=>JSON.stringify(d,(key,value)=>typeof value==='number'&&!Number.isInteger(value)?null:value);
   const scrub=d=>{const c=structuredClone(d);for(const [p] of measures(c).lengths){const keys=p.split('/').slice(1);let o=c;
    for(const key of keys.slice(0,-1))o=o[key];o[keys.at(-1)]=null;}c.unit=null;return strip(c);};
   assert.equal(scrub(doc),scrub(base),`${name} ${to}`);
   for(const back of UNITS){
    const there=D.changeCadUnit(D.changeCadUnit(doc,back),to);
    measures(there).lengths.forEach(([path,w],i)=>{const v=after.lengths[i][1];assert.ok(v===w||rel(w,v)<=1e-12,`${name} ${to}->${back}->${to} ${path}`);});
   }
  }
 }
 // the corpus exercises each kind of length and angle
 for(const kind of ['/workplanes/#/offset','/commands/#/circles/#/r','/commands/#/diameter','/commands/#/depth','/commands/#/constraints/#/value'])
  assert.ok(lengthsSeen.has(kind),kind);
 assert.ok(anglesSeen>0);
 // V5's values: 5 mm is 25/127 in, the revolve angle stays 90 and a zero offset stays zero
 const inch=D.changeCadUnit(fixture('sector_on_cap'),'in');
 assert.equal(inch.commands[0].constraints[6].value,25/127);assert.equal(inch.commands[1].angle,90);assert.equal(inch.workplanes[0].offset,0);
});

test('a fixture rebuilt from a blank document one action at a time is the fixture (build_from_blank)',()=>{
 const STEPS=require('./cad_parametric_steps.cjs');
 const names=Object.keys(CORPUS.fixtures).filter(n=>CORPUS.fixtures[n].version===5&&CORPUS.fixtures[n].commands.length&&!CORPUS.fixtures[n].conditions.length);
 for(const name of names){
  const target=fixture(name),built=pure(target,d=>F.rebuildFromBlank(d));
  assert.equal(JSON.stringify(built),JSON.stringify(target),name);
  STEPS.nextIdIsFresh(built,name);
 }
 assert.equal(names.length,40);
});

test('an ID given to an add operation is never allocated again (version 4 section 2)',()=>{
 const plate=fixture('plate');
 assert.equal(plate.next_id,4);
 // an explicit workplane wp4, then one from next_id: wp5, not wp4
 const one=pure(plate,d=>F.addWorkplane(d,{id:'wp4',origin:[0,0,1],x_axis:[1,0,0],normal:[0,0,1]}));
 assert.equal(one.doc.next_id,5);
 const two=F.addWorkplane(one.doc,{origin:[0,0,2],x_axis:[1,0,0],normal:[0,0,1]});
 assert.equal(two.id,'wp5');
 // the same for sketch entities, features, bodies, split children and appended commands
 const sketch=F.addSketch(plate,{id:'sketch9',points:[{id:'p12',xy:[1,1]}]});
 assert.equal(sketch.doc.next_id,13);
 assert.equal(F.addSketch(sketch.doc,{points:[{xy:[2,2]}]}).id,'sketch13');
 const feature=F.addFeature(F.addSketch(plate,{points:[{id:'q',xy:[1,1]}]}).doc,{op:'hole',id:'hole20',sketch:'sketch4',body:'body3',diameter:1,depth:'through'});
 assert.equal(feature.doc.next_id,21);
 const split=F.addFeature(plate,{op:'split_side',line:'bottom',children:['part30','part31']});
 assert.deepEqual([split.id,split.doc.next_id],['split4',32]);
 const appended=F.addCommands(plate,[{op:'sketch',id:'sketch40',plane:'XY',points:[{id:'p41',xy:[0,0]}],lines:[],arcs:[],circles:[],constraints:[]}]);
 assert.equal(appended.next_id,42);
 const edited=F.editSketch(plate,'sketch1',{add_points:[{id:'p50',xy:[3,3]}]});
 assert.equal(edited.next_id,51);
 // an ID without an integer suffix, or a smaller one, leaves next_id
 assert.equal(F.addSketch(plate,{points:[{id:'corner',xy:[0,0]},{id:'p2',xy:[1,0]}]}).doc.next_id,5);
});

test('one Apply edits dimensions of every kind in place, checked by the reader',()=>{
 const slot=fixture('slot');
 const edited=pure(slot,d=>D.editDimensions(d,{'sketch1/centres':30,'sketch1/radius':4}));
 const value=(doc,id)=>doc.commands[0].constraints.find(r=>r.id===id).value;
 assert.deepEqual([value(edited,'centres'),value(edited,'radius')],[30,4]);
 assert.deepEqual({...edited,commands:null},{...slot,commands:null});
 const tube=fixture('tube_sector');
 assert.equal(D.editDimensions(tube,new Map([['sketch1/x0',-3]])).commands[0].constraints[0].value,-3,'a coordinate may be negative');
 assert.deepEqual(refusal(()=>D.editDimensions(slot,{'sketch1/radius':0})),{code:'CAD_RANGE',path:'/commands/0/constraints/'+slot.commands[0].constraints.findIndex(r=>r.id==='radius')+'/value',params:undefined});
 assert.equal(refusal(()=>D.editDimensions(slot,{'sketch1/nothing':1})).code,'CAD_ID_UNKNOWN');
 assert.equal(refusal(()=>D.editDimensions(slot,{'sketch9/radius':1})).code,'CAD_ID_UNKNOWN');
 const horizontal=slot.commands[0].constraints.findIndex(r=>r.kind==='horizontal'||r.kind==='tangent');
 assert.equal(refusal(()=>D.editDimensions(slot,{['sketch1/'+slot.commands[0].constraints[horizontal].id]:1})).path,`/commands/0/constraints/${horizontal}`);
});

test('a sketch edit with an unknown key or a wrong type is refused, never dropped',()=>{
 const doc=fixture('hole_pair');
 assert.deepEqual(refusal(()=>F.editSketch(doc,'sketch5',{remove_points:['p8']})),{code:'CAD_SCHEMA',path:'/commands/2',params:{key:'remove_points'}});
 assert.deepEqual(refusal(()=>F.editSketch(doc,'sketch5',{add_points:1})),{code:'CAD_SCHEMA',path:'/commands/2',params:{key:'add_points'}});
 assert.deepEqual(refusal(()=>F.editSketch(doc,'sketch5',{plane:4})),{code:'CAD_SCHEMA',path:'/commands/2',params:{key:'plane'}});
 // M7's corpus step: remove_points is translated to `remove`, and p8 and its constraints go
 const STEPS=require('./cad_parametric_steps.cjs');
 const before=doc.commands[2],next=STEPS.documentStep({D,F,K:S},CORPUS,{},doc,{op:'edit_sketch',sketch:'sketch5',remove_points:['p8']});
 const after=next.commands[2];
 assert.ok(before.points.some(p=>p.id==='p8')&&!after.points.some(p=>p.id==='p8'));
 assert.ok(!after.constraints.some(r=>r.point==='p8'));
 assert.ok(before.constraints.some(r=>r.point==='p8'),'the fixture constrains p8, so its constraints are removed with it');
 // an unknown key in the step stops at the step's key set, before editSketch
 assert.throws(()=>STEPS.documentStep({D,F,K:S},CORPUS,{},doc,{op:'edit_sketch',sketch:'sketch5',remove_points:['p6'],recolour:true}),
  /edit_sketch has no key "recolour"/);
});

test('every document step refuses a key it does not take',()=>{
 const STEPS=require('./cad_parametric_steps.cjs');
 assert.deepEqual([...STEPS.DOCUMENT_STEPS].sort(),Object.keys(STEPS.STEP_KEYS).sort(),'each step has its key set');
 const doc=fixture('plate');
 // a misspelled key is an error, not a step that does nothing
 for(const step of [{op:'edit_feature',feature:'extrude2',sets:{depth:9}},{op:'unit_change',units:'in'},{op:'delete_feature',feature:'extrude2',force:true},
  {op:'build_from_blank',fixture:'plate'},{op:'edit_dimensions',value:{'sketch1/width':9}}])
  assert.throws(()=>STEPS.documentStep({D,F,K:S},CORPUS,{start:'plate'},doc,step),new RegExp(`${step.op} has no key`),step.op);
 // every key the corpus writes is accepted
 for(const c of CORPUS.cases)for(const step of c.steps??[])if(STEPS.DOCUMENT_STEPS.has(step.op))
  for(const key of Object.keys(step))assert.ok(key==='op'||key==='note'||STEPS.STEP_KEYS[step.op].includes(key),`${c.id} ${step.op}.${key}`);
});

test('a step names the command an earlier step added as {added_by_step: i}',async()=>{
 const STEPS=require('./cad_parametric_steps.cjs'),H=await import(root+'workspace-model3d.mjs');
 const steps=[{op:'add_sketch',like:'plate/sketch1'},{op:'add_feature',like:'plate/extrude2'},
  {op:'edit_feature',feature:{added_by_step:1},set:{depth:7}},{op:'delete_feature',feature:{added_by_step:1}}];
 let doc=D.blankCadDocument();const history=new H.Model3dHistory(doc),seen=[];
 for(const [index,step] of steps.entries()){
  doc=STEPS.documentStep({D,F,K:S},CORPUS,{history,index},doc,step);history.record(doc);seen.push(doc.commands.map(c=>c.id).join(','));
 }
 // step 1's feature took extrude2 from next_id; step 2 edits it and step 3 deletes it with its sketch
 assert.deepEqual(seen,['sketch1','sketch1,extrude2','sketch1,extrude2','']);
 // a step that added nothing, a reference with extra keys and a run without a history are refused
 assert.throws(()=>STEPS.documentStep({D,F,K:S},CORPUS,{history,index:4},doc,{op:'delete_feature',feature:{added_by_step:3}}),/added no sketch or feature/);
 assert.throws(()=>STEPS.documentStep({D,F,K:S},CORPUS,{history,index:4},doc,{op:'delete_feature',feature:{added_by_step:1,extra:1}}));
 assert.throws(()=>STEPS.documentStep({D,F,K:S},CORPUS,{},doc,{op:'delete_feature',feature:{added_by_step:1}}),/needs the case history/);
 // each case run keeps its own record
 assert.throws(()=>STEPS.documentStep({D,F,K:S},CORPUS,{history:new H.Model3dHistory(doc),index:0},doc,{op:'delete_feature',feature:{added_by_step:1}}),/added no sketch or feature/);
});

test('editing a sketch adds, removes and moves in one operation',()=>{
 const doc=fixture('plate');
 const more=pure(doc,d=>F.editSketch(d,'sketch1',{add_points:[{xy:[5,5]}],add_constraints:[{kind:'fixed',point:'p4'}]}));
 assert.deepEqual(more.commands[0].points.at(-1),{id:'p4',xy:[5,5]});
 assert.deepEqual(more.commands[0].constraints.at(-1),{id:'k5',kind:'fixed',point:'p4'});
 const less=F.editSketch(more,'sketch1',{remove:['p4']});
 assert.deepEqual({...less,next_id:null},{...doc,next_id:null},'removing a point removes the constraints that name it');
 assert.equal(F.editSketch(doc,'sketch1',{plane:'YZ'}).commands[0].plane,'YZ');
 assert.equal(refusal(()=>F.editSketch(doc,'sketch1',{plane:'wp9'})).code,'CAD_ID_UNKNOWN');
 assert.equal(refusal(()=>F.editSketch(doc,'extrude2',{plane:'YZ'})).code,'CAD_SCHEMA');
 // an explicit workplane takes its ID from next_id
 const planes=F.addWorkplane(doc,{origin:[0,0,1],x_axis:[1,0,0],normal:[0,0,1]});
 assert.equal(planes.id,'wp4');assert.equal(F.editSketch(planes.doc,'sketch1',{plane:'wp4'}).commands[0].plane,'wp4');
});

test('the document steps of every registered case tagged A run on the document functions',async()=>{
 // A dry run of the corpus: the steps that change or check the document only, in order, with
 // every other step left out (they need the worker, change records or Studio). It shows that
 // what track A owns is in place for each case; it does not wire any case.
 const STEPS=require('./cad_parametric_steps.cjs');
 const M=await import(root+'workspace-model3d-session.mjs'),K=S,H=await import(root+'workspace-model3d.mjs');
 const value=t=>typeof t==='number'?t:Function(`return ${String(t).replace(/pi\^2/g,'Math.PI**2').replace(/pi/g,'Math.PI')}`)();
 let cases=0,steps=0;const stops=[];
 for(const c of CORPUS.cases){
  if(c.status!=='registered'||!c.blocked_on.includes('A'))continue;
  let doc=c.start?fixture(c.start):null,ran=0;
  const history=new H.Model3dHistory(doc??{});
  for(const step of c.steps??[]){
   if(!STEPS.DOCUMENT_STEPS.has(step.op))continue;
   try{doc=STEPS.documentStep({D,F,K,M},CORPUS,{start:c.start,value,history,index:c.steps.indexOf(step)},doc,step);ran++;}
   catch(e){stops.push(`${c.id} ${step.op}: ${e.message}`);break;}
   S.validateCadDocument(doc);
   if(step.op!=='undo_redo_last')history.record(doc);
  }
  if(ran)cases++;steps+=ran;
 }
 assert.deepEqual(stops,['U1 edit_sketch: edit_sketch add_points by count is driven by Studio (track D)']);
 assert.deepEqual([cases,steps],[1,6],'cases and document steps run');   // F6 and V5 are wired (track D)
});
