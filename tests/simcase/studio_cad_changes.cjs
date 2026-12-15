// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Change records and worker face sources (CAD document contract v4 sections 5 and 6, v5 section 7).
// The first group needs no worker. The second runs the real SolidCore worker and is
// skipped when OPENPHYSICS_CAD_WORKER is unset; a skip is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
const P='body1/extrude1/sketch1/';
const load=async()=>({...await import(root+'workspace-cad-changes.mjs'),...await import(root+'workspace-cad-document.mjs'),
 ...await import(root+'workspace-cad-selection.mjs')});

// Hand-written edits use IDs below next_id = 100, which no document here has reached.
const reserve=doc=>({...structuredClone(doc),next_id:Math.max(doc.next_id??1,100)});
const withSplit=(doc,line,children)=>{
 const next=reserve(doc);
 next.commands.push({op:'split_side',id:'split'+(90+next.commands.length),line,children});
 return next;
};
/** The document with these conditions: [kelvin, faces, unresolved?] each, IDs bc95, bc96, ... */
const withConditions=(doc,list)=>({...reserve(doc),conditions:list.map(([kelvin,faces,unresolved=[]],i)=>
 ({id:'bc'+(95+i),kind:'fixed_temperature',kelvin,faces,unresolved}))});
const summary=doc=>doc.conditions.map(c=>({kelvin:c.kelvin,faces:c.faces,unresolved:c.unresolved}));
/** Insert point p5 into `bottom` at x: bottom becomes a→p5 (length x), l6 runs p5→b. */
function insertVertex(doc,x){
 const next=reserve(doc),sk=next.commands[0],width=sk.constraints.find(r=>r.id==='width');
 sk.points.splice(1,0,{id:'p5',xy:[x,0]});sk.lines[0].end='p5';sk.lines.push({id:'l6',start:'p5',end:'b'});
 sk.constraints.push({id:'k7',kind:'horizontal',line:'l6'},{id:'k8',kind:'length',line:'l6',value:width.value-x});
 width.value=x;
 return next;
}
/** Remove corner c: right and top become one line `l5` from b to d (a right triangle). */
function removeVertex(doc){
 const next=reserve(doc),sk=next.commands[0];
 sk.points=sk.points.filter(p=>p.id!=='c');
 sk.lines=sk.lines.filter(l=>l.id!=='right'&&l.id!=='top');sk.lines.splice(1,0,{id:'l5',start:'b',end:'d'});
 sk.constraints=sk.constraints.filter(r=>!['align-right','align-top','height'].includes(r.id));
 sk.constraints.push({id:'k6',kind:'length',line:'left',value:10});
 return next;
}
/** Reverse the authored winding of one line by swapping its ends. */
function reverseLine(doc,id){
 const next=structuredClone(doc),line=next.commands[0].lines.find(l=>l.id===id);
 [line.start,line.end]=[line.end,line.start];
 return next;
}

test('a split, a merge and a reversed split line give complete records by ID',async()=>{
 const {changeRecord,rectangleDocument}=await load();
 const base=rectangleDocument(),split=withSplit(base,'bottom',['part1','part2']);
 assert.deepEqual(changeRecord(base,split),[{from:[P+'side/bottom'],to:[P+'side/part1',P+'side/part2']}]);
 assert.deepEqual(changeRecord(split,base),[{from:[P+'side/part1',P+'side/part2'],to:[P+'side/bottom']}]);
 // Reversing the line makes part1 touch b; each half keeps its physical face (A13).
 const reversed=reverseLine(split,'bottom');
 assert.deepEqual(changeRecord(split,reversed),[{from:[P+'side/part1'],to:[P+'side/part2']},
  {from:[P+'side/part2'],to:[P+'side/part1']}]);
 const swapped=structuredClone(reversed);swapped.commands.at(-1).children=['part2','part1'];
 assert.deepEqual(changeRecord(split,swapped),[]);
});

test('inserting a vertex splits a side and removing one merges two sides',async()=>{
 const {changeRecord,rectangleDocument}=await load();
 const base=rectangleDocument(),inserted=insertVertex(base,8);
 assert.deepEqual(changeRecord(base,inserted),[{from:[P+'side/bottom'],to:[P+'side/bottom',P+'side/l6']}]);
 assert.deepEqual(changeRecord(inserted,base),[{from:[P+'side/bottom',P+'side/l6'],to:[P+'side/bottom']}]);
 assert.deepEqual(changeRecord(base,removeVertex(base)),[{from:[P+'side/right',P+'side/top'],to:[P+'side/l5']}]);
 // A split side inside an edited arc contributes both halves as parents.
 const split=withSplit(base,'right',['part1','part2']);
 assert.deepEqual(changeRecord(split,removeVertex(base)),
  [{from:[P+'side/part1',P+'side/part2',P+'side/top'],to:[P+'side/l5']}]);
});

test('edits that keep the topology give no record; deleting the extrusion deletes every face',async()=>{
 const {changeRecord,rectangleDocument,editCad}=await load();
 const base=rectangleDocument(),rotated=structuredClone(base);
 rotated.commands[0].lines.push(rotated.commands[0].lines.shift());
 assert.deepEqual(changeRecord(base,rotated),[]);
 assert.deepEqual(changeRecord(base,editCad(base,[['width',25]],8)),[]);
 const removed={...base,commands:base.commands.slice(0,1)};
 assert.deepEqual(changeRecord(base,removed).map(i=>i.from[0]).sort(),
  ['end','side/bottom','side/left','side/right','side/top','start'].map(x=>P+x));
 assert.ok(changeRecord(base,removed).every(i=>i.from.length===1&&i.to.length===0));
 assert.deepEqual(changeRecord({...base,commands:[]},base),[]);
});

test('the section 6 transfer applied to these records never moves a condition silently',async()=>{
 const {changeRecord,rectangleDocument,applyChangeRecord}=await load();
 const base=rectangleDocument();
 const held=withConditions(withSplit(base,'bottom',['part1','part2']),[[300,[P+'side/part1']]]);
 // Reversed line: the condition follows the physical half, now named part2.
 const reversed=reverseLine(held,'bottom');
 assert.deepEqual(summary(applyChangeRecord(held,reversed,changeRecord(held,reversed))),
  [{kelvin:300,faces:[P+'side/part2'],unresolved:[]}]);
 // Vertex insertion: a whole-side condition asks.
 const whole=withConditions(base,[[300,[P+'side/bottom']]]);
 const inserted=insertVertex(whole,8);
 assert.deepEqual(summary(applyChangeRecord(whole,inserted,changeRecord(whole,inserted))),
  [{kelvin:300,faces:[],unresolved:[{face:P+'side/bottom',reason:'split',candidates:[P+'side/bottom',P+'side/l6']}]}]);
 // Vertex removal: a condition on one of the merged sides asks; one on both merged sides moves.
 const right=withConditions(base,[[310,[P+'side/right']]]);
 const merged=removeVertex(right);
 assert.deepEqual(summary(applyChangeRecord(right,merged,changeRecord(right,merged))),
  [{kelvin:310,faces:[],unresolved:[{face:P+'side/right',reason:'merge',candidates:[P+'side/l5']}]}]);
 const both=withConditions(base,[[310,[P+'side/right',P+'side/top']]]);
 assert.deepEqual(summary(applyChangeRecord(both,removeVertex(both),changeRecord(both,removeVertex(both)))),
  [{kelvin:310,faces:[P+'side/l5'],unresolved:[]}]);
});

// ---- Real SolidCore worker -------------------------------------------------------------

const worker=process.env.OPENPHYSICS_CAD_WORKER;
function replay(doc,args=[]){
 const {spawnSync}=require('node:child_process');
 const result=spawnSync(worker,args,{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
 assert.equal(result.status,0,result.stderr);
 return JSON.parse(result.stdout);
}
const near=(a,b)=>a.every((x,i)=>Math.abs(x-b[i])<=1e-9);
/** The face carrying `reference`, checked to be at the expected centroid and area. */
function face(reply,reference,centroid,area){
 const found=reply.bodies[0].face_table.filter(f=>f.reference===reference);
 assert.equal(found.length,1,reference);
 assert.ok(near(found[0].centroid_mm,centroid),`${reference} at ${found[0].centroid_mm}`);
 if(area!==undefined)assert.ok(Math.abs(found[0].area_mm2-area)<=1e-9*area,`${reference} area ${found[0].area_mm2}`);
 return found[0];
}

test('protocol 3 derives each reference from the one source its face alone carries',{skip:!worker},async()=>{
 const {rectangleDocument}=await load();
 const reply=replay(rectangleDocument());
 assert.equal(reply.ok,true);assert.equal(reply.protocol,10);
 assert.deepEqual(reply.unresolved_sources,[]);
 assert.deepEqual(Object.fromEntries(reply.bodies[0].face_table.map(f=>[f.reference,f.sources])),{
  [P+'start']:['extrude1/cap/start'],[P+'end']:['extrude1/cap/end'],
  [P+'side/bottom']:['sketch1/line/bottom'],[P+'side/right']:['sketch1/line/right'],
  [P+'side/top']:['sketch1/line/top'],[P+'side/left']:['sketch1/line/left']});
 face(reply,P+'side/bottom',[10,0,2.5],100);face(reply,P+'side/right',[20,5,2.5],50);
 face(reply,P+'start',[10,5,0],200);face(reply,P+'end',[10,5,5],200);
 const split=replay(withSplit(rectangleDocument(),'bottom',['part1','part2']));
 assert.deepEqual(face(split,P+'side/part1',[5,0,2.5],50).sources,['sketch1/line/bottom/part1']);
 assert.deepEqual(face(split,P+'side/part2',[15,0,2.5],50).sources,['sketch1/line/bottom/part2']);
});

test('dimension edits that renumber kernel faces keep every reference on its face',{skip:!worker},async()=>{
 const {rectangleDocument,editCad,changeRecord}=await load();
 // A3: rotating the line order and making the plate taller than wide.
 const base=rectangleDocument(),rotated=structuredClone(base);
 rotated.commands[0].lines.push(rotated.commands[0].lines.shift());
 const narrow=editCad(rotated,[['width',5]],5);
 const before=replay(base),after=replay(narrow);
 const index=(reply,r)=>reply.bodies[0].face_table.find(f=>f.reference===r).index;
 const sides=['bottom','right','top','left'].map(l=>P+'side/'+l);
 const renumbered=sides.filter(r=>index(before,r)!==index(after,r));
 assert.ok(renumbered.length>0,'the kernel kept every face index; this case no longer tests renumbering');
 face(after,P+'side/bottom',[2.5,0,2.5],25);face(after,P+'side/right',[5,5,2.5],50);
 face(after,P+'side/top',[2.5,10,2.5],25);face(after,P+'side/left',[0,5,2.5],50);
 assert.deepEqual(changeRecord(base,narrow,{beforeTable:before.bodies[0].face_table,afterTable:after.bodies[0].face_table}),[]);
 console.log(`# renumbered kernel faces: ${renumbered.map(r=>`${r.split('/').at(-1)} ${index(before,r)}→${index(after,r)}`).join(', ')}`);
});

test('real-kernel split, merge, vertex insertion and removal agree with the document record',{skip:!worker},async()=>{
 const {rectangleDocument,changeRecord}=await load();
 const base=rectangleDocument(),cases=[
  ['split',base,withSplit(base,'bottom',['part1','part2'])],
  ['merge',withSplit(base,'bottom',['part1','part2']),base],
  ['insert',base,insertVertex(base,8)],
  ['remove',base,removeVertex(base)],
  ['reverse',withSplit(base,'bottom',['part1','part2']),reverseLine(withSplit(base,'bottom',['part1','part2']),'bottom')]];
 for(const [name,a,b] of cases){
  const ra=replay(a),rb=replay(b);
  assert.equal(ra.ok&&rb.ok,true,name);
  assert.deepEqual(rb.unresolved_sources,[],name);
  const byIds=changeRecord(a,b),withTables=changeRecord(a,b,{beforeTable:ra.bodies[0].face_table,afterTable:rb.bodies[0].face_table});
  assert.deepEqual(withTables,byIds,name);
  // Every parent and child of the record is a real face of its replay.
  for(const {from,to} of byIds){
   for(const r of from)assert.ok(ra.bodies[0].face_table.some(f=>f.reference===r),`${name}: ${r}`);
   for(const r of to)assert.ok(rb.bodies[0].face_table.some(f=>f.reference===r),`${name}: ${r}`);
  }
 }
 const inserted=replay(insertVertex(base,8));
 assert.equal(inserted.bodies[0].measure.faces,7);assert.equal(inserted.bodies[0].measure.volume,1000);
 face(inserted,P+'side/bottom',[4,0,2.5],40);face(inserted,P+'side/l6',[14,0,2.5],60);
 const removed=replay(removeVertex(base));
 assert.equal(removed.bodies[0].measure.faces,5);assert.ok(Math.abs(removed.bodies[0].measure.volume-500)<=1e-9*500);
 face(removed,P+'side/l5',[10,5,2.5],Math.hypot(20,10)*5);
 // Reversed winding: the child named by the record sits where the old child was.
 const split=withSplit(base,'bottom',['part1','part2']),rev=reverseLine(split,'bottom');
 const [r1,r2]=[replay(split),replay(rev)];
 for(const {from:[old],to:[now]} of changeRecord(split,rev)){
  const c=r1.bodies[0].face_table.find(f=>f.reference===old).centroid_mm;
  face(r2,now,c,50);
 }
 face(r2,P+'side/part1',[15,0,2.5],50);
});

test('kernel and reference errors carry stable codes',{skip:!worker},async()=>{
 const {rectangleDocument}=await load();
 const base=rectangleDocument();
 const open=structuredClone(base);open.commands[0].lines[3].end='c';
 assert.equal(replay(open).code,'CAD_SKETCH_OPEN');
 const over=structuredClone(base);over.commands[0].constraints.push({id:'k9',kind:'length',line:'top',value:25});
 assert.equal(replay(over).code,'CAD_SKETCH_CONSTRAINTS');
 const free=structuredClone(base);free.commands[0].constraints=free.commands[0].constraints.filter(r=>r.id!=='height');
 assert.equal(replay(free).code,'CAD_SKETCH_CONSTRAINTS');
 // A bow tie: the outline crosses itself, so it is not one simple closed profile.
 const bow=structuredClone(base),sk=bow.commands[0];
 sk.lines=[{id:'bottom',start:'a',end:'b'},{id:'right',start:'b',end:'d'},{id:'top',start:'d',end:'c'},{id:'left',start:'c',end:'a'}];
 sk.constraints=[{id:'origin',kind:'origin',point:'a'},{id:'align-bottom',kind:'horizontal',line:'bottom'},
  {id:'align-top',kind:'horizontal',line:'top'},{id:'width',kind:'length',line:'bottom',value:20},
  {id:'k1',kind:'length',line:'top',value:20},{id:'k2',kind:'length',line:'left',value:Math.hypot(20,10)},
  {id:'k3',kind:'fixed',point:'d'}];
 sk.points[3].xy=[0,10];
 const bowReply=replay(bow);
 assert.equal(bowReply.ok,false);
 assert.ok(['CAD_SKETCH_PROFILE','CAD_SKETCH_CONSTRAINTS'].includes(bowReply.code),bowReply.code);
 const unknown=withConditions(base,[[300,[P+'side/missing']]]);
 assert.deepEqual([replay(unknown).code,replay(unknown).refused],
  ['CAD_REF_UNRESOLVED','CAD boundary reference does not resolve to one face']);
 const pending=withConditions(withSplit(base,'bottom',['part1','part2']),
  [[300,[],[{face:P+'side/bottom',reason:'split',candidates:[P+'side/part1',P+'side/part2']}]]]);
 assert.deepEqual(replay(pending,['--plc']).code,'CAD_UNRESOLVED');
 const mesh=replay(base,['--plc']);
 assert.equal(mesh.protocol,10);assert.deepEqual(mesh.unresolved_sources,[]);
 assert.deepEqual(mesh.plc.tags,mesh.bodies[0].face_table.map(f=>f.reference));
});

// ---- Version 5 features and protocol 4 face tables (contract version 5, sections 7 and 9) ----

/** A version 5 rectangle sketch `id` at (x, y) of size w × h, its lines prefixed by `p`. */
function rect5(id,p,[x,y],[w,h]){
 const pt=(n,xy)=>({id:p+n,xy});
 return {op:'sketch',id,plane:'XY',points:[pt('a',[x,y]),pt('b',[x+w,y]),pt('c',[x+w,y+h]),pt('d',[x,y+h])],
  lines:[['bottom','a','b'],['right','b','c'],['top','c','d'],['left','d','a']].map(([n,s,e])=>({id:p+n,start:p+s,end:p+e})),
  arcs:[],circles:[],constraints:[]};
}
const doc5=commands=>({format:'openphysics-cad',version:5,name:'Part',unit:'mm',next_id:100,workplanes:[],commands,conditions:[]});
const plate5=[rect5('sketch1','',[0,0],[20,10]),{op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:5,flip:false}];
const Q='body3/extrude2/sketch1/';
/** A protocol 4 face table entry. */
const entry=(index,reference,sources)=>({index,reference,sources});

test('v5: deleting a feature or changing its operation leaves its faces without a successor',async()=>{
 const {changeRecord}=await load();
 const boss=[...plate5,rect5('sketch4','e-',[20,0],[10,10]),
  {op:'extrude',id:'extrude5',sketch:'sketch4',body:'body3',operation:'join',depth:5,flip:false}];
 const cut=structuredClone(boss);cut[3].operation='cut';
 const R='body3/extrude5/sketch4/';
 const ended=['end','side/e-bottom','side/e-left','side/e-right','side/e-top','start'].map(x=>({from:[R+x],to:[]}));
 assert.deepEqual(changeRecord(doc5(boss),doc5(cut)),ended);
 assert.deepEqual(changeRecord(doc5(boss),doc5(plate5)),ended);
 // A plate face is untouched by either edit.
 assert.ok(!changeRecord(doc5(boss),doc5(cut)).some(i=>i.from.some(r=>r.startsWith(Q))));
});

test('v5: a boolean moves the tool body\'s faces one to one and removing it moves them back',async()=>{
 const {changeRecord}=await load();
 const two=[...plate5,rect5('sketch4','e-',[15,5],[10,10]),
  {op:'extrude',id:'extrude5',sketch:'sketch4',body:'body6',operation:'new',depth:5,flip:false}];
 const union=[...two,{op:'boolean',id:'boolean7',body:'body3',operation:'union',tools:['body6']}];
 const record=changeRecord(doc5(two),doc5(union));
 assert.equal(record.length,6);
 for(const {from,to} of record){
  assert.equal(from.length,1);assert.equal(to.length,1);
  assert.ok(from[0].startsWith('body6/extrude5/sketch4/'));assert.equal(to[0],'body3'+from[0].slice(5));
 }
 assert.deepEqual(changeRecord(doc5(union),doc5(two)),record.map(({from,to})=>({from:to,to:from})));
});

test('v5: hole points that go and a through hole lose their walls and floors',async()=>{
 const {changeRecord}=await load();
 const sk={op:'sketch',id:'sketch4',plane:'XY',points:[{id:'p5',xy:[5,5]},{id:'p6',xy:[15,5]}],lines:[],arcs:[],circles:[],constraints:[]};
 const blind=[...plate5,sk,{op:'hole',id:'hole7',sketch:'sketch4',body:'body3',diameter:2,depth:3}];
 const one=structuredClone(blind);one[2].points.pop();
 const H='body3/hole7/sketch4/';
 assert.deepEqual(changeRecord(doc5(blind),doc5(one)),[{from:[H+'floor/p6'],to:[]},{from:[H+'wall/p6'],to:[]}]);
 const through=structuredClone(blind);through[3].depth='through';
 assert.deepEqual(changeRecord(doc5(blind),doc5(through)),[{from:[H+'floor/p5'],to:[]},{from:[H+'floor/p6'],to:[]}]);
});

test('v5: from the face tables, a merged face and split pieces are unnamed successors',async()=>{
 const {changeRecord}=await load();
 const joined=[...plate5,rect5('sketch4','e-',[20,0],[10,10]),
  {op:'extrude',id:'extrude5',sketch:'sketch4',body:'body3',operation:'join',depth:5,flip:false}];
 const plate=[{id:'body3',face_table:[entry(0,Q+'end',['extrude2/cap/end']),entry(1,Q+'side/top',['sketch1/line/top']),
  entry(2,Q+'side/left',['sketch1/line/left']),entry(3,Q+'side/bottom',['sketch1/line/bottom']),
  entry(4,Q+'side/right',['sketch1/line/right']),entry(5,Q+'start',['extrude2/cap/start'])]}];
 // The kernel's history of the join (probe on SolidCraft 021f7159): caps and long sides merge.
 const merged=[{id:'body3',face_table:[entry(0,null,['extrude2/cap/end','extrude5/cap/end']),
  entry(1,null,['sketch1/line/top','sketch4/line/e-top']),entry(2,Q+'side/left',['sketch1/line/left']),
  entry(3,null,['sketch1/line/bottom','sketch4/line/e-bottom']),entry(4,null,['extrude2/cap/start','extrude5/cap/start']),
  entry(5,'body3/extrude5/sketch4/side/e-right',['sketch4/line/e-right'])]}];
 assert.deepEqual(changeRecord(doc5(plate5),doc5(joined),{tables:{before:plate,after:merged}}),[
  {from:[Q+'end'],to:['?body3#0']},{from:[Q+'side/bottom'],to:['?body3#3']},{from:[Q+'side/right'],to:[]},
  {from:[Q+'side/top'],to:['?body3#1']},{from:[Q+'start'],to:['?body3#4']}]);
 // A strip cut splits the start cap into two pieces of one source.
 const strip=[...plate5,rect5('sketch4','s-',[8,-5],[4,20]),
  {op:'extrude',id:'extrude5',sketch:'sketch4',body:'body3',operation:'cut',depth:2,flip:false}];
 const pieces=[{id:'body3',face_table:[...plate[0].face_table.slice(0,5),entry(5,null,['extrude2/cap/start']),
  entry(6,null,['extrude2/cap/start'])]}];
 assert.deepEqual(changeRecord(doc5(plate5),doc5(strip),{beforeTable:plate,afterTable:{bodies:pieces}}),
  [{from:[Q+'start'],to:['?body3#5','?body3#6']}]);
});

test('v5: a split into reference-less pieces and a merge ask with no candidates, and no token is kept',async()=>{
 const {transferConditions,applyChangeRecord,changeRecord}=await load();
 const cond=(faces)=>[{id:'bc1',kind:'fixed_temperature',kelvin:300,faces,unresolved:[]}];
 // Split into two unnamed pieces: rule 5, no candidates.
 assert.deepEqual(transferConditions(cond([Q+'start']),[{from:[Q+'start'],to:['?body3#5','?body3#6']}])[0].unresolved,
  [{face:Q+'start',reason:'split',candidates:[]}]);
 // Merge whose only parent the condition holds: rule 4 in place of rule 3, no candidates.
 assert.deepEqual(transferConditions(cond([Q+'start']),[{from:[Q+'start'],to:['?body3#4']}])[0],
  {...cond([])[0],unresolved:[{face:Q+'start',reason:'merge',candidates:[]}]});
 // Candidates of an earlier unresolved item that become tokens are dropped too.
 const pending=[{...cond([])[0],unresolved:[{face:'x',reason:'split',candidates:[Q+'end']}]}];
 assert.deepEqual(transferConditions(pending,[{from:[Q+'end'],to:['?body3#0']}])[0].unresolved[0].candidates,[]);
 // Through changeRecord and applyChangeRecord: no `?` string anywhere in the resulting document.
 const joined=[...plate5,rect5('sketch4','e-',[20,0],[10,10]),
  {op:'extrude',id:'extrude5',sketch:'sketch4',body:'body3',operation:'join',depth:5,flip:false}];
 const before={...doc5(plate5),conditions:[{id:'bc1',kind:'fixed_temperature',kelvin:300,faces:[Q+'start',Q+'end'],unresolved:[]},
  {id:'bc2',kind:'fixed_temperature',kelvin:310,faces:[Q+'side/left'],unresolved:[]}]};
 const plate=[{id:'body3',face_table:[entry(0,Q+'end',['extrude2/cap/end']),entry(1,Q+'side/left',['sketch1/line/left']),
  entry(2,Q+'start',['extrude2/cap/start'])]}];
 const merged=[{id:'body3',face_table:[entry(0,null,['extrude2/cap/end','extrude5/cap/end']),
  entry(1,Q+'side/left',['sketch1/line/left']),entry(2,null,['extrude2/cap/start','extrude5/cap/start'])]}];
 const split=[{id:'body3',face_table:[entry(0,null,['extrude2/cap/end']),entry(1,null,['extrude2/cap/end']),
  entry(2,Q+'side/left',['sketch1/line/left']),entry(3,Q+'start',['extrude2/cap/start'])]}];
 for(const [table,reason] of [[merged,'merge'],[split,'split']]){
  const after=applyChangeRecord(before,doc5(joined),changeRecord(before,doc5(joined),{tables:{before:plate,after:table}}));
  assert.ok(!JSON.stringify(after).includes('?'),reason);
  assert.deepEqual(after.conditions[0].unresolved.find(u=>u.face===Q+'end'),{face:Q+'end',reason,candidates:[]});
  assert.deepEqual(after.conditions[1].faces,[Q+'side/left']);
 }
});

// ---- Conditions through feature edits on the real worker (contract v5 section 9) --------------

const CORPUS=JSON.parse(require('node:fs').readFileSync(require('node:path').join(__dirname,'cad_parametric_cases.json'),'utf8'));

/** Run the condition steps of a corpus F case: set_condition, then each edit through
 * transferThroughEdit with both replays, then compare the conditions with check_conditions. The
 * edits are applied to the JSON directly here; the corpus runner drives them with the Studio
 * feature-tree operations. */
async function conditionCase(id){
 const {transferThroughEdit,applyTemperature}=await load();
 const K=await import(root+'workspace-cad-schema.mjs');
 const c=CORPUS.cases.find(x=>x.id===id);
 let doc=K.readCadDocument(structuredClone(CORPUS.fixtures[c.start]));
 const request=d=>replay(d);
 for(const step of c.steps){
  if(step.op==='set_condition'){doc=applyTemperature(doc,step.faces,step.kelvin);continue;}
  if(step.op==='check_conditions'){
   const got=doc.conditions.map(x=>({kelvin:x.kelvin,faces:x.faces,unresolved:x.unresolved}));
   assert.deepEqual(got,step.conditions,id);
   assert.ok(!JSON.stringify(doc).includes('?'),`${id}: an unnamed successor reached the document`);
   continue;
  }
  let after=structuredClone(doc);
  if(step.op==='add_commands'){
   after.commands.push(...structuredClone(step.commands));
   after.workplanes.push(...structuredClone(step.workplanes??[]));
   after.next_id=Math.max(after.next_id,100);
  }
  else if(step.op==='edit_feature')Object.assign(after.commands.find(x=>x.id===step.feature),structuredClone(step.set));
  else if(step.op==='edit_dimensions')for(const [key,value] of Object.entries(step.values)){
   const [sketch,rule]=key.split('/');after.commands.find(x=>x.id===sketch).constraints.find(r=>r.id===rule).value=value;}
  else if(step.op==='move_feature'){const i=after.commands.findIndex(x=>x.id===step.feature);after.commands.splice(step.to,0,...after.commands.splice(i,1));}
  else if(step.op==='delete_feature'){const f=after.commands.find(x=>x.id===step.feature);after.commands=after.commands.filter(x=>x!==f&&x.id!==f.sketch);}
  else continue; // check: the geometry is the corpus runner's
  const out=await transferThroughEdit(doc,replay(doc),after,request);
  assert.equal(out.ok,true,`${id} ${step.op}: ${out.refused}`);
  doc=out.doc;
  const again=replay(doc);assert.equal(again.ok,true,`${id}: the transferred document replays (${again.refused})`);
 }
}

for(const id of ['F1','F2','F3','F4','F5','F6','F7','F8','F9','F10','F11','F12'])
 test(`v5 worker: case ${id} transfers its conditions through the edit by the face tables`,{skip:!worker},()=>conditionCase(id));

test('v5 worker: an edit whose replay is refused is refused by the transfer, with nothing changed',{skip:!worker},async()=>{
 const {transferThroughEdit,applyTemperature}=await load();
 const K=await import(root+'workspace-cad-schema.mjs');
 const doc=applyTemperature(K.readCadDocument(structuredClone(CORPUS.fixtures.plate)),['body3/extrude2/sketch1/start'],300);
 const after=structuredClone(doc);
 // a cut of the whole plate: CAD_BOOLEAN empty
 after.commands.push(...structuredClone(CORPUS.cases.find(x=>x.id==='R3').steps.find(s=>s.op==='refused').action.commands));
 const text=JSON.stringify(doc),out=await transferThroughEdit(doc,replay(doc),after,d=>replay(d));
 assert.deepEqual([out.ok,out.code,out.params?.reason],[false,'CAD_BOOLEAN','empty']);
 assert.equal(JSON.stringify(doc),text);
});
