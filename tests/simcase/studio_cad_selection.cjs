// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Version 4 face selections and conditions (cad_document_v4.md section 6): the transfer rule,
// the overlap rule, resolution and deletion, and the block before meshing and solving.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,T;
test.before(async()=>{S=await import(root+'workspace-cad-selection.mjs');T=await import(root+'workspace-cad-topology.mjs');});

const P='body1/extrude1/sketch1/',side=l=>P+'side/'+l;
function plate(conditions=[],next_id=1){
 return {format:'openphysics-cad',version:4,name:'Plate',unit:'mm',next_id,workplanes:[],
  commands:[{op:'sketch',id:'sketch1',plane:'XY',
   points:[{id:'a',xy:[0,0]},{id:'b',xy:[20,0]},{id:'c',xy:[20,10]},{id:'d',xy:[0,10]}],
   lines:[{id:'bottom',start:'a',end:'b'},{id:'right',start:'b',end:'c'},{id:'top',start:'c',end:'d'},{id:'left',start:'d',end:'a'}],
   constraints:[{id:'origin',kind:'origin',point:'a'},{id:'width',kind:'length',line:'bottom',value:20},
    {id:'height',kind:'length',line:'right',value:10}]},
   {op:'extrude',id:'extrude1',sketch:'sketch1',body:'body1',depth:5}],
  conditions};
}
const bc=(id,kelvin,faces,unresolved=[])=>({id,kind:'fixed_temperature',kelvin,faces,unresolved});
function frozen(x){if(x&&typeof x==='object'){Object.freeze(x);Object.values(x).forEach(frozen);}return x;}
const half=(doc,line,i)=>side(doc.commands.find(c=>c.op==='split_side'&&c.line===line).children[i]);
function refuses(fn,code){
 assert.throws(fn,e=>{assert.equal(e.name,'CadRefusal');assert.equal(e.code,code);return true;});
}

test('rules 1-5 of the transfer rule, one rule per condition',()=>{
 const before=[bc('bc1',301,['keep']),bc('bc2',302,['gone']),bc('bc3',303,['old']),bc('bc4',304,['x']),bc('bc5',305,['whole'])];
 const changes=[{from:['gone'],to:[]},{from:['old'],to:['new']},{from:['x','y'],to:['xy']},{from:['whole'],to:['h0','h1']}];
 const after=S.transferConditions(frozen(before),frozen(changes));
 assert.deepEqual(after,[
  bc('bc1',301,['keep']),
  bc('bc2',302,[],[{face:'gone',reason:'deleted',candidates:[]}]),
  bc('bc3',303,['new']),
  bc('bc4',304,[],[{face:'x',reason:'merge',candidates:['xy']}]),
  bc('bc5',305,[],[{face:'whole',reason:'split',candidates:['h0','h1']}])]);
});

test('rule 3: several parents in one condition become one face; partial membership asks (C5, C2, C3)',()=>{
 const merge=[{from:['h0','h1'],to:['side']}];
 assert.deepEqual(S.transferConditions([bc('bc1',300,['h0','top','h1'])],merge),[bc('bc1',300,['side','top'])]);
 // two separate conditions of equal value: both ask
 assert.deepEqual(S.transferConditions([bc('bc1',300,['h0']),bc('bc2',300,['h1'])],merge),[
  bc('bc1',300,[],[{face:'h0',reason:'merge',candidates:['side']}]),
  bc('bc2',300,[],[{face:'h1',reason:'merge',candidates:['side']}])]);
 // an unconditioned parent counts as outside the condition
 assert.deepEqual(S.transferConditions([bc('bc1',300,['h1'])],merge),[bc('bc1',300,[],[{face:'h1',reason:'merge',candidates:['side']}])]);
});

test('existing candidates map through the record; vanished ones are dropped (A7)',()=>{
 const pending=[bc('bc1',300,['top'],[{face:'side',reason:'split',candidates:['h0','h1']}])];
 assert.deepEqual(S.transferConditions(pending,[{from:['h0','h1'],to:['side2']}]),
  [bc('bc1',300,['top'],[{face:'side',reason:'split',candidates:['side2']}])]);
 assert.deepEqual(S.transferConditions(pending,[{from:['h0'],to:[]}]),
  [bc('bc1',300,['top'],[{face:'side',reason:'split',candidates:['h1']}])]);
 const live=new Set(['h1','top']);
 assert.deepEqual(S.transferConditions(pending,[],{exists:r=>live.has(r)}),
  [bc('bc1',300,['top'],[{face:'side',reason:'split',candidates:['h1']}])]);
});

test('split and merge in a version 4 document transfer in the same step and use fresh IDs (A14)',()=>{
 let doc=frozen(plate([bc('bc1',320,[side('top')])],2));
 doc=T.partitionSide(doc,side('bottom'));
 const split=doc.commands.at(-1);
 assert.deepEqual(split,{op:'split_side',id:'split2',line:'bottom',children:['part3','part4']});
 assert.equal(doc.next_id,5);
 doc=S.applyTemperature(doc,[half(doc,'bottom',0)],300);
 assert.equal(doc.conditions[1].id,'bc5');assert.equal(doc.next_id,6);
 doc=T.partitionSide(doc,half(doc,'bottom',0));
 assert.deepEqual(doc.conditions[1],bc('bc5',300,[],[{face:side('part3'),reason:'merge',candidates:[side('bottom')]}]));
 doc=T.partitionSide(doc,side('right'));
 assert.deepEqual(doc.commands.at(-1).children,['part7','part8'],'children never reuse part3/part4');
 assert.deepEqual(doc.conditions[1].unresolved,[{face:side('part3'),reason:'merge',candidates:[side('bottom')]}]);
 refuses(()=>S.assertResolved(doc),'CAD_UNRESOLVED');
});

test('one condition on both halves keeps its value through a merge (C5)',()=>{
 let doc=T.partitionSide(plate(),side('bottom'));
 doc=S.applyTemperature(doc,[half(doc,'bottom',0),half(doc,'bottom',1)],300);
 assert.equal(doc.conditions.length,1);
 doc=T.partitionSide(doc,half(doc,'bottom',1));
 assert.deepEqual(doc.conditions,[bc('bc4',300,[side('bottom')])]);
 S.assertResolved(doc);
});

test('an imported ID named like the next one is skipped, never reused',()=>{
 const doc=plate([],3);doc.commands[0].lines[0].id='part4';
 doc.commands[0].constraints[1].line='part4';
 const after=T.partitionSide(doc,side('right'));
 assert.deepEqual(after.commands.at(-1),{op:'split_side',id:'split3',line:'right',children:['part5','part6']});
 assert.equal(after.next_id,7);
});

test('a face in two conditions is refused and nothing changes (C6)',()=>{
 const doc=frozen(plate([bc('bc1',300,[side('bottom'),P+'end']),bc('bc2',320,[side('top')],[{face:side('old'),reason:'deleted',candidates:[]}])],3));
 refuses(()=>S.applyTemperature(doc,[side('bottom'),side('right')],310),'CAD_CONDITION_OVERLAP');
 refuses(()=>S.applyTemperature(doc,[side('bottom'),side('top')],310),'CAD_CONDITION_OVERLAP');
 refuses(()=>S.resolveItem(doc,'bc2',0,[side('bottom')]),'CAD_CONDITION_OVERLAP');
 // the whole of one condition plus a free face: an edit of that condition
 refuses(()=>S.applyTemperature(doc,[P+'end'],305),'CAD_CONDITION_OVERLAP');
 const grown=S.applyTemperature(doc,[side('right'),P+'end',side('bottom')],305);
 assert.deepEqual(grown.conditions[0],bc('bc1',305,[side('bottom'),P+'end',side('right')]));
 assert.equal(grown.next_id,3);
 const fresh=S.applyTemperature(doc,[side('left'),P+'start'],290);
 assert.deepEqual(fresh.conditions[2],bc('bc3',290,[side('left'),P+'start']));
 assert.equal(fresh.next_id,4);
 refuses(()=>S.applyTemperature(doc,[side('left')],0),'CAD_RANGE');
 refuses(()=>S.applyTemperature(doc,[side('left')],2001),'CAD_RANGE');
 refuses(()=>S.applyTemperature(doc,[],300),'CAD_REF_UNRESOLVED');
});

test('resolving an item, use all candidates, and deleting a condition with unresolved items (T15)',()=>{
 const item={face:side('bottom'),reason:'split',candidates:[side('part1'),side('part2')]};
 const doc=frozen(plate([bc('bc1',300,[],[item]),bc('bc2',320,[side('top')])],5));
 refuses(()=>S.assertResolved(doc),'CAD_UNRESOLVED');
 const one=S.resolveItem(doc,'bc1',0,[side('part2')]);
 assert.deepEqual(one.conditions[0],bc('bc1',300,[side('part2')]));S.assertResolved(one);
 const all=S.useAllCandidates(doc,'bc1',0);
 assert.deepEqual(all.conditions[0],bc('bc1',300,[side('part1'),side('part2')]));
 const gone=S.deleteCondition(doc,'bc1');
 assert.deepEqual(gone.conditions,[bc('bc2',320,[side('top')])]);S.assertResolved(gone);
 assert.equal(gone.next_id,5);
 refuses(()=>S.deleteCondition(doc,'bc9'),'CAD_ID_UNKNOWN');
 const none=plate([bc('bc1',300,[],[{face:side('x'),reason:'deleted',candidates:[]}])]);
 refuses(()=>S.useAllCandidates(none,'bc1',0),'CAD_REF_UNRESOLVED');
 assert.deepEqual(S.resolveItem(none,'bc1',0,[side('left')]).conditions,[bc('bc1',300,[side('left')])]);
});

test('removing faces keeps a condition only while it has faces or unresolved items',()=>{
 const doc=frozen(plate([bc('bc1',300,[side('bottom'),side('top')]),bc('bc2',320,[side('left')],[{face:side('x'),reason:'deleted',candidates:[]}]),bc('bc3',310,[side('right')])]));
 const after=S.removeFaces(doc,[side('top'),side('left'),side('right')]);
 assert.deepEqual(after.conditions,[bc('bc1',300,[side('bottom')]),bc('bc2',320,[],[{face:side('x'),reason:'deleted',candidates:[]}])]);
 assert.equal(S.removeFaces(doc,[P+'end']),doc);
});

test('click selection: plain click replaces, Shift or Ctrl toggles',()=>{
 assert.deepEqual(S.clickSelection(['a','b'],'c'),['c']);
 assert.deepEqual(S.clickSelection(['a','b'],null),[]);
 assert.deepEqual(S.clickSelection(['a'],'b',true),['a','b']);
 assert.deepEqual(S.clickSelection(['a','b'],'a',true),['b']);
 assert.deepEqual(S.clickSelection(['a'],null,true),['a']);
});

// Criterion 5: no condition ever ends on surface the user did not choose. The model below is
// independent of the transfer code: every face covers a set of physical pieces (each side has two
// halves), and each condition remembers the pieces the user gave it explicitly.
test('random split, merge, apply, resolve and delete sequences never assign a face silently',()=>{
 let seed=12345;const rand=n=>{seed=(seed*1103515245+12345)%2147483648;return seed%n;};
 const lines=['bottom','right','top','left'];
 for(let trial=0;trial<300;trial++){
  let doc=plate([],1);const chosen=new Map();
  function pieces(d,ref){
   const id=ref.slice(ref.lastIndexOf('/')+1),split=d.commands.find(c=>c.op==='split_side'&&c.children.includes(id));
   if(split)return [split.line+':'+split.children.indexOf(id)];
   if(lines.includes(id))return d.commands.some(c=>c.op==='split_side'&&c.line===id)?null:[id+':0',id+':1'];
   return [id];
  }
  const faces=d=>[P+'start',P+'end',...lines.flatMap(l=>{const s=d.commands.find(c=>c.op==='split_side'&&c.line===l);
   return s?s.children.map(side):[side(l)];})];
  for(let step=0;step<25;step++){
   const current=faces(doc),pick=()=>current[rand(current.length)],before=doc,kind=rand(5);
   try{
    if(kind===0)doc=T.partitionSide(doc,current.filter(r=>r.includes('/side/'))[rand(current.length-2)]);
    else if(kind===1){const sel=[...new Set([pick(),pick()])];doc=S.applyTemperature(doc,sel,280+rand(5)*10);
     const c=S.conditionOfFace(doc,sel[0]);chosen.set(c.id,new Set([...(chosen.get(c.id)||[]),...sel.flatMap(r=>pieces(doc,r))]));}
    else if(kind===2&&doc.conditions.length){const c=doc.conditions[rand(doc.conditions.length)];
     if(c.unresolved.length){const sel=[pick()];doc=S.resolveItem(doc,c.id,0,sel);
      chosen.set(c.id,new Set([...chosen.get(c.id),...sel.flatMap(r=>pieces(doc,r))]));}}
    else if(kind===3&&doc.conditions.length)doc=S.deleteCondition(doc,doc.conditions[rand(doc.conditions.length)].id);
    else if(kind===4)doc=S.removeFaces(doc,[pick()]);
   }catch(e){assert.equal(e.name,'CadRefusal',e.stack);assert.equal(doc,before);continue;}
   const live=new Set(faces(doc)),owner=new Map();
   for(const c of doc.conditions){
    for(const r of c.faces){
     assert.ok(live.has(r),`trial ${trial}: ${c.id} holds ${r}, which is not a current face`);
     assert.ok(!owner.has(r),`trial ${trial}: ${r} is in ${owner.get(r)} and ${c.id}`);owner.set(r,c.id);
     for(const p of pieces(doc,r))assert.ok(chosen.get(c.id).has(p),`trial ${trial} step ${step}: ${c.id} silently covers ${p}`);
    }
    for(const u of c.unresolved)for(const r of u.candidates)assert.ok(live.has(r),`stale candidate ${r}`);
   }
  }
 }
});

test('a version 4 run lists every face of every condition with its value',()=>{
 const {fixedFaces}=S;
 assert.deepEqual(fixedFaces(plate([bc('bc1',300,[side('part1'),side('part2')]),bc('bc2',320,[P+'end'])])),
  [{face:side('part1'),kelvin:300},{face:side('part2'),kelvin:300},{face:P+'end',kelvin:320}]);
 assert.deepEqual(fixedFaces({version:3,fixed_temperatures:[{face:'f',kelvin:1}]}),[{face:'f',kelvin:1}]);
});
