// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A list of the document over its limit (the walk of batch 13): the reader gives its length and the limit, and the words
// say both instead of "an unknown, missing or wrongly typed entry". Conditions over the model's limit also name those
// with the same kind and values, which could be joined.
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,K;
test.before(async()=>{S=await import(root+'workspace-cad-schema.mjs');K=await import(root+'workspace-cad-ko.mjs');});
const bar=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'cad10_hanging_bar.json'),'utf8'),current);
const refused=doc=>{try{S.validateCadDocument(doc);}catch(e){return e;}assert.fail('accepted');};
const face='body3/extrude2/sketch1/end';

test('a fillet over 64 edges, a face edit over 128 faces, too many materials: the count and the limit',()=>{
 const cases=[
  [d=>d.commands.push({op:'fillet',id:'fillet9',body:'body3',radius:1,edges:Array.from({length:65},(_,i)=>({id:`e${i}`,faces:[`body3/a/${i}`,`body3/b/${i}`]}))}),
   '/commands/2/edges',{count:65,limit:64},'A fillet or chamfer takes at most 64 edges; this change would make 65.'],
  [d=>d.commands.push({op:'delete_faces',id:'delete9',body:'body3',faces:Array.from({length:129},(_,i)=>`body3/x/${i}`)}),
   '/commands/2/faces',{count:129,limit:128},'A face edit or draft takes at most 128 faces; this change would make 129.'],
  [d=>{d.materials=Array.from({length:129},(_,i)=>({...d.materials[0],id:`mat${300+i}`}));},
   '/materials',{count:129,limit:128},'A model takes at most 128 materials; this change would make 129.'],
 ];
 for(const [change,where,params,en] of cases){
  const doc=bar();change(doc);const e=refused(doc);
  assert.equal(e.code,'CAD_SCHEMA');assert.equal(e.path,where);assert.deepEqual(e.params,params);
  const t=K.cadRefusal(e,bar());
  assert.ok(t.en.startsWith(en),t.en);assert.ok(!/wrongly typed/.test(t.en));
  // only a fillet or chamfer adds how to split it
  assert.equal(/keeping edges that meet at a corner in the same fillet/.test(t.en),where.endsWith('/edges'),t.en);
  assert.equal(/한 꼭짓점에서 만나는 모서리는 같은 필렛에/.test(t.ko),where.endsWith('/edges'));
  assert.ok(!/형식이 틀린/.test(t.ko));
 }
});

test('conditions over the model\'s limit: the count, the limit and those that could be joined',()=>{
 const doc=bar(),many=Array.from({length:130},(_,i)=>({id:`bc${200+i}`,kind:'pressure',pa:i<2?5:100+i,faces:[face],unresolved:[]}));
 doc.conditions=[...many,{id:'bc400',kind:'pressure',pa:1000,faces:[face],unresolved:[]}];
 const e=refused(doc);
 assert.deepEqual([e.path,e.params],['/conditions',{count:131,limit:130}]);
 const last=bar();last.conditions=many;
 const t=K.cadRefusal(e,last);
 assert.equal(t.en,'A model takes at most 130 conditions; this change would make 131. These have the same kind and values and could each be one condition: bc200, bc201 (pressure). For each group, delete all but one of its conditions, then select all the group\'s faces and apply the same values again. The last valid model is kept.');
 assert.match(t.ko,/^한 모델에는 조건이 130개까지 들어갑니다\. 이 변경으로 131개가 됩니다\. 다음은 종류와 값이 같아 묶음마다 조건 하나로 합칠 수 있습니다: bc200, bc201\(압력\)\./);
 // none to join: what else to do
 last.conditions=many.map((c,i)=>({...c,pa:100+i}));
 assert.match(K.cadRefusal(e,last).en,/this change would make 131\. Delete a condition that is not needed, or give faces with the same kind and values one condition; not forces: a force is the total over its faces, so two joined would carry one total\./);
});

test('joinable conditions: same kind and values, faces together within one condition\'s 128, at most three groups',()=>{
 const c=(id,kind,v,n=1)=>({id,kind,...v,faces:Array.from({length:n},(_,i)=>`${id}/f${i}`),unresolved:[]});
 const doc={conditions:[c('bc1','convection',{coefficient:10,ambient_kelvin:293}),c('bc2','convection',{coefficient:10,ambient_kelvin:293}),
  c('bc3','convection',{coefficient:10,ambient_kelvin:300}),c('bc4','fixed_temperature',{kelvin:300},100),c('bc5','fixed_temperature',{kelvin:300},40)]};
 assert.deepEqual(K.joinableConditions(doc),[{ids:['bc1','bc2'],kind:'convection'}]);
});

test('two equal forces are never offered to join: a force is a total, and joined they would carry one total',()=>{
 const f=(id,n=1)=>({id,kind:'force',fx:100,fy:0,fz:0,faces:Array.from({length:n},(_,i)=>`${id}/f${i}`),unresolved:[]});
 assert.deepEqual(K.TOTAL_CONDITION_KINDS,['force']);
 assert.deepEqual(K.joinableConditions({conditions:[f('bc1'),f('bc2'),f('bc3')]}),[]);
 // equal pressures beside them are offered, the forces still not
 const p=id=>({id,kind:'pressure',pa:5,faces:[`${id}/f`],unresolved:[]});
 assert.deepEqual(K.joinableConditions({conditions:[f('bc1'),p('bc4'),f('bc2'),p('bc5')]}),[{ids:['bc4','bc5'],kind:'pressure'}]);
 // over 130 conditions with only equal forces to join: none offered, and the sentence says forces are not joined
 const doc=bar();doc.conditions=Array.from({length:131},(_,i)=>f(`bc${200+i}`));
 const e=refused(doc),last=bar();last.conditions=doc.conditions.slice(0,130);
 const t=K.cadRefusal(e,last);
 assert.ok(!/could each be one condition/.test(t.en),t.en);
 assert.match(t.en,/not forces: a force is the total over its faces, so two joined would carry one total\./);
 assert.match(t.ko,/힘은 예외입니다/);
});

test('a list within its limit, or a list that is not one, reads as before',()=>{
 const doc=bar();doc.conditions='x';const e=refused(doc);
 assert.equal(e.params,undefined);
 assert.match(K.cadRefusal(e,bar()).en,/unknown, missing or wrongly typed entry/);
});
