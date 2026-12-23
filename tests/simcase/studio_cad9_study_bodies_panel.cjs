// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The studies panel's body list for a structural study (version 16 section 18): the model's bodies in order with
// their materials, ticked as the study lists them (all when it lists none); the structural conditions on bodies the
// study leaves out, which take no part (18.4); and the first condition with faces on both sides, which the run
// refuses with CAD_STUDY_BODIES before meshing.
const test=require('node:test'),assert=require('node:assert/strict');
let S;
test.before(async()=>{S=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-studies.mjs');});
const f=(b,n)=>`${b}/extrude${b.slice(4)-1}/sketch1/side/s-${n}`;
const doc=(study={})=>({version:16,kind:'part',
 commands:[{op:'extrude',id:'extrude2',body:'body3',operation:'new'},{op:'extrude',id:'extrude5',body:'body6',operation:'new'},
  {op:'enclosure',id:'enclosure7',body:'body8',shape:'box',around:'all',margin:5}],
 materials:[{id:'mat9',name:'aluminum'},{id:'mat10',name:'dry_air'}],
 bodies:[{body:'body3',material:'mat9'},{body:'body6',material:'mat9'},{body:'body8',material:'mat10'}],
 conditions:[{id:'bc11',kind:'fixed',faces:[f('body3','a')]},{id:'bc12',kind:'force',faces:[f('body6','b')]},
  {id:'bc13',kind:'convection',faces:[f('body8','c')]},{id:'bc14',kind:'pressure',faces:[f('body3','d'),f('body6','e')]}],
 studies:[{id:'study15',name:'Parts',kind:'structural',...study}]});

test('every body is listed and ticked when the study names none, with its material',()=>{
 const v=S.studyBodiesView(doc(),doc().studies[0]);
 assert.deepEqual(v.bodies,[{body:'body3',material:'aluminum',listed:true},{body:'body6',material:'aluminum',listed:true},{body:'body8',material:'dry_air',listed:true}]);
 assert.deepEqual(v.unused,[]);assert.equal(v.mixed,null);
 assert.deepEqual(S.studyBodiesNotes(v),[]);
});

test('leaving the air out passes over no condition: the heat condition on the air is not structural',()=>{
 const d=doc({bodies:['body3','body6']}),v=S.studyBodiesView(d,d.studies[0]);
 assert.deepEqual(v.bodies.map(b=>b.listed),[true,true,false]);
 assert.deepEqual(v.unused,[]);assert.equal(v.mixed,null);
});

test('a structural condition wholly on left-out bodies takes no part; one on both sides is refused, named by its first left-out face',()=>{
 const d=doc({bodies:['body3']}),v=S.studyBodiesView(d,d.studies[0]);
 assert.deepEqual(v.unused,['bc12']);
 assert.deepEqual(v.mixed,{condition:'bc14',face:f('body6','e'),body:'body6'});
 const notes=S.studyBodiesNotes(v);
 assert.deepEqual(notes.map(n=>n.key),['unused','mixed']);
 assert.equal(notes[0].en,'Structural conditions on bodies this study leaves out take no part in it: bc12. They stay in the model for other studies.');
 assert.equal(notes[1].en,`Condition bc14 has face ${f('body6','e')} on body6, which this study leaves out, beside faces on bodies it solves: the run is refused. Take body6 into the study, or split the condition by body.`);
 assert.match(notes[1].ko,/^조건 bc14은\(는\) 이 스터디가 빼는 body6에 있는 면 /);
});

test('a document the panel cannot read lists no bodies rather than failing',()=>{
 assert.deepEqual(S.studyBodiesView({},null),{bodies:[],unused:[],mixed:null});
});
