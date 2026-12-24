// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A load of a study that lists its bodies, on a face a left-out body covers (version 16 section 18.2): one line under
// the result says that it acts on all of the face, the part the left-out body covers included, and leaves out a part
// another listed body covers (a contact between solved bodies, which takes no load). The line names left-out bodies
// only, and needs the model's contact pairs, which the panel gives while the run's geometry is the current model's.
const test=require('node:test'),assert=require('node:assert/strict');
let S;
test.before(async()=>{S=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-structure-results.mjs');});
const face='body3/extrude2/sketch1/side/sketch1-bc';
const record=(bodies,loads,conditions)=>({result:'cad-structural-v2',study:'study9',values:{loads_n:loads},document:{
 commands:[{op:'extrude',id:'extrude2',body:'body3'},{op:'extrude',id:'extrude5',body:'body6'},{op:'extrude',id:'extrude8',body:'body8'}],
 conditions,studies:[{id:'study9',name:'Parts',kind:'structural',...(bodies?{bodies}:{})}]}});
const pressure={id:'bc72',kind:'pressure',pa:1e5,faces:[face]};
const pair=(other,tag)=>({tag,bodies:['body3',other.split('/')[0]],area_mm2:50,faces:[[face,other]]});
const byBody6=pair('body6/extrude5/sketch4/side/sketch4-da','~body3|body6'),byBody8=pair('body8/extrude8/sketch7/side/sketch7-da','~body3|body8');

test('a load on a face only a left-out body covers acts on all of it, that part included',()=>{
 assert.deepEqual(S.coveredLoadTexts(record(['body3','body6'],{bc72:[-10,0,0]},[pressure]),[byBody8]),[{load:'bc72',
  en:'Load bc72 acts on all of face body3 · Side · sketch1-bc, including the part body8 covers: a body the study leaves out neither holds nor pushes.',
  ko:'하중 bc72은(는) 면 body3 · 옆면 · sketch1-bc 전체에 작용하며, 빼낸 바디 body8이(가) 덮은 부분도 포함합니다. 스터디가 빼낸 바디는 붙잡지도 밀지도 않습니다.'}]);
});

test('a part another listed body covers is left out, and only the left-out body is named as included',()=>{
 const [t]=S.coveredLoadTexts(record(['body3','body6'],{bc72:[-5,0,0]},[pressure]),[byBody6,byBody8]);
 assert.equal(t.en,'Load bc72 acts on face body3 · Side · sketch1-bc except the part body6 covers (a contact between solved bodies, which takes no load), including the part body8 covers: a body the study leaves out neither holds nor pushes.');
 assert.equal(t.ko,'하중 bc72은(는) 면 body3 · 옆면 · sketch1-bc에서 함께 푼 바디 body6이(가) 덮은 부분(하중을 받지 않는 푼 바디 사이의 접촉)을 뺀 나머지에 작용하며, 빼낸 바디 body8이(가) 덮은 부분도 포함합니다. 스터디가 빼낸 바디는 붙잡지도 밀지도 않습니다.');
 assert.doesNotMatch(t.en,/all of/,'never "all" when a listed body covers a part');
});

test('two left-out bodies on one face, and faces of one load, each said',()=>{
 const other={tag:'~body3|body9',bodies:['body3','body9'],area_mm2:20,faces:[[face,'?body9/4']]};
 const end='body3/extrude2/sketch1/end',onEnd={tag:'~body3|body8',bodies:['body3','body8'],area_mm2:10,faces:[[end,'body8/extrude8/sketch7/start']]};
 const [t]=S.coveredLoadTexts(record(['body3'],{bc72:[1,0,0]},[{...pressure,faces:[face,end]}]),[byBody8,other,onEnd]);
 assert.equal(t.en,'Load bc72 acts on all of face body3 · Side · sketch1-bc, including the parts body8 and body9 cover; and on all of face body3 · Extrusion end, including the part body8 covers: a body the study leaves out neither holds nor pushes.');
});

test('no line without a list, without contacts, for a support, or for a face no left-out body covers',()=>{
 assert.deepEqual(S.coveredLoadTexts(record(null,{bc72:[1,0,0]},[pressure]),[byBody8]),[],'every body solved');
 assert.deepEqual(S.coveredLoadTexts(record(['body3'],{bc72:[1,0,0]},[pressure]),null),[],'the record\'s geometry is not the current model\'s');
 assert.deepEqual(S.coveredLoadTexts(record(['body3'],{},[{...pressure,kind:'fixed'}]),[byBody8]),[],'a support is not a load');
 assert.deepEqual(S.coveredLoadTexts(record(['body3','body8'],{bc72:[1,0,0]},[pressure]),[byBody8]),[],'covered by a listed body only');
 assert.deepEqual(S.coveredLoadTexts(record(['body3'],{bc73:[1,0,0]},[pressure,{id:'bc73',kind:'force',faces:['body3/extrude2/sketch1/start']}]),[byBody8]),[],'a load the run did not use, and one on a free face');
});
