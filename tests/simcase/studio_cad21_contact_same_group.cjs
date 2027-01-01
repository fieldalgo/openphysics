// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11.9, CAD_STRUCTURE reason contact_same_group: a pair in contact whose two bodies
// bonded pairs also join into one group. Its words, and the note a structural study's form gives before a run.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

// CT17's floor body3 with a wall body8, the block body12 and a second wall body16, as the server refuses them
// (CT22 is the first three): the wall and the block in contact, each bonded to the floor; the second wall bonded to
// the floor and the block
const NAMES={body3:'Floor',body8:'Wall',body12:'Block',body16:'Other wall'};
const name=b=>NAMES[b]??b;
const ONE_WALL=[['body3','body8'],['body3','body12']];
const TWO_WALLS=[['body3','body8'],['body3','body12'],['body3','body16'],['body12','body16']];

test('a pair in contact inside one group: the bonded pairs of the group, and those that alone part the two bodies',async()=>{
 const K=await import(root+'workspace-cad-contact.mjs');
 const s={kind:'structural'};
 assert.deepEqual(K.sameGroupContacts(s,[['body8','body12']],ONE_WALL),[{pair:['body8','body12'],group:ONE_WALL,cuts:ONE_WALL}]);
 // the block is held to the floor twice (directly and through the second wall): only the wall's bond parts them
 assert.deepEqual(K.sameGroupContacts(s,[['body8','body12']],TWO_WALLS),[{pair:['body8','body12'],group:TWO_WALLS,cuts:[['body3','body8']]}]);
 // a ring: no one bonded pair parts them
 const ring=[['body3','body8'],['body3','body12'],['body8','body16'],['body12','body16']];
 assert.deepEqual(K.sameGroupContacts(s,[['body8','body12']],ring),[{pair:['body8','body12'],group:ring,cuts:[]}]);
 // a bonded pair outside the group is not named
 assert.deepEqual(K.sameGroupContacts(s,[['body8','body12']],[...ONE_WALL,['body20','body21']])[0].group,ONE_WALL);
 assert.deepEqual(K.sameGroupContacts(s,[['body8','body12']],[['body3','body8'],['body12','body16']]),[],'two groups');
 assert.deepEqual(K.sameGroupContacts({...s,bodies:['body8','body12']},[['body8','body12']],ONE_WALL),[],
  'the floor left out of the bodies solved joins nothing, as the server counts it');
 for(const kind of ['modes','thermo_structural','steady_heat'])assert.deepEqual(K.sameGroupContacts({kind},[['body8','body12']],ONE_WALL),[],kind);
});

test('before a run: a structural study says it is refused, names the group and the bonded pair to change',async()=>{
 const K=await import(root+'workspace-cad-contact.mjs');
 let notes=K.contactNotes({kind:'structural'},[['body8','body12']],name,TWO_WALLS);
 assert.equal(notes.length,1);
 assert.deepEqual([notes[0].key,notes[0].warn,notes[0].pairs],['contact_same_group',true,[['body8','body12']]]);
 assert.equal(notes[0].en,'This study is refused when it runs: the pair Wall · Block is in contact, but bonded pairs also hold its two bodies in one group (Floor · Wall, Floor · Block, Floor · Other wall, Block · Other wall). Contact is solved between such groups, not inside one. Set the bonded pair Floor · Wall to contact or separated, or set the pair Wall · Block to bonded.');
 assert.equal(notes[0].ko,'이 스터디는 실행하면 거부됩니다. 접촉 쌍(Wall · Block)의 두 바디는 접합 쌍(Floor · Wall, Floor · Block, Floor · Other wall, Block · Other wall)으로 한 그룹에 묶여 있습니다. 접촉은 이렇게 묶인 그룹 사이에서 풀고, 한 그룹 안에서는 풀지 않습니다. 접합 쌍 Floor · Wall을(를) 접촉이나 분리로 두거나, Wall · Block을(를) 접합으로 두세요.');
 notes=K.contactNotes({kind:'structural'},[['body8','body12']],name,ONE_WALL);
 assert.match(notes[0].en,/Set one of the bonded pairs Floor · Wall, Floor · Block to contact or separated, or set the pair Wall · Block to bonded\.$/);
 assert.match(notes[0].ko,/접합 쌍 Floor · Wall, Floor · Block 가운데 하나를 접촉이나 분리로 두거나, Wall · Block을\(를\) 접합으로 두세요\.$/);
 notes=K.contactNotes({kind:'structural'},[['body8','body12']],name,[['body3','body8'],['body3','body12'],['body8','body16'],['body12','body16']]);
 assert.match(notes[0].en,/Set enough of those bonded pairs to contact or separated that none of them still joins the two bodies, or set the pair Wall · Block to bonded\.$/);
 assert.match(notes[0].ko,/두 바디를 잇는 접합 쌍이 남지 않도록 그 가운데 여럿을 접촉이나 분리로 두거나, Wall · Block을\(를\) 접합으로 두세요\.$/);
 assert.deepEqual(K.contactNotes({kind:'structural'},[['body8','body12']],name,[['body3','body8']]),[],'in two groups: no note');
 assert.deepEqual(K.contactNotes({kind:'structural'},[['body8','body12']],name),[],'no bonded pairs given: no note');
 assert.deepEqual(K.contactNotes({kind:'modes'},[['body8','body12']],name,ONE_WALL).map(n=>n.key),['contact_modes'],'other kinds keep their notes');
});

test('the refusal from the server\'s params: the group in the reply\'s order and the bonded pair that parts the two',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=(params,doc=null)=>W.cadRefusal({code:'CAD_STRUCTURE',params,path:''},doc);
 // the params the server gave for the two_walls document at this tree
 const p={reason:'contact_same_group',pair:'~body8|body12',bodies:['body8','body12'],bonded:['~body3|body8','~body3|body12','~body3|body16','~body12|body16']};
 let r=R(p);
 assert.equal(r.en,'The pair body8 · body12 is in contact, but bonded pairs also hold its two bodies in one group (body3 · body8, body3 · body12, body3 · body16, body12 · body16). Contact is solved between such groups, not inside one. Set the bonded pair body3 · body8 to contact or separated, or set the pair body8 · body12 to bonded.');
 assert.equal(r.ko,'접촉 쌍(body8 · body12)의 두 바디는 접합 쌍(body3 · body8, body3 · body12, body3 · body16, body12 · body16)으로 한 그룹에 묶여 있습니다. 접촉은 이렇게 묶인 그룹 사이에서 풀고, 한 그룹 안에서는 풀지 않습니다. 접합 쌍 body3 · body8을(를) 접촉이나 분리로 두거나, body8 · body12을(를) 접합으로 두세요.');
 // CT22's params
 r=R({...p,bonded:['~body3|body8','~body3|body12']});
 assert.match(r.en,/in one group \(body3 · body8, body3 · body12\)\. .* Set one of the bonded pairs body3 · body8, body3 · body12 to contact or separated/);
 // an assembly's bodies by their instance names
 const asm={kind:'assembly',instances:[{id:'inst4',name:'Base'},{id:'inst5',name:'Lid'},{id:'inst6',name:'Plate'}]};
 r=R({reason:'contact_same_group',pair:'~inst4:body3|inst5:body3',bodies:['inst4:body3','inst5:body3'],bonded:['~inst4:body3|inst6:body3','~inst5:body3|inst6:body3']},asm);
 assert.match(r.en,/^The pair Base \(inst4:body3\) · Lid \(inst5:body3\) is in contact, but bonded pairs also hold its two bodies in one group \(Base \(inst4:body3\) · Plate \(inst6:body3\), Lid \(inst5:body3\) · Plate \(inst6:body3\)\)/);
 assert.doesNotMatch(JSON.stringify(R(p)),/slave|master|active set|multiplier|Lagrange/i);
});
