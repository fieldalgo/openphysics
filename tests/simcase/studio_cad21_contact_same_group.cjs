// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11.9, CAD_STRUCTURE reason contact_same_group: a pair in contact whose two bodies
// bonded pairs also join into one group. Its words, and the note a structural study's form gives before a run.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

// two blocks each bonded to one plate, touching each other: the case the server refuses
const BLOCKS={body6:'Left',body9:'Right',body3:'Plate',body12:'Cap'};
const name=b=>BLOCKS[b]??b;

test('the pairs in contact inside one group, through a shortest chain of bonded pairs',async()=>{
 const K=await import(root+'workspace-cad-contact.mjs');
 const s={kind:'structural'};
 assert.deepEqual(K.sameGroupContacts(s,[['body6','body9']],[['body3','body6'],['body3','body9']]),
  [{pair:['body6','body9'],through:[['body3','body6'],['body3','body9']]}]);
 assert.deepEqual(K.sameGroupContacts(s,[['body6','body9']],[['body3','body6'],['body9','body12']]),[],'two groups');
 assert.deepEqual(K.sameGroupContacts(s,[['body6','body9']],[['body6','body12'],['body12','body3'],['body3','body9'],['body6','body3']]),
  [{pair:['body6','body9'],through:[['body6','body3'],['body3','body9']]}],'the shorter chain');
 assert.deepEqual(K.sameGroupContacts({...s,bodies:['body6','body9']},[['body6','body9']],[['body3','body6'],['body3','body9']]),[],
  'the plate left out of the bodies solved joins nothing');
 for(const kind of ['modes','thermo_structural','steady_heat'])
  assert.deepEqual(K.sameGroupContacts({kind},[['body6','body9']],[['body3','body6'],['body3','body9']]),[],kind);
});

test('before a run: a structural study says it is refused, names the bonded pairs and what to do',async()=>{
 const K=await import(root+'workspace-cad-contact.mjs');
 const notes=K.contactNotes({kind:'structural'},[['body6','body9']],name,[['body3','body6'],['body3','body9']]);
 assert.equal(notes.length,1);
 assert.deepEqual([notes[0].key,notes[0].warn,notes[0].pairs],['contact_same_group',true,[['body6','body9']]]);
 assert.equal(notes[0].en,'This study is refused when it runs: the pair Left · Right is in contact, but the bonded pairs Plate · Left, Plate · Right join its two bodies into one group of bodies held together. Contact is solved between such groups, not inside one. Set one of those bonded pairs to contact or separated, or set the pair Left · Right to bonded.');
 assert.equal(notes[0].ko,'이 스터디는 실행하면 거부됩니다. 접촉 쌍(Left · Right)은 접합 쌍(Plate · Left, Plate · Right)으로 한 그룹에 묶여 있습니다. 접촉은 이렇게 묶인 그룹 사이에서 풀고, 한 그룹 안에서는 풀지 않습니다. 그 접합 쌍 가운데 하나를 접촉이나 분리로 두거나, Left · Right을(를) 접합으로 두세요.');
 assert.deepEqual(K.contactNotes({kind:'structural'},[['body6','body9']],name,[['body3','body6']]),[],'in two groups: no note');
 assert.deepEqual(K.contactNotes({kind:'structural'},[['body6','body9']],name),[],'no bonded pairs given: no note');
 // the other kinds keep their notes
 assert.deepEqual(K.contactNotes({kind:'modes'},[['body6','body9']],name,[['body3','body6'],['body3','body9']]).map(n=>n.key),['contact_modes']);
});

test('the refusal from the server\'s params: the pair, the bonded pairs in the reply\'s order, what to do',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=(params,doc=null)=>W.cadRefusal({code:'CAD_STRUCTURE',params,path:''},doc);
 const p={reason:'contact_same_group',pair:'~body6|body9',bodies:['body6','body9'],bonded:['~body3|body6','~body3|body9']};
 let r=R(p);
 assert.equal(r.en,'The pair body6 · body9 is in contact, but the bonded pairs body3 · body6, body3 · body9 join its two bodies into one group of bodies held together. Contact is solved between such groups, not inside one. Set one of those bonded pairs to contact or separated, or set the pair body6 · body9 to bonded.');
 assert.equal(r.ko,'접촉 쌍(body6 · body9)은 접합 쌍(body3 · body6, body3 · body9)으로 한 그룹에 묶여 있습니다. 접촉은 이렇게 묶인 그룹 사이에서 풀고, 한 그룹 안에서는 풀지 않습니다. 그 접합 쌍 가운데 하나를 접촉이나 분리로 두거나, body6 · body9을(를) 접합으로 두세요.');
 r=R({...p,bonded:['~body6|body9x']});
 assert.match(r.en,/the bonded pair body6 · body9x joins its two bodies .* Set that bonded pair to contact or separated/);
 // an assembly's bodies by their instance names
 const asm={kind:'assembly',instances:[{id:'inst4',name:'Base'},{id:'inst5',name:'Lid'},{id:'inst6',name:'Plate'}]};
 r=R({reason:'contact_same_group',pair:'~inst4:body3|inst5:body3',bodies:['inst4:body3','inst5:body3'],bonded:['~inst4:body3|inst6:body3','~inst5:body3|inst6:body3']},asm);
 assert.match(r.en,/^The pair Base \(inst4:body3\) · Lid \(inst5:body3\) is in contact, but the bonded pairs Base \(inst4:body3\) · Plate \(inst6:body3\), Lid \(inst5:body3\) · Plate \(inst6:body3\) join/);
 assert.doesNotMatch(JSON.stringify(R(p)),/slave|master|active set|multiplier|Lagrange/i);
});
