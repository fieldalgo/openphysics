// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11 in Studio's screens: the state contact in the list of touching bodies (offered from
// version 17 only, the words of bonded and separated as before), the Undo label of each state, and an entry whose
// bodies do not touch.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let K,S;
test.before(async()=>{K=await import(root+'workspace-cad-contact.mjs');S=await import(root+'workspace-cad-schema.mjs');});

test('contact is offered from version 17, beside bonded and separated with their words as before',()=>{
 assert.equal(K.CONTACT_SINCE,S.CAD_CONTACT_SINCE);
 const v16=K.interfaceStateOptions(16),v17=K.interfaceStateOptions(17);
 assert.deepEqual(v16,[{value:'bonded',en:'bonded: heat passes',ko:'접합: 열이 통함'},{value:'separated',en:'separated: no heat passes',ko:'분리: 열이 통하지 않음'}]);
 assert.deepEqual(v17.slice(0,2),v16);
 assert.deepEqual(v17.map(o=>o.value),['bonded','separated','contact']);
 assert.match(v17[2].en,/^contact: they press, slide and may part; heat passes$/);assert.match(v17[2].ko,/^접촉: /);
 assert.deepEqual(K.interfaceStateOptions(17).map(o=>o.value),S.cadInterfaceStates(17).reduce((a,s)=>a.concat(s),['bonded']),'the schema\'s states and bonded');
});

test('the Undo label says what the state is',()=>{
 assert.deepEqual(K.interfaceLabelWords(['body3','body8'],'contact'),{en:'Put body3 and body8 in contact',ko:'body3·body8 접촉'});
 assert.deepEqual(K.interfaceLabelWords(['body3','body8'],'separated'),{en:'Separate body3 and body8',ko:'body3·body8 분리'});
 assert.deepEqual(K.interfaceLabelWords(['body3','body8'],'bonded'),{en:'Bond body3 and body8',ko:'body3·body8 접합'});
});

test('an entry whose bodies do not touch says its state',()=>{
 assert.equal(K.notTouchingWords('contact').en,'in contact; the bodies do not touch now, so this has no effect.');
 assert.equal(K.notTouchingWords('separated').en,'separated; the bodies do not touch now, so this has no effect.');
 const src=fs.readFileSync(path.join(__dirname,root,'workspace-cad-materials.mjs'),'utf8');
 assert.ok(src.includes('for(const o of interfaceStateOptions(doc.version))choice.add(new Option(word(o.en,o.ko),o.value));'));
});

test('before a run: how each study kind treats the pairs in contact it solves (section 11.4)',()=>{
 const pairs=[['body3','body6']],keys=kind=>K.contactNotes(kind===null?null:{kind},pairs).map(n=>[n.key,n.warn]);
 assert.deepEqual(keys(null),[['contact_heat',false]],'the steady heat run');
 assert.deepEqual(keys('transient_heat'),[['contact_heat',false]]);
 assert.deepEqual(keys('electric'),[['contact_current',false]]);
 assert.deepEqual(keys('joule'),[['contact_current',false]]);
 assert.deepEqual(keys('modes'),[['contact_modes',false]]);
 assert.deepEqual(keys('thermo_structural'),[['contact_kind',true]]);
 assert.deepEqual(keys('structural'),[['contact_structural',true]]);
 assert.deepEqual(keys('sweep'),[],'a sweep\'s note is that of the study it names');
 const heat=K.contactNotes({kind:'transient_heat'},pairs)[0];
 assert.match(heat.en,/^Heat passes across the pair in contact \(body3 · body6\) as across a bonded pair\. The contact's own resistance is not counted/);
 assert.match(heat.ko,/접합 쌍처럼 지나갑니다\. 접촉 자체의 저항은 셈하지 않으므로/);
 assert.match(K.contactNotes({kind:'electric'},pairs)[0].en,/^Current passes across/);
 assert.match(K.contactNotes({kind:'joule'},pairs)[0].en,/^Heat and current pass across/);
 assert.match(K.contactNotes({kind:'modes'},pairs)[0].en,/treat the pair in contact \(body3 · body6\) as separated: .* each side needs its own support/);
 const kindNote=K.contactNotes({kind:'thermo_structural'},pairs)[0];
 assert.match(kindNote.en,/the run is refused: contact is not solved together with heat and stress in this version/);
 assert.match(kindNote.en,/Set the pair to bonded or separated for this study, or leave one of its bodies out under Bodies solved\.$/);
 assert.match(K.contactNotes({kind:'structural'},pairs)[0].en,/press on each other, slide without friction and may part\. The contact solve is not in this server yet/);
 for(const kind of ['transient_heat','electric','joule','modes','thermo_structural','structural'])
  assert.doesNotMatch(JSON.stringify(K.contactNotes({kind},pairs)),/slave|master|active set|multiplier/i,`${kind}: no solver words`);
});

test('a pair with a body the study leaves out is not named; two pairs are named together; names as the page gives them',()=>{
 const pairs=[['body3','body6'],['body6','body9']];
 assert.deepEqual(K.contactNotes({kind:'thermo_structural',bodies:['body3','body9']},pairs),[],'each pair has a left-out body: it runs');
 const one=K.contactNotes({kind:'thermo_structural',bodies:['body3','body6']},pairs)[0];
 assert.deepEqual(one.pairs,[['body3','body6']]);
 const both=K.contactNotes({kind:'electric'},pairs,b=>`Part ${b}`)[0];
 assert.match(both.en,/^Current passes across the pairs in contact \(Part body3 · Part body6, Part body6 · Part body9\)/);
 assert.deepEqual(K.contactNotes({kind:'electric'},[]),[],'no pair in contact: no note, as before');
});
