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
