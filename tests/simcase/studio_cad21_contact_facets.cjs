// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11.9, W-CONTACT-FACETS: a curved touching face solved at order 2 with straight elements
// along its triangles' directions. The record's entry {code, message, params: {pair, faces}}, and its words.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
// a real structural record with one pair in contact, ~body3|body6, body3 its first body (cad17_contact_record.json)
const RECORD=JSON.parse(fs.readFileSync(path.join(__dirname,'cad17_contact_record.json'),'utf8'));
const TAG='~body3|body6',FACE='body3/extrude2/sketch1/side/a2';
const facets=(params={pair:TAG,faces:[FACE]})=>({code:'W-CONTACT-FACETS',message:'m',params});

test('the record reads the warning with its pair and faces, and nothing else in that entry',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs');
 const read=warnings=>{const r=structuredClone(RECORD);r.values.warnings=warnings;return H.isCadStructuralRecord(r);};
 assert.equal(read([facets()]),true);
 assert.equal(read([{code:'W-CONTACT-PRESSURE',message:'p'},facets()]),true,'after the other warnings');
 assert.equal(read([facets({pair:TAG,faces:[FACE,'body3/extrude2/sketch1/side/a3']})]),true,'two faces');
 assert.equal(read([{code:'W-CONTACT-FACETS',message:'m'}]),false,'without params');
 assert.equal(read([{...facets(),extra:1}]),false,'another key');
 assert.equal(read([facets({pair:TAG})]),false,'without faces');
 assert.equal(read([facets({pair:TAG,faces:[]})]),false,'no face');
 assert.equal(read([facets({pair:'~body3|body9',faces:[FACE]})]),false,'a pair not in contacts');
 assert.equal(read([facets(),facets()]),false,'the same pair twice');
 assert.equal(read([facets({pair:TAG,faces:['body6/extrude5/sketch4/side/b4']})]),false,'a face of the other body');
 assert.equal(read([facets({pair:TAG,faces:[FACE,FACE]})]),false,'a face twice');
 assert.equal(read([{code:'W-CONTACT-P1-CURVED',message:'c',params:{pair:TAG,faces:[FACE]}}]),false,'params on another warning');
 assert.equal(read([{code:'W-CONTACT-P1-CURVED',message:'c'}]),true,'the other warnings as before');
});

test('the words: the pair and its faces, the force within a few per cent, the largest pressure off, curved edges',async()=>{
 const K=await import(root+'workspace-cad-contact.mjs');
 const bare=K.contactWarningWords('W-CONTACT-FACETS');
 assert.equal(bare.en,"A curved touching face (a free-form one, or one whose mesh points are off its CAD surface) was solved at second order with straight elements, along its triangles' directions: the contact force is within a few per cent, but the largest pressure can be well off (5 to 34 % in the cases measured). Solve at second order with curved edges to fix it.");
 assert.equal(bare.ko,'휘어진 맞닿은 면(자유 곡면이거나 메시 점이 CAD 면에서 벗어난 면)을 직선 요소의 2차로 풀어 삼각형의 방향을 따랐습니다. 접촉력은 몇 % 안에서 맞지만 최대 압력은 크게 틀릴 수 있습니다(잰 경우에서 5~34 %). 휘어진 모서리의 2차로 풀면 바로잡힙니다.');
 const names={body3:'Pin',body6:'Cup'};
 let w=K.contactWarningWords('W-CONTACT-FACETS',{pair:TAG,faces:[FACE]},b=>names[b]);
 assert.equal(w.en,`Pair Pin · Cup, face ${FACE}: ${bare.en}`);
 assert.equal(w.ko,`쌍 Pin · Cup, 면 ${FACE}: ${bare.ko}`);
 w=K.contactWarningWords('W-CONTACT-FACETS',{pair:TAG,faces:[FACE,'body3/x/y']},b=>names[b]);
 assert.match(w.en,/^Pair Pin · Cup, faces body3\/extrude2\/sketch1\/side\/a2, body3\/x\/y: A curved/);
 // the first body first, as the table names the pair: the faces are the first body's
 assert.match(K.contactWarningWords('W-CONTACT-FACETS',{pair:'~body3|body8',faces:['body8/l8/s6/side/rrim']}).en,/^Pair body8 · body3, face body8\/l8\/s6\/side\/rrim: /);
 assert.deepEqual(K.contactWarningWords('W-CONTACT-P1-CURVED',{pair:TAG,faces:[FACE]}),K.contactWarningWords('W-CONTACT-P1-CURVED'),'params change no other warning');
 assert.doesNotMatch(JSON.stringify(w),/slave|master|quadrature/i);
});
