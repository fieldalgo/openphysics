// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 17 section 11.2 (docs/packages/simcase/cad_document_v17.md) in Studio: the interface state
// `contact`. Studio's reader answers every case of cad_v17_contact.json as the fixture says (the worker is held to the
// same cases in test_studio_cad_v17_contact.py). setInterfaceState adds a pair in contact in the order of the bodies'
// features, changes the state of a pair's entry in place and removes it for bonded; `contact` in a version 16 file is
// refused by the reader; undo and redo give back each document as it was. The contact session reports the state
// of a pair's entry, and Studio's heat-record reader expects a pair in contact to be solved as bonded.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const CASES=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v17_contact.json'),'utf8'));
let S,P,H,C;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
 H=await import(root+'workspace-history.mjs');C=await import(root+'workspace-cad-contacts.mjs');
});
const refused=(f,code,where)=>assert.throws(f,e=>e instanceof S.CadDocumentError&&e.code===code&&e.path===where,`${code} at ${where}`);
const doc=interfaces=>({...structuredClone(CASES.base),interfaces:structuredClone(interfaces)});

test('the constant and the states of each grammar',()=>{
 assert.equal(S.CAD_CONTACT_SINCE,17);
 assert.deepEqual(S.cadInterfaceStates(16),['separated']);
 assert.deepEqual(S.cadInterfaceStates(17),['separated','contact']);
});

test('Studio\'s reader answers every case of the shared fixture',()=>{
 for(const c of CASES.reader){
  const d={...doc(c.interfaces),...(c.version?{version:c.version}:{})};
  if(c.expect===null)assert.equal(JSON.stringify(S.readCadDocument(d)),JSON.stringify(d),c.name);
  else refused(()=>S.readCadDocument(d),c.expect.code,c.expect.path);
 }
});

test('setInterfaceState adds, changes in place and removes a pair in contact',()=>{
 const added=P.setInterfaceState(doc([]),'body6','body3','contact');
 assert.deepEqual(added.interfaces,[{bodies:['body3','body6'],state:'contact'}],'in the order of the bodies\' features');
 const written=doc([{bodies:['body6','body3'],state:'separated'}]);
 const changed=P.setInterfaceState(written,'body3','body6','contact');
 assert.deepEqual(changed.interfaces,[{bodies:['body6','body3'],state:'contact'}],'the entry keeps its bodies as written');
 assert.equal(P.setInterfaceState(changed,'body3','body6','contact'),changed,'the same state changes nothing');
 assert.deepEqual(P.setInterfaceState(changed,'body6','body3','separated').interfaces,written.interfaces);
 assert.deepEqual(P.setInterfaceState(changed,'body3','body6','bonded').interfaces,[]);
 assert.deepEqual(written.interfaces,[{bodies:['body6','body3'],state:'separated'}],'the input is left unchanged');
});

test('an unknown state is refused by the operation; contact in a version 16 file by the reader',()=>{
 refused(()=>P.setInterfaceState(doc([]),'body3','body6','sliding'),'CAD_SCHEMA','');
 refused(()=>P.setInterfaceState(doc([]),'body3','body3','contact'),'CAD_SCHEMA','');
 // Studio edits documents of the current version (an opened file is upgraded first), so a version 16 file with
 // contact is refused as it is read, before any operation
 refused(()=>S.readCadDocument({...doc([{bodies:['body3','body6'],state:'contact'}]),version:16}),'CAD_SCHEMA','/interfaces/0/state');
});

test('undo and redo give back each document as it was',()=>{
 const before=doc([{bodies:['body3','body6'],state:'separated'}]);
 const after=P.setInterfaceState(before,'body3','body6','contact');
 const history=new H.EditHistory(before);history.record(after);
 assert.deepEqual(history.undo().interfaces,before.interfaces);
 assert.deepEqual(history.redo().interfaces,after.interfaces);
});

test('the contact session reports the state of a pair\'s entry',()=>{
 const session=C.createCadContactSession();
 const d=doc([{bodies:['body3','body6'],state:'contact'}]);
 session.afterMatch([{tag:'~body3|body6',status:'changed',before:'~body3|body6',after:'~body3|body6'}],d);
 session.refresh(d,null);
 assert.deepEqual(session.flags().map(f=>f.state),['contact']);
});
