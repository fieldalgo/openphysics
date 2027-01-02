// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A named selection that a physics entry's ports list (a driven guide's ordered boundary names) is in use
// (workspace-model3d.mjs selectionUsers): its Delete is refused with the reason, as for any other use, where the engine
// refused the document after it (port_in is not a selection); a selection no port lists is deleted as before.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const driven=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures','model3d-em-acoustics-documents.json'),'utf8')).driven;

test('a selection a port lists is a use, and its Delete is refused with the reason',()=>{
 const d=driven();
 assert.deepEqual(d.physics.guide.ports,['port_in','port_out']);
 assert.deepEqual(M.selectionUsers(d,'port_in'),['physics.guide.ports']);
 assert.equal(M.deleteSelectionProblem(d,'port_in'),'port_in is used by physics.guide.ports; remove that use first.');
 assert.equal(M.deleteSelectionProblem(d,'port_out'),'port_out is used by physics.guide.ports; remove that use first.');
 // with another use too, both are named
 d.geometry.components.guide.selections.both={boundary:{any:['port_in','port_out']}};
 assert.equal(M.deleteSelectionProblem(d,'port_in'),'port_in is used by selection both and physics.guide.ports; remove those uses first.');
});

test('a selection no port lists is not in use, and is deleted as before',()=>{
 const d=driven();d.physics.guide.ports=['port_out'];
 assert.deepEqual(M.selectionUsers(d,'port_in'),[]);
 assert.equal(M.deleteSelectionProblem(d,'port_in'),null);
 const out=M.deleteSelection(d,'port_in');
 assert.deepEqual(Object.keys(out.geometry.components.guide.selections),['port_out']);
 // a physics entry without ports, and ports that are not a list, are no use
 const h=driven();h.physics.guide.ports='port_in';assert.deepEqual(M.selectionUsers(h,'port_in'),[]);
});
