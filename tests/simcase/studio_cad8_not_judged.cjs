// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A closed solid the listing had no time to judge (version 16 sections 4.4 and 4.9: `"judged": false`, acceptable
// null, no hand-over keys): the row says it was not judged and that accepting it lets the import judge it. A solid the
// listing judged carries no key and no such note, whatever it fails. The reply is the server's listing of
// box_vertex_off.step (cad8_step_issues_replies.json), with the key added as the worker writes it.
const test=require('node:test'),assert=require('node:assert/strict');
const R=require('./cad8_step_issues_replies.json').replies;
const base='../../packages/simcase/src/simcase/studio/static/';
let D;
test.before(async()=>{D=await import(base+'workspace-cad-import-diagnostics.mjs');});

test('judged false: the row says so, with what accepting it does; acceptable stays null',()=>{
 const reply={...R.box_vertex_off,solids:[{...R.box_vertex_off.solids[0],acceptable:null,judged:false}]};
 const [row]=D.diagnoseReply(reply).rows;
 assert.equal(row.judged,false);
 assert.equal(row.acceptable,null);
 assert.equal(row.status,'uncertain');
 const note=row.notes.find(n=>n.kind==='not_judged');
 assert.equal(note.en,'The listing had no time to judge whether this solid can be repaired or accepted as read (a large file). Accepting it below lets the import judge it: it is imported if it is acceptable, and refused with the reason if not.');
 assert.match(note.ko,/^목록이 시간이 없어 이 솔리드를 수리하거나 읽은 그대로 받아들일 수 있는지 판정하지 못했습니다/);
});

test('a judged solid (no key) has no such note; an open solid ignores the key',()=>{
 const [plain]=D.diagnoseReply(R.box_vertex_off).rows;
 assert.equal(plain.judged,null);
 assert.ok(!plain.notes.some(n=>n.kind==='not_judged'));
 const open={...R.box_missing_face,solids:[{...R.box_missing_face.solids[0],judged:false}]};
 assert.equal(D.diagnoseReply(open).rows[0].judged,null);
});
