// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What the screen shows of a body and of a support (stage 13): an assembly's body reads with its instance's name first,
// "left (inst3:body2)", in the Bodies list, the "Bodies shown" choices and the results tables; a support or load of the
// structural results reads by its kind, "fixed (bc9)". The ids stay as they are wherever they are stored, exported or
// matched (data-body, the record, the session file).
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let B;
test.before(async()=>{B=await import(root+'workspace-cad-boundaries.mjs');});
const pair={kind:'assembly',instances:[{id:'inst3',name:'left',part:'partdef2'},{id:'inst5',part:'partdef2'}]};
const src=name=>fs.readFileSync(path.join(__dirname,root,name),'utf8');

test('an assembly body reads with its instance\'s name first, the id after it',()=>{
 assert.equal(B.cadBodyName(pair,'inst3:body2'),'left (inst3:body2)');
 // an instance with no name, or one the assembly no longer has: the id alone
 assert.equal(B.cadBodyName(pair,'inst5:body2'),'inst5:body2');
 assert.equal(B.cadBodyName(pair,'inst9:body1'),'inst9:body1');
 // a part document's body, a body with no instance, or no document at all: the id alone
 assert.equal(B.cadBodyName({version:16,commands:[]},'body3'),'body3');
 assert.equal(B.cadBodyName({version:16,kind:'part'},'inst3:body2'),'inst3:body2');
 assert.equal(B.cadBodyName(pair,'body3'),'body3');
 assert.equal(B.cadBodyName(undefined,'inst3:body2'),'inst3:body2');
});

test('the Bodies list, the touching bodies and the steady heat tables show the name; data-body keeps the id',()=>{
 const m=src('workspace-cad-materials.mjs');
 assert.ok(m.includes("dataset:{body:r.body,missing:r.material?'':'material'}},pick,' ',idText(cadBodyName(doc,r.body)),"));
 assert.ok(m.includes("idText(r.bodies.map(b=>cadBodyName(doc,b)).join(' · '))"));
 assert.ok(m.includes("rows.interfaces.map(r=>[idText(r.bodies.map(b=>cadBodyName(current.record.document??doc,b)).join(' → '))"));
 assert.ok(m.includes("rows.bodies.map(r=>[idText(cadBodyName(current.record.document??doc,r.body))"));
});

test('the study, transient, electric and structural tables and every "Bodies shown" choice show the name',()=>{
 const s=src('workspace-cad-study-results.mjs');
 assert.ok(s.includes("const shown=b=>cadBodyName(record.document,b);"));
 for(const t of ["e.bodies.map(b=>[shown(b.body),","at.bodies.map(b=>[shown(b.body),","Object.entries(h.bodies).map(([b,v])=>[shown(b),"])assert.ok(s.includes(t),t);
 const r=src('workspace-cad-structure-results.mjs');
 assert.ok(r.includes("bodies.map(b=>[shown(b.body),lengthMm("));
 assert.ok(!/o\.bodies\.join/.test(r),'the overlap sentences name the bodies too');
 assert.ok(src('workspace-cad-body-surface.mjs').includes("label.append(tick,' ',cadBodyName(record?.document,b));"));
 assert.ok(src('workspace-cad-heat.mjs').includes("label.append(tick,' ',cadBodyName(r.document,b));"));
 assert.ok(src('workspace-cad-panel.mjs').includes("label.append(tick,' ',cadBodyName(doc,b));"));
 assert.ok(src('workspace-cad-studies.mjs').includes("cadBodyName(doc,b.body)+(b.material?` · ${b.material}`:'')"));
});

test('a support or a load reads by its kind, its id after it; the id alone where the kind is unknown',()=>{
 const r=src('workspace-cad-structure-results.mjs');
 assert.ok(r.includes("const byKind=r=>r.kind?`${kindWord(r.kind)} (${r.condition})`:r.condition;"));
 assert.ok(r.includes("[word('Support','지지'),word('Force','힘')],reactions.map(r=>[byKind(r),forceText(r.n)])"));
 assert.ok(r.includes("loads.map(r=>[byKind(r),forceText(r.n)])"));
});
