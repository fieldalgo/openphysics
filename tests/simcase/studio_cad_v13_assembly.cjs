// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 13 (docs/packages/simcase/cad_document_v13.md sections 1, 2, 7 and 10): an
// assembly as Studio's reader takes it. The refusals, alike in the worker, are in
// test_studio_cad_upgrade.py::test_a_version_13_assembly_reads_alike.
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S;
test.before(async()=>{S=await import(root+'workspace-cad-schema.mjs');});
const raw=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8'),current);
// the version 13 fixture as Studio reads it: upgraded to the current version, nothing else changed
const fixture=()=>S.readCadDocument(raw());
const text=doc=>JSON.stringify(doc);

test('an assembly is read as written, and a part document may write its kind',()=>{
 const doc=fixture();
 assert.equal(text(doc),text({...raw(),version:17}),'version 13 upgrades to 17 by its version only');
 assert.equal(text(S.readCadDocument(doc)),text(doc));
 assert.equal(S.CAD_DOCUMENT_VERSION,17);
 const part=S.cadPartDocument(doc,doc.parts[0]);
 assert.deepEqual(Object.keys(part),['format','version','name','unit','next_id','files','workplanes','commands','materials','bodies','interfaces','conditions','studies']);
 assert.equal(part.unit,doc.unit);
 const kinded={format:part.format,version:17,kind:'part',...Object.fromEntries(Object.entries(part).filter(([k])=>!['format','version'].includes(k)))};
 assert.equal(text(S.readCadDocument(kinded)),text(kinded));
});

test('qualified IDs split at the first colon; bodies are listed per instance in order',()=>{
 assert.deepEqual(S.cadQualified('inst4:body3/extrude2/sketch1/end'),['inst4','body3/extrude2/sketch1/end']);
 assert.deepEqual(S.cadQualified('partdef1:body3'),['partdef1','body3']);
 assert.deepEqual(S.cadQualified('body3/extrude2/sketch1/end'),[null,'body3/extrude2/sketch1/end']);
 assert.deepEqual(S.cadQualified(':x'),[null,':x']);
 const doc=fixture();
 assert.deepEqual(S.cadPartBodies(S.cadPartDocument(doc,doc.parts[0])),['body3']);
 assert.deepEqual(S.cadAssemblyBodies(doc),['inst3:body3','inst4:body3','inst5:body3']);
 assert.deepEqual(S.CAD_ASSEMBLY_LIMITS,{instances:64,parts:32,bodies:256});
 assert.equal(S.CAD_INSTANCE_ID_LIMIT,32);
});

test('a sweep point of an assembly writes into its part definition and changes every instance of it',()=>{
 const doc=fixture(),before=text(doc);
 const point=S.cadSweepPoint(doc,'study11',2);
 assert.equal(text(doc),before,'the input is left unchanged');
 assert.equal(point.parts[0].commands[0].constraints.find(c=>c.id==='width').value,25);
 assert.deepEqual(point.parts[1],doc.parts[1]);
 assert.equal(S.cadSweepIsLength(doc,doc.studies[0]),true);
 assert.deepEqual(S.validateCadDocument(point).instances,doc.instances);
});
