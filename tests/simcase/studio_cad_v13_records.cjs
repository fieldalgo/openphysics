// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 13 section 10, "Result versions": the records that hold rates of held faces take new
// result names (cad-steady-heat-v4, cad-transient-heat-v2, cad-electric-v2, cad-joule-v2, cad-structural-v2,
// cad-sweep-v2). Studio's readers take both the new names and the earlier ones in the same shape, and
// summarize and compare a record of an earlier name as one of its new name.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let R,M;
test.before(async()=>{R=await import(root+'workspace-cad-heat-record.mjs');M=await import(root+'workspace-cad-summary.mjs');});
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records;

test('each earlier result name maps to its new one; other names stay',()=>{
 assert.deepEqual(Object.entries(R.CAD_RESULT_UPDATES),[['cad-steady-heat-v3','cad-steady-heat-v4'],['cad-transient-heat-v1','cad-transient-heat-v2'],
  ['cad-electric-v1','cad-electric-v2'],['cad-joule-v1','cad-joule-v2'],['cad-structural-v1','cad-structural-v2'],['cad-sweep-v1','cad-sweep-v2']]);
 for(const name of ['cad-steady-heat-v4','cad-steady-heat-v2','cad-electric-v2','cad-other-v1'])assert.equal(R.cadResultName(name),name);
 assert.deepEqual(R.CAD_STUDY_RESULTS,{transient_heat:'cad-transient-heat-v2',electric:'cad-electric-v2',joule:'cad-joule-v2'});
 assert.equal(R.CAD_STRUCTURE_RESULT,'cad-structural-v2');
 for(const t of ['cad-steady-heat-v1','cad-steady-heat-v2','cad-steady-heat-v3','cad-steady-heat-v4'])assert.ok(R.isCadHeatType(t),t);
 for(const t of ['cad-transient-heat-v1','cad-transient-heat-v2','cad-electric-v1','cad-electric-v2','cad-joule-v1','cad-joule-v2'])assert.ok(R.isCadStudyType(t),t);
 assert.ok(R.isCadStructureType('cad-structural-v1')&&R.isCadStructureType('cad-structural-v2'));
 assert.ok(!R.isCadStudyType('cad-electric-v3')&&!R.isCadStructureType('cad-structural-v4')&&!R.isCadHeatType('cad-steady-heat-v5'));
});

test('a study record reads, summarizes and compares the same under its earlier and its new name',()=>{
 for(const [key,old] of Object.entries(load('cad_study_records.json'))){
  const now={...old,result:R.cadResultName(old.result)};
  assert.notEqual(now.result,old.result,key);
  assert.ok(R.isCadStudyRecord(old),key+' (earlier name)');
  assert.ok(R.isCadStudyRecord(now),key+' (new name)');
  assert.deepEqual(M.cadRecordSummary(now),M.cadRecordSummary(old),key);
  assert.doesNotThrow(()=>M.compareCadRecords(old,now),key+': compared as one kind');
  // the name must still fit the study's kind
  const other=old.result.startsWith('cad-electric')?'cad-joule-v2':'cad-electric-v2';
  assert.equal(R.isCadStudyRecord({...old,result:other}),false,key+' as '+other);
 }
});

test('a structural record reads and summarizes the same under cad-structural-v1 and -v2',()=>{
 for(const [key,old] of Object.entries(load('cad_structure_records.json'))){
  const now={...old,result:'cad-structural-v2'};
  // structural_separated_overlap is refused by design (studio_cad_v11_session.cjs); the new name changes nothing
  assert.equal(R.isCadStructuralRecord(now),R.isCadStructuralRecord(old),key);
  if(R.isCadStructuralRecord(old))assert.deepEqual(M.cadRecordSummary(now),M.cadRecordSummary(old),key);
 }
});
