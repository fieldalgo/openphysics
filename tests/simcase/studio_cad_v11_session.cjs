// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6b session files: a model3d session keeps structural run records (cad-structural-v1)
// beside study and steady runs, and writing then reading it gives back the document and every record
// exactly. The records are the server's examples (tests/simcase/cad_structure_records.json, read by
// isCadStructuralRecord). Studio's results read them too.
const test=require('node:test'),assert=require('node:assert/strict');
const {readFileSync}=require('node:fs'),{join}=require('node:path');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,H,C,T;
test.before(async()=>{S=await import(base+'workspace-model3d-session.mjs');H=await import(base+'workspace-cad-heat-record.mjs');
 C=await import(base+'workspace-cad-schema.mjs');T=await import(base+'workspace-cad-structure-results.mjs');});
const records=JSON.parse(readFileSync(join(__dirname,'cad_structure_records.json'),'utf8')).records;
const studies=JSON.parse(readFileSync(join(__dirname,'cad_study_records.json'),'utf8')).records;

test('a session with structural runs is written and read back exactly',()=>{
 // the overlap example's work and reactions are at rounding level, which the checks of section 10
 // refuse for now (section 14, open item): the reader refuses it, so a session does not hold it
 assert.equal(H.isCadStructuralRecord(records.structural_separated_overlap),false);
 const runs=[records.structural_tension,records.thermo_transient_free,studies.electric];
 for(const r of runs.slice(0,2))assert.equal(H.isCadStructuralRecord(r),true,r.run);
 const doc=C.readCadDocument(records.structural_tension.document);
 const text=S.writeModel3dSession(doc,null,runs),parsed=JSON.parse(text);
 assert.deepEqual(parsed.runs.map(r=>r.result),['cad-structural-v1','cad-structural-v1','cad-electric-v1']);
 const back=S.readModel3dSession(parsed);
 assert.deepEqual(back.document,doc);
 assert.deepEqual(back.runs,runs,'every record comes back exactly');
 assert.equal(S.writeModel3dSession(back.document,null,back.runs),text,'and writes the same text again');
});

test('a broken structural record is refused on writing and on reading, in the existing words',()=>{
 const r=records.structural_tension,doc=C.readCadDocument(r.document);
 const bad={...r,values:{...r.values,load_work_j:'x'}};
 assert.throws(()=>S.writeModel3dSession(doc,null,[bad]),/CAD sessions cannot contain incompatible solver runs\./);
 const parsed=JSON.parse(S.writeModel3dSession(doc,null,[r]));
 parsed.runs[0]={...parsed.runs[0],stress_work_j:1};
 assert.throws(()=>S.readModel3dSession(parsed),/Invalid CAD heat record in Run 1\./);
});

test("Studio's structural results read the structural solve's records",()=>{
 for(const r of Object.values(records)){
  const v=T.structureValues(r),{reactions,loads}=T.forceRows(r);
  assert.deepEqual(reactions.map(x=>x.condition),Object.keys(v.reactions_n),r.run);
  assert.deepEqual(loads.map(x=>x.condition),Object.keys(v.loads_n),r.run);
  for(const x of [...reactions,...loads])assert.ok(x.kind,`${x.condition} has a kind in the record's document`);
  const c=T.structureChecks(r);
  // every record the reader takes passes both checks as Studio reads them; the reader refuses the
  // overlap examples (rigid motions at rounding level, section 14), whose forces and work are tiny
  if(H.isCadStructuralRecord(r))assert.ok(c.balance_rel<=1e-9&&c.work_rel<=1e-9,`${r.run} ${JSON.stringify(c)}`);
  else assert.ok(Math.max(...c.balance_n.map(Math.abs))<1e-9&&Math.abs(c.load_work_j)<1e-12,`${r.run} ${JSON.stringify(c)}`);
  assert.deepEqual(T.structureMaps(r).map(m=>m.key),['von_mises','principal_max','principal_min','displacement',...T.structureHeat(r)?['temperature']:[]]);
  const s=T.structureSurface(r,'von_mises');
  assert.deepEqual([s.temperature_min,s.temperature_max],[r.surface.von_mises_min,r.surface.von_mises_max]);
  assert.ok(T.autoScale(r)>0,'the run moves');
 }
 // the tension work is F² L / (E A) (the records' note): 0.0057142857 J
 const t=T.structureChecks(records.structural_tension);
 assert.ok(Math.abs(t.load_work_j-1000**2*0.02/(7e10*5e-5))<1e-6*t.load_work_j,String(t.load_work_j));
 // a thermo-structural run names the temperature that loads it
 assert.match(T.loadTimeText(records.thermo_transient_free).en,/^Loaded by the temperature of its heat solve at t = .+ \(the end time\)\.$/);
 assert.match(T.loadTimeText(records.thermo_steady_free).en,/steady temperature/);
 assert.equal(T.loadTimeText(records.structural_tension),null);
 const o=T.overlapRows(records.structural_separated_overlap);
 assert.deepEqual(o.map(x=>x.bodies),[['body3','body7']]);
 assert.ok(Math.abs(o[0].max_overlap_mm-0.001)<1e-12);
});
