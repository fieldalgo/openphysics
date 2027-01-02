// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 17.7: Studio reads a buckling record, words its factors, warnings and the place of its
// largest stress, writes its summary, offers its exports, keeps it in a session and in a recovery save without its maps.
// The records are real (see "about" in cad26_buckling_records.json).
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'cad26_buckling_records.json'),'utf8'));
let B;
test.before(async()=>{B=await import(root+'workspace-cad-buckling.mjs');});
const with_=(r,f)=>{const x=structuredClone(r);f(x);return x;};

test('the three records read, with and without their maps, and malformed ones do not',()=>{
 for(const k of ['plain','below','yield'])assert.equal(B.isCadBucklingRecord(R[k]),true,k);
 assert.equal(R.plain.maps,'kept');assert.equal(R.below.maps,'not kept');
 const p=R.plain;
 const refused={
  'a factor below the one before':x=>{x.values.factors[1].load_factor=x.values.factors[0].load_factor/2;},
  'a residual above 10^-6':x=>{x.values.factors[0].relative_residual=2e-6;},
  'one factor too few':x=>{x.values.factors.pop();},
  'a key of the entry missing':x=>{delete x.values.factors[0].stress_at_factor_pa;},
  'element order 1':x=>{x.document.studies[0].element_order=1;},
  'values out of order':x=>{const {factors,bodies,prestress}=x.values;x.values={bodies,factors,prestress};},
  'a shape too short':x=>{x.field.buckling_shapes[0]=x.field.buckling_shapes[0].slice(0,-8);},
  'one surface shape too few':x=>{x.surface.buckling_shapes.pop();},
  'the field keys out of order':x=>{const {buckling_shapes,...f}=x.field;x.field={...f,buckling_shapes};},
  'a first factor below 1 without its warning':x=>{for(const f of x.values.factors){f.load_factor/=1000;}},
  'a yield strength of 0':x=>{x.values.bodies.body3.yield_strength_pa=0;},
 };
 for(const [why,f] of Object.entries(refused))assert.equal(B.isCadBucklingRecord(with_(p,f)),false,why);
 assert.equal(B.isCadBucklingRecord(with_(R.below,x=>{x.values.warnings[0].params.factor=0.5;})),false,'the warning\'s factor is not the first');
 assert.equal(B.isCadBucklingRecord(with_(R.yield,x=>{x.values.warnings[0].params.bodies[0].body='body9';})),false,'a body the record does not solve');
 assert.equal(B.isCadBucklingRecord(with_(R.yield,x=>{x.values.warnings[0].params.bodies[0].stress_pa=1e6;})),false,'a stress below the yield strength');
 assert.equal(B.isCadBucklingRecord(with_(R.yield,x=>{delete x.values.warnings[0].params.bodies[0].held_by;})),true,'held_by is optional');
 assert.equal(B.isCadBucklingRecord(with_(R.yield,x=>{x.values.warnings[0].params.bodies[0].held_by=[];})),false,'an empty held_by');
});

test('each factor in plain words, the stress beside it, and the notes under the table',()=>{
 const rows=B.bucklingRows(R.plain);
 assert.deepEqual(rows.map(r=>B.factorNumber(r.factor)),['103','410','917']);
 assert.deepEqual(B.factorMeaning(rows[0].factor),{en:'Buckles at 103 times the loads given.',ko:'주어진 하중의 103배에서 좌굴합니다.'});
 assert.equal(B.factorMeaning(R.below.values.factors[0].load_factor).en,'Buckles under the loads given, at 0.103 times them.');
 assert.equal(B.stressWords(rows[0].stress_pa),'106 MPa');
 const keys=r=>B.bucklingResultNotes(r).map(n=>n.key+(n.warn?'!':''));
 assert.deepEqual(keys(R.plain),['factor','stress_place','straight']);
 assert.deepEqual(keys(R.below),['factor','below_load!','stress_place','straight']);
 assert.deepEqual(keys(R.yield),['factor','above_yield!','straight']);
 const place=B.bucklingResultNotes(R.plain,b=>b==='body3'?'Column':b).find(n=>n.key==='stress_place');
 assert.match(place.en,/^The stress beside each factor is the largest in the part at that load \(Column: near \(10, 0, 9\.624\) mm, at the edge of the face that bc11 holds\)\. At a held edge it may have no final value/);
 const y=B.bucklingResultNotes(R.yield).find(n=>n.key==='above_yield');
 assert.match(y.en,/^At the first buckling load body3 is stressed above its material's yield strength: .* is 106 MPa against 50 MPa, near \(10, 0, 9\.624\) mm\. It may yield before it buckles, and the buckling factor is not its strength\. That place is at the edge of the face that bc11 holds/);
 assert.match(y.ko,/항복 강도를 넘습니다/);
 const below=B.bucklingResultNotes(R.below).find(n=>n.key==='below_load');
 assert.match(below.en,/^The part buckles under less than the loads given: the first factor is 0\.103/);
 for(const r of [R.plain,R.below,R.yield])for(const n of B.bucklingResultNotes(r))assert.doesNotMatch(n.en+n.ko,/eigen|K_σ|pencil|고유값/i,n.key);
 assert.equal(B.bucklingCsv(R.plain).split('\r\n')[0],'factor,load_factor,stress_at_factor_pa,relative_residual');
});

test('summary, exports, session, recovery and the prestress as a structural view',async()=>{
 const Sm=await import(root+'workspace-cad-summary.mjs'),E=await import(root+'workspace-cad-export.mjs'),Run=await import(root+'workspace-cad-run.mjs');
 const Rec=await import(root+'workspace-model3d-recovery.mjs'),Ses=await import(root+'workspace-model3d-session.mjs'),V=await import(root+'workspace-cad-buckling-view.mjs');
 assert.deepEqual(Sm.cadRecordSummary(R.plain).map(x=>x[0]),['element_order','factor_1','factor_2','factor_3','stress_at_factor_1_pa']);
 assert.equal(Sm.cadRecordSummary(R.plain)[1][1],R.plain.values.factors[0].load_factor);
 assert.deepEqual(E.exportChoices(R.plain).map(c=>c.key),['summary','msh','vtu','bundle']);
 assert.match(E.exportChoices(R.plain).find(c=>c.key==='vtu').en,/^Buckling shapes/);
 assert.deepEqual(E.exportChoices(R.below).map(c=>c.key),['summary','bundle']);
 assert.equal(Run.isStudyRecord(R.plain,{kind:'buckling'}),true);
 const kept=Rec.valuesOnlyRecord(R.plain);
 assert.equal(kept.maps,'not kept');assert.equal(B.isCadBucklingRecord(kept),true);
 const read=Ses.readModel3dSession({format:'openphysics-studio-session',version:2,application:'model3d',document:R.plain.document,runs:[R.plain,R.below]});
 assert.equal(read.runs.length,2);
 const p=V.prestressRecord(R.plain);
 assert.equal(p.result,'cad-structural-v2');assert.deepEqual(p.values,R.plain.values.prestress);
 assert.equal(Object.hasOwn(p.field,'buckling_shapes')||Object.hasOwn(p.surface,'buckling_shapes'),false);
 assert.equal(V.shapesAsModes(R.plain).surface.mode_shapes,R.plain.surface.buckling_shapes);
 const W=await import(root+'workspace-cad-ko.mjs');
 assert.deepEqual(W.cadSummaryName('factor_2'),{en:'Buckling load factor 2',ko:'좌굴 하중 배수 2'});
});
