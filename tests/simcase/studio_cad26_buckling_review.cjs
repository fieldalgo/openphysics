// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A review of the buckling page (cad_document_v17.md section 17): a refusal of a buckling study names that study and
// does not advise element order 1; a Young's modulus table is said as a buckling study reads it; a factor near 1 and a
// stress near the yield strength do not read as their neighbours by rounding; the residual bound is one named value.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'cad26_buckling_records.json'),'utf8'));
const DOC=R.plain.document;   // one buckling study, study7 (Column)
const withStudies=studies=>({...structuredClone(DOC),studies});

test('contact_kind names the study that refused it',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R_=(doc,opts={})=>W.cadRefusal({code:'CAD_STRUCTURE',params:{reason:'contact_kind',pairs:['~body3|body6']},path:''},doc,opts);
 assert.match(R_(DOC).en,/^A buckling study cannot solve a pair in contact \(body3 · body6\) in this version/);
 assert.match(R_(DOC).ko,/좌굴 스터디는 접촉 쌍/);
 const both=withStudies([...DOC.studies,{id:'study8',name:'Heat',kind:'thermo_structural',reference_kelvin:293.15}]);
 assert.match(R_(both).en,/^This study cannot solve a pair in contact/,'both kinds and no study named: neither is named');
 assert.match(R_(both,{study:'study7'}).en,/^A buckling study/);
 assert.match(R_(both,{study:'study8'}).en,/^A thermo-structural study/);
 assert.match(R_(null).en,/^A thermo-structural study/,'no document: as before buckling');
});

test('a buckling study is not told to use element order 1, and a table is said as it reads it',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R_=(code,params,opts)=>W.cadRefusal({code,params,path:''},DOC,opts);
 for(const [code,params] of [['CAD_MESH_LIMIT',{reason:'unknowns',estimate:900000,limit:800000}],['CAD_RESULT_LIMIT',{reason:'unknowns',values:900000,limit:800000}]]){
  const b=R_(code,params,{study:'study7'}),s=R_(code,params,{});
  assert.doesNotMatch(b.en,/element order 1/,code);assert.doesNotMatch(b.ko,/차수를 1/,code);
  assert.match(b.en,/Use a larger mesh size: a buckling study is solved at second order only\.$/,code);
  assert.match(s.en,/Use a larger mesh size or element order 1\.$/,`${code}: other studies as before`);
 }
 const t=R_('CAD_MATERIAL_RANGE',{reason:'no_temperature',material:'mat10',property:'young_modulus',study:'study7'});
 assert.match(t.en,/buckling study study7 \(Column\) takes no temperature to read it at\. Give the property as one number for this study\.$/);
 assert.doesNotMatch(t.en,/thermo-structural|order 1/);
 const Run=await import(root+'workspace-cad-run.mjs');
 const state=await Run.startCadRun({post:async()=>({ok:false,code:'CAD_RESULT_LIMIT',params:{reason:'unknowns',values:900000,limit:800000}}),get:async()=>({}),
  doc:DOC,study:'study7',settings:{h_mm:5},wait:async()=>{}}).done;
 assert.equal(state.status,'refused');assert.doesNotMatch(state.words.en,/element order 1/,'a run of the study is worded for it');
});

test('numbers near 1 and near the yield strength, and the residual bound',async()=>{
 const B=await import(root+'workspace-cad-buckling.mjs');
 assert.equal(B.factorNumber(0.9996),'0.9996');assert.equal(B.factorNumber(0.99999),'0.99999');
 assert.equal(B.factorNumber(1.0004),'1.0004');assert.equal(B.factorNumber(1),'1');assert.equal(B.factorNumber(103.15),'103');
 assert.match(B.factorMeaning(0.9996).en,/at 0\.9996 times them\.$/);
 assert.deepEqual(B.stressAgainstYield(250.4e6,250e6),['250.4 MPa','250 MPa']);
 assert.deepEqual(B.stressAgainstYield(300e6,250e6),['300 MPa','250 MPa']);
 const near=structuredClone(R.yield);near.values.warnings[0].params.bodies[0].stress_pa=50.04e6;
 assert.match(B.bucklingResultNotes(near).find(n=>n.key==='above_yield').en,/is 50\.04 MPa against 50 MPa/);
 assert.equal(B.BUCKLING_RESIDUAL_LIMIT,1e-6);
 const at=structuredClone(R.plain);at.values.factors[0].relative_residual=B.BUCKLING_RESIDUAL_LIMIT;
 assert.equal(B.isCadBucklingRecord(at),true);
 at.values.factors[0].relative_residual=B.BUCKLING_RESIDUAL_LIMIT*1.01;
 assert.equal(B.isCadBucklingRecord(at),false);
});

test('a load of 0 is no load before a run, as the server counts it',async()=>{
 const B=await import(root+'workspace-cad-buckling.mjs');
 const study=DOC.studies[0];
 const withLoad=c=>({...structuredClone(DOC),conditions:[DOC.conditions[0],{...DOC.conditions[1],...c}]});
 const noLoad=(doc,s=study)=>B.bucklingNotes(doc,s).some(n=>n.key==='no_load');
 assert.equal(noLoad(DOC),false,'1 MPa loads it');
 assert.equal(noLoad(withLoad({pa:0})),true,'a pressure of 0 Pa is none');
 const force=({fx,fy,fz})=>withLoad({kind:'force',pa:undefined,fx,fy,fz});
 assert.equal(noLoad(force({fx:0,fy:0,fz:0})),true,'a force of 0 N is none');
 assert.equal(noLoad(force({fx:0,fy:0,fz:-10})),false,'a force with one component loads it');
 assert.equal(noLoad(withLoad({pa:0}),{...study,acceleration_m_s2:[0,0,0]}),true,'a zero acceleration is none');
 assert.equal(noLoad(withLoad({pa:0}),{...study,acceleration_m_s2:[0,0,-9.80665]}),false,'the weight loads it');
 const note=B.bucklingNotes(withLoad({pa:0}),study).find(n=>n.key==='no_load');
 assert.match(note.en,/no pressure or force other than 0 on them/);assert.match(note.ko,/0이 아닌 압력이나 힘도/);
});

test('the results: one note of what a factor is, the straight-edge note only where a face may be curved, and "may yield" at a held edge',async()=>{
 const B=await import(root+'workspace-cad-buckling.mjs'),M=await import(root+'workspace-cad-materials.mjs');
 const keys=(r,o)=>B.bucklingResultNotes(r,undefined,o).map(n=>n.key);
 // one note says what a factor is, and that the lowest matters
 const f=B.bucklingResultNotes(R.plain).filter(n=>n.key==='factor');
 assert.equal(f.length,1);
 assert.match(f[0].en,/^A load factor multiplies every load of the study together, its weight included: .* The lowest is the one that matters/);
 assert.match(f[0].ko,/가장 낮은 것이 중요하며/);
 // the straight-edge note: shown when curved or unknown, left out when every face of the solved bodies is a plane
 assert.ok(keys(R.plain).includes('straight'));
 assert.ok(keys(R.plain,{curved:true}).includes('straight'));
 assert.ok(!keys(R.plain,{curved:false}).includes('straight'));
 const reply=surfaces=>({bodies:[{id:'body3',face_table:surfaces.map((surface,i)=>({reference:`f${i}`,surface}))}]});
 const current={current:true};
 assert.equal(M.solvedCurved(R.plain,reply(['plane','plane']),current),false);
 assert.equal(M.solvedCurved(R.plain,reply(['plane','cylinder']),current),true);
 assert.equal(M.solvedCurved(R.plain,reply(['plane',undefined]),current),null,'a face of no known kind: not known');
 assert.equal(M.solvedCurved(R.plain,reply(['plane']),{current:false,differs:['geometry']}),null,'an earlier shape: not known');
 assert.equal(M.solvedCurved(R.plain,reply(['plane']),{current:false,differs:['physics']}),false,'the same shape');
 assert.equal(M.solvedCurved(R.plain,null,current),null);
 assert.equal(M.solvedCurved(R.plain,{bodies:[]},current),null,'a solved body the reply does not list');
 // the yield warning: "may yield" where the largest stands at a held edge, "yields" elsewhere
 const y=B.bucklingResultNotes(R.yield).find(n=>n.key==='above_yield');
 assert.match(y.en,/It may yield before it buckles, and the buckling factor is not its strength\. That place is at the edge/);
 assert.match(y.ko,/좌굴하기 전에 항복할 수 있으므로/);
 const free=structuredClone(R.yield);
 for(const w of free.values.warnings)for(const b of w.params?.bodies??[])delete b.held_by;
 const yf=B.bucklingResultNotes(free).find(n=>n.key==='above_yield');
 assert.match(yf.en,/\. It yields before it buckles, and the buckling factor is not its strength\.$/);
 assert.match(yf.ko,/좌굴하기 전에 항복하므로/);
});
