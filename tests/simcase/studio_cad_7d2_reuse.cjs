// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7d-2 section 5: a run's measured cost may say what the run reused and what it recomputed, in
// `measured.reuse`; a sweep's points carry their own and the sweep's own measured has none. The readers accept it
// with exactly its keys, and the summary and comparison leave it out with the rest of measured.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let R,M;
test.before(async()=>{
 R=await import(root+'workspace-cad-heat-record.mjs');M=await import(root+'workspace-cad-summary.mjs');
});
const load=(name,key)=>structuredClone(JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records[key]);
const key=c=>c.repeat(64);
/** A reuse of section 5's example: the mesh and heat kept, the structure recomputed. */
const reuse=()=>({keys:{meshes:[key('a')],units:{heat:key('b'),structure:key('c')},transfers:[]},
 reused:[{stage:'mesh',of:'0',key:key('a'),saved_s:41.2},{stage:'solve',of:'heat',key:key('b'),saved_s:50.3}],
 recomputed:[{stage:'solve',of:'structure',reason:'no_entry'}]});
const base={elapsed_s:3,phases:{mesh:1,heat:1},max_rss_mb:512};

test('a study record\'s measured may hold reuse with exactly its keys',()=>{
 const r=load('cad_study_records.json','electric');
 const ok=u=>R.isCadStudyRecord({...r,measured:{...base,reuse:u}});
 assert.ok(R.isCadStudyRecord({...r,measured:base}),'without reuse, as before');
 assert.ok(ok(reuse()));
 assert.ok(R.isCadStudyRecord({...r,measured:{...base,factors:{},reuse:reuse()}}),'beside factors');
 const u=reuse();u.keys.geometry={plate:key('d')};
 assert.ok(ok(u),'a geometry key once the replay keeps geometry');
 const every={...reuse(),reused:[],recomputed:['electric','heat','structure','coupled'].map(of=>({stage:'solve',of,reason:'disabled'}))};
 assert.ok(ok(every),'a run asked to reuse nothing');
 for(const reason of ['disabled','not_kept','check_failed','upstream','no_entry'])
  assert.ok(ok({...reuse(),recomputed:[{stage:'solve',of:'structure',reason}]}),reason);
 assert.ok(ok({...reuse(),recomputed:[{stage:'transfer',of:'12',reason:'upstream'}]}),'a decimal index');
 assert.ok(ok({...reuse(),recomputed:[{stage:'factorization',of:'structure',reason:'not_kept'}]}));
 // the summary and comparison ignore measured
 assert.deepEqual(M.cadRecordSummary({...r,measured:{...base,reuse:reuse()}}),M.cadRecordSummary(r));
 assert.deepEqual(M.compareCadRecords({...r,measured:{...base,reuse:reuse()}},r).summary,M.compareCadRecords(r,r).summary);
});

test('a malformed reuse makes the record unreadable',()=>{
 const r=load('cad_study_records.json','electric');
 const bad=(f,why)=>{const u=reuse();f(u);assert.equal(R.isCadStudyRecord({...r,measured:{...base,reuse:u}}),false,why);};
 bad(u=>{u.extra=1;},'exactly its keys');
 bad(u=>{delete u.recomputed;},'recomputed is required');
 bad(u=>{u.keys.meshes=[];},'at least one mesh');
 bad(u=>{u.keys.meshes=['A'.repeat(64)];},'a key is lower-case hex');
 bad(u=>{u.keys.meshes=[key('a').slice(1)];},'a key is 64 digits');
 bad(u=>{u.keys.units={inst1:key('b')};},'units are physics parts, not assembly parts');
 bad(u=>{delete u.keys.transfers;},'transfers is required, possibly empty');
 bad(u=>{u.keys.geometry={plate:1};},'a geometry key is a key');
 bad(u=>{u.reused[0].stage='replay';},'a known stage');
 bad(u=>{u.reused[0].of=0;},'of is a string');
 bad(u=>{u.reused[0].of='00';},'a mesh index in decimal without a leading zero');
 bad(u=>{u.reused[1].of='inst1';},'a solve names its physics part');
 bad(u=>{u.reused[0].saved_s=-1;},'saved_s at least 0');
 bad(u=>{u.reused[0].saved_s=null;},'saved_s a number');
 bad(u=>{delete u.reused[0].key;},'a reused stage has its key');
 bad(u=>{u.recomputed[0].reason='changed';},'a known reason');
 bad(u=>{u.recomputed[0].key=key('c');},'a recomputed stage has no key');
 bad(u=>{u.recomputed.push({stage:'solve',of:'heat',reason:'upstream'});},'a stage listed once');
 bad(u=>{u.reused=null;},'reused is a list');
});

test('a sweep\'s points carry their own reuse; the sweep\'s own measured has none',()=>{
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v12.md'),'utf8');
 const doc=JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]),e=load('cad_study_records.json','electric');
 const summary=M.cadRecordSummary(e);
 const done=v=>({value:v,status:'done',mesh_key:e.mesh_key,mesh:{nodes:e.mesh.nodes,tetrahedra:e.mesh.tetrahedra},summary});
 const good={result:'cad-sweep-v2',run:'r1',document:doc,study:'study8',settings:{h_mm:10},versions:structuredClone(e.versions),
  values:{parameter:structuredClone(doc.studies[1].parameter),points:[done(10),done(20),done(40),done(80)]}};
 assert.ok(M.isCadSweepRecord(good));
 const point={elapsed_s:1,phases:{electric:1},max_rss_mb:null};
 const sweep=(own,points)=>({...good,measured:{elapsed_s:2,phases:{},max_rss_mb:null,...own,points}});
 assert.ok(M.isCadSweepRecord(sweep({},[point,{...point,reuse:reuse()},point,point])),'a point with reuse');
 assert.equal(M.isCadSweepRecord(sweep({reuse:reuse()},[point,point,point,point])),false,'no reuse on the sweep itself');
 assert.equal(M.isCadSweepRecord(sweep({},[point,{...point,reuse:{...reuse(),extra:1}},point,point])),false,'a point\'s reuse checked');
});
