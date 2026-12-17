// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7d-2 Studio (cad_stage7d2.md sections 5 and 6): what a run reused and why the rest was
// recomputed, from `measured.reuse`, beside the run's time, and the request of a run with nothing reused.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const base='../../packages/simcase/src/simcase/studio/static/';
const key=c=>c.repeat(64);
const load=(name,k)=>structuredClone(JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records[k]);
const measured=reuse=>({elapsed_s:3,phases:{mesh:1,heat:1},max_rss_mb:512,reuse});
// section 7's PR2: a thermo_structural run whose traction changed: the mesh and heat kept, the structure recomputed
const pr2=()=>({keys:{meshes:[key('a')],units:{heat:key('b'),structure:key('c')},transfers:[]},
 reused:[{stage:'mesh',of:'0',key:key('a'),saved_s:41.2},{stage:'solve',of:'heat',key:key('b'),saved_s:50.3}],
 recomputed:[{stage:'solve',of:'structure',reason:'no_entry'}]});

test('a study record\'s reuse is read through the record reader; a sweep and a malformed one have none',async()=>{
 const U=await import(base+'workspace-cad-reuse.mjs');
 const r=load('cad_study_records.json','electric');
 assert.equal(U.recordReuse(r),null,'a record without measured');
 assert.equal(U.recordReuse({...r,measured:measured(undefined)}),null);
 assert.deepEqual(U.recordReuse({...r,measured:measured(pr2())}),pr2());
 assert.equal(U.recordReuse({...r,measured:measured({...pr2(),extra:1})}),null,'malformed: not shown');
 const pt={elapsed_s:1,phases:{},max_rss_mb:null};
 assert.deepEqual(U.sweepPointReuse({measured:{points:[pt,{...pt,reuse:pr2()}]}}),[null,pr2()]);
});

test('the summary line: reused with their time when computed, nothing reused, a run asked to reuse nothing',async()=>{
 const U=await import(base+'workspace-cad-reuse.mjs');
 assert.equal(U.reuseSummary(null),null);
 assert.deepEqual(U.reuseSummary(pr2()),{en:'Reused 2 stages (took 91.5 s when computed) · recomputed 1 stage',ko:'2단계 재사용 (계산 당시 91.5초) · 1단계 다시 계산'});
 const none={...pr2(),reused:[],recomputed:[{stage:'mesh',of:'0',reason:'no_entry'},{stage:'solve',of:'heat',reason:'no_entry'}]};
 assert.deepEqual(U.reuseSummary(none),{en:'Nothing reused · recomputed 2 stages',ko:'재사용 없음 · 2단계 다시 계산'});
 assert.equal(U.isFreshRun(none),false);
 const fresh={...none,recomputed:none.recomputed.map(e=>({...e,reason:'disabled'}))};
 assert.ok(U.isFreshRun(fresh));
 assert.deepEqual(U.reuseSummary(fresh),{en:'Run with nothing reused, as asked · recomputed 2 stages',ko:'요청대로 재사용 없이 실행 · 2단계 다시 계산'});
 const all={...pr2(),recomputed:[]};
 // section 2: a stage never kept is counted apart, so an unchanged rerun recomputes nothing
 const unchanged={...pr2(),recomputed:[{stage:'solve',of:'structure',reason:'not_kept'}]};
 assert.deepEqual(U.reuseSummary(unchanged),{en:'Reused 2 stages (took 91.5 s when computed) · computed every run: 1',ko:'2단계 재사용 (계산 당시 91.5초) · 매 실행 계산: 1단계'});
 const edited={...pr2(),recomputed:[{stage:'solve',of:'heat',reason:'no_entry'},{stage:'solve',of:'structure',reason:'not_kept'}],reused:[pr2().reused[0]]};
 assert.deepEqual(U.reuseSummary(edited),{en:'Reused 1 stage (took 41.2 s when computed) · recomputed 1 stage · computed every run: 1',ko:'1단계 재사용 (계산 당시 41.2초) · 1단계 다시 계산 · 매 실행 계산: 1단계'});
 // nothing reused and only never-kept stages: the line names them alone
 assert.deepEqual(U.reuseSummary({...pr2(),reused:[],recomputed:[{stage:'solve',of:'heat',reason:'not_kept'}]}),{en:'Nothing reused · computed every run: 1',ko:'재사용 없음 · 매 실행 계산: 1단계'});
 assert.deepEqual(U.reuseSummary(all),{en:'Reused 2 stages (took 91.5 s when computed) · recomputed nothing',ko:'2단계 재사용 (계산 당시 91.5초) · 다시 계산한 것 없음'});
});

test('the rows name each stage from the record, with the reason of each recomputed one in both languages',async()=>{
 const U=await import(base+'workspace-cad-reuse.mjs');
 const r={...load('cad_study_records.json','electric'),measured:measured(pr2())};
 const rows=U.reuseRows(r);
 assert.deepEqual(rows.reused.map(x=>[x.words,x.saved_s]),[[{en:'the run’s mesh',ko:'실행의 메시'},41.2],[{en:'heat solve',ko:'열 풀이'},50.3]]);
 assert.deepEqual(rows.recomputed.map(x=>[x.words,x.reason,x.why]),[[{en:'structure solve',ko:'구조 풀이'},'no_entry',U.REUSE_REASONS.no_entry]]);
 // every reason of section 5 has words in both languages
 assert.deepEqual(Object.keys(U.REUSE_REASONS).sort(),['check_failed','disabled','no_entry','not_kept','upstream']);
 for(const w of Object.values(U.REUSE_REASONS))assert.ok(w.en&&w.ko&&w.en!==w.ko);
 assert.deepEqual(U.REUSE_REASONS.disabled,{en:'the run was asked to reuse nothing',ko:'재사용하지 않도록 요청한 실행'});
 // section 2: the run's last unit and a coupled loop are not_kept in every run; the words do not blame an edit
 assert.match(U.REUSE_REASONS.not_kept.en,/computed in every run/);assert.match(U.REUSE_REASONS.not_kept.ko,/매 실행 계산/);
 assert.doesNotMatch(U.REUSE_REASONS.not_kept.en,/chang|edit/);
 // the coupled loop, a factorization
 assert.deepEqual(U.reuseOfText(r,'solve','coupled'),{en:'coupled loop',ko:'연성 반복'});
 assert.deepEqual(U.reuseRows(r,{...pr2(),reused:[],recomputed:[{stage:'factorization',of:'structure',reason:'not_kept'},{stage:'solve',of:'coupled',reason:'not_kept'}]})
  .recomputed.map(x=>x.words),[{en:'structure factorization',ko:'구조 분해'},{en:'coupled loop solve',ko:'연성 반복 풀이'}]);
});

test('on a run on several meshes, a mesh is named by its parts and a transfer by its field and meshes',async()=>{
 const U=await import(base+'workspace-cad-reuse.mjs');
 const rec=JSON.parse(fs.readFileSync(path.join(__dirname,'data/cad_v15_records/TR4_h1_s1.3.json'),'utf8')).record;
 // TR4: the heat mesh and the structure's own mesh; temperature to the structure, thermoelastic heat back
 assert.deepEqual(U.reuseOfText(rec,'mesh','0'),{en:'the heat mesh',ko:'열 메시'});
 assert.deepEqual(U.reuseOfText(rec,'mesh','1'),{en:'the structure mesh',ko:'구조 메시'});
 assert.deepEqual(U.reuseOfText(rec,'transfer','0'),{en:'temperature, heat mesh → structure mesh (interpolation)',ko:'온도, 열 메시 → 구조 메시(보간)'});
 assert.deepEqual(U.reuseOfText(rec,'transfer','1'),{en:'thermoelastic heat, structure mesh → heat mesh (conservative projection)',ko:'열탄성 발열, 구조 메시 → 열 메시(보존 투영)'});
 assert.deepEqual(U.reuseOfText(rec,'transfer','9'),{en:'transfer 10',ko:'전달 10'},'an index past the record\'s transfers');
 // section 7's PR3: the structure recomputed, everything upstream of it reused
 const pr3={keys:{meshes:[key('a'),key('d')],units:{heat:key('b'),structure:key('c')},transfers:[key('e'),key('f')]},
  reused:[{stage:'mesh',of:'0',key:key('a'),saved_s:3},{stage:'mesh',of:'1',key:key('d'),saved_s:4},{stage:'solve',of:'heat',key:key('b'),saved_s:5},{stage:'transfer',of:'0',key:key('e'),saved_s:0.5}],
  recomputed:[{stage:'solve',of:'structure',reason:'no_entry'},{stage:'factorization',of:'structure',reason:'not_kept'}]};
 assert.deepEqual(U.reuseRows(rec,pr3).reused.map(x=>x.words.en),['the heat mesh','the structure mesh','heat solve','temperature, heat mesh → structure mesh (interpolation)']);
 // a part definition by its name in an assembly's document
 const asm={document:{kind:'assembly',parts:[{id:'bracket',name:'Bracket'}]}};
 assert.deepEqual(U.reuseOfText(asm,'geometry','bracket'),{en:'Bracket',ko:'Bracket'});
 assert.deepEqual(U.reuseOfText(asm,'geometry','gone'),{en:'gone',ko:'gone'});
 assert.deepEqual(U.reuseRows(asm,{...pr2(),reused:[{stage:'geometry',of:'bracket',key:key('g'),saved_s:2}],recomputed:[]}).reused[0].words,{en:'geometry of Bracket',ko:'Bracket 형상'});
});

test('a run asked to reuse nothing sends "reuse": false; an ordinary run\'s request is unchanged',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const bodies=[];
 const post=async(route,body)=>{bodies.push([route,body]);return {run:'r1'};};
 const get=async()=>({status:'done',record:{result:'cad-electric-v2'}});
 const study={id:'s1',kind:'electric'};
 await R.startCadRun({post,get,doc:{version:15},study,settings:{h_mm:2}}).done;
 await R.startCadRun({post,get,doc:{version:15},study,settings:{h_mm:2},reuse:true}).done;
 await R.startCadRun({post,get,doc:{version:15},study,settings:{h_mm:2},reuse:false}).done;
 assert.deepEqual(bodies.map(b=>b[1]),[{doc:{version:15},study:'s1',h_mm:2},{doc:{version:15},study:'s1',h_mm:2},{doc:{version:15},study:'s1',h_mm:2,reuse:false}]);
});

test('records that differ only in their reuse compare as equal',async()=>{
 const M=await import(base+'workspace-cad-summary.mjs');
 const r=load('cad_study_records.json','electric');
 const fresh={...pr2(),reused:[],recomputed:[{stage:'mesh',of:'0',reason:'disabled'},{stage:'solve',of:'electric',reason:'disabled'}]};
 const a={...r,measured:measured(pr2())},b={...r,run:'r2',measured:measured(fresh)};
 assert.equal(M.compareCadRecords(a,b).refused??null,null);
 assert.deepEqual(M.compareCadRecords(a,b).summary,M.compareCadRecords(r,r).summary);
});
