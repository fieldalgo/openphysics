// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 section 4.5 (draft): a solid the kernel's check fails is listed with measure_reliable
// false. Studio shows its volume and area as uncertain and uses them nowhere: not in the solid list, and not in
// the measures that confirm a solid when a file is replaced (stage 7c section 1.4).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let D,F;
test.before(async()=>{D=await import(base+'workspace-cad-import-diagnostics.mjs');F=await import(base+'workspace-cad-features.mjs');});
const measure={volume:1000.4,area:700.2,bbox:{min:[0,0,0],max:[20,10,5]},centroid:[10,5,2.5],shells:1,edges:12,vertices:8,faces:6,merged:{faces:6,face_types:{plane:6}}};
const solid=(over={})=>({item:103,occurrence:[],names:[],naming:'de',name:'Body1',closed:true,faces:6,file_faces:6,unit:'mm',measure,validation:null,...over});

test('a solid with an unreliable measure shows no volume or area, says why, and is counted',()=>{
 const d=D.diagnoseReply({ok:true,format:'iges',warnings:[],solids:[solid({measure_reliable:false}),solid({item:203,measure_reliable:true})]});
 const [bad,good]=d.rows;
 assert.deepEqual([bad.reliable,bad.volume_mm3,bad.area_mm2,bad.pickable],[false,null,null,true]);
 assert.deepEqual([good.reliable,good.volume_mm3,good.area_mm2],[true,1000.4,700.2]);
 assert.deepEqual(bad.notes.map(n=>[n.kind,n.severity]),[['measure_unreliable','check']]);
 assert.match(bad.notes[0].ko,/부피와 넓이가 불확실합니다/);
 assert.deepEqual(D.summaryWords(D.diagnosisSummary(d)),{en:'2 solids · 1 can be imported · 1 may not import (it needs a repair not yet tried)',ko:'솔리드 2개 · 가져올 수 있음 1개 · 가져오지 못할 수 있음 1개(아직 해 보지 않은 수리가 필요함)'});
 assert.deepEqual([bad.status,good.status],['uncertain','ok']);
 // a listing without the key (an older worker) is taken as reliable
 assert.equal(D.diagnoseReply({solids:[solid()],warnings:[]}).rows[0].reliable,true);
});

test('an unreliable measure confirms no solid when a file is replaced',()=>{
 const imports=[{op:'import',id:'import2',item:204,occurrence:[0]}];
 const listing=(...rows)=>rows.map(([item,volume,centroid,reliable])=>({item,occurrence:[0],names:['Boxes'],faces:6,measure:{volume,centroid},...(reliable===undefined?{}:{measure_reliable:reliable})}));
 const before=listing([204,1000,[5,5,5]]);
 // two same-named candidates; the one that meets the old measures is taken (stage 7c RC13)
 assert.deepEqual(F.resolveCadFileSolids(imports,before,listing([210,1000,[5,5,5]],[211,1000,[40,5,5]])).remaps,[{import:'import2',from:204,to:210,occurrence:[0]}]);
 // the same, but the meeting candidate's measure is unreliable: nothing confirms it, so both are offered
 const unsure=F.resolveCadFileSolids(imports,before,listing([210,1000,[5,5,5],false],[211,1000,[40,5,5]]));
 assert.deepEqual(unsure.refused,{reason:'item',import:'import2',item:204,occurrence:[0],candidates:[{item:210,occurrence:[0]},{item:211,occurrence:[0]}]});
 // the old solid's own measure unreliable: likewise
 assert.equal(F.resolveCadFileSolids(imports,listing([204,1000,[5,5,5],false]),listing([210,1000,[5,5,5]],[211,1000,[40,5,5]])).refused.reason,'item');
});
