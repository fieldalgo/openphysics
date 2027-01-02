// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 16, W-SEPARATED-COARSE: a separated pair the mesh does not part on more than 10 % of its
// area. Every record kind that can have one reads it in values.warnings, and the results say it in words.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
// real records, one per kind (see "about"): the pair ~body3|body6, share 1
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'cad24_separated_coarse_records.json'),'utf8'));
const KINDS=['steady','transient_heat','electric','joule','structural','thermo_structural'];

test('each kind reads with the warning, and as before without it',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs');
 const reader={steady:H.isCadHeatRecord,transient_heat:H.isCadStudyRecord,electric:H.isCadStudyRecord,joule:H.isCadStudyRecord,
  structural:H.isCadStructuralRecord,thermo_structural:H.isCadStructuralRecord};
 for(const k of KINDS){
  const r=R[k];
  assert.deepEqual(r.values.warnings.map(w=>[w.code,w.params]),[['W-SEPARATED-COARSE',{pair:'~body3|body6',share:1}]],k);
  assert.equal(Object.keys(r.values).at(-1),'warnings',`${k}: the last key`);
  assert.equal(reader[k](r),true,k);
  const bare=structuredClone(r);delete bare.values.warnings;
  assert.equal(reader[k](bare),true,`${k} without the warning`);
 }
});

test('a malformed warning is refused, whatever the kind',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs');
 const reader={steady:H.isCadHeatRecord,transient_heat:H.isCadStudyRecord,electric:H.isCadStudyRecord,joule:H.isCadStudyRecord,
  structural:H.isCadStructuralRecord,thermo_structural:H.isCadStructuralRecord};
 for(const k of KINDS){
  const edit=f=>{const r=structuredClone(R[k]);f(r);return reader[k](r);};
  const w=r=>r.values.warnings[0];
  assert.equal(edit(r=>{w(r).params.share=0.1;}),false,`${k}: a share of 0.1 is not above it`);
  assert.equal(edit(r=>{w(r).params.share=1.2;}),false,`${k}: above 1`);
  assert.equal(edit(r=>{w(r).params.share=0.35;}),true,`${k}: a share between`);
  assert.equal(edit(r=>{w(r).params.pair='~body3|body9';}),false,`${k}: a pair not separated`);
  assert.equal(edit(r=>{w(r).params.pair='~body6|body3';}),true,`${k}: the pair in either order`);
  assert.equal(edit(r=>{r.values.warnings.push(structuredClone(w(r)));}),false,`${k}: the same pair twice`);
  assert.equal(edit(r=>{w(r).extra=1;}),false,`${k}: another key`);
  assert.equal(edit(r=>{delete w(r).params.share;}),false,`${k}: without its share`);
  assert.equal(edit(r=>{r.values.warnings=[];}),false,`${k}: an empty list`);
  assert.equal(edit(r=>{const v=r.values,ws=v.warnings;delete v.warnings;r.values={warnings:ws,...v};}),false,`${k}: not the last key`);
  assert.equal(edit(r=>{w(r).code='W-OTHER';}),false,`${k}: another code`);
 }
});

test('the words: the pair, its share with three digits, a smaller mesh size at the touching faces',async()=>{
 const K=await import(root+'workspace-cad-contact.mjs');
 const names={body3:'Block P',body6:'Block Q'};
 let w=K.separatedCoarseWords(R.structural,b=>names[b]);
 assert.equal(w.length,1);
 assert.equal(w[0].en,'The separated pair Block P · Block Q: on 100 % of its touching area the mesh is too coarse to show the two bodies apart, so there they are not apart in this run. Give the touching faces a smaller mesh size and run again.');
 assert.equal(w[0].ko,'분리 쌍 Block P · Block Q: 맞닿은 면적 가운데 100 %에서 메시가 너무 거칠어 두 바디를 떼어 놓지 못하므로, 이 실행에서 그곳의 두 바디는 떨어져 있지 않습니다. 맞닿은 면의 메시 크기를 줄여 다시 실행하세요.');
 const r=structuredClone(R.steady);r.values.warnings[0].params.share=0.1034;
 assert.match(K.separatedCoarseWords(r)[0].en,/^The separated pair body3 · body6: on 10\.3 % of/,'just over the limit is not said as 10 %');
 r.values.warnings[0].params.share=0.105;
 assert.match(K.separatedCoarseWords(r)[0].en,/on 10\.5 % of/);
 r.values.warnings[0].params.share=0.35;
 assert.match(K.separatedCoarseWords(r)[0].en,/on 35 % of/);
 assert.deepEqual(K.separatedCoarseWords({values:{}}),[]);
 assert.deepEqual(K.separatedCoarseWords({values:{warnings:[{code:'W-CONTACT-COARSE',message:'m'}]}}),[],'other warnings are not these');
});

test('a natural-frequency run: the warning after the engine\'s, held to its rule, and said in words of its own',async()=>{
 const M=await import(root+'workspace-cad-modes.mjs');
 const r=R.modes;
 assert.deepEqual(r.values.warnings.map(w=>w.code),['W-P1-LOCKING','W-SEPARATED-COARSE']);
 assert.equal(M.isCadModesRecord(r),true);
 const bare=structuredClone(r);bare.values.warnings.pop();
 assert.equal(M.isCadModesRecord(bare),true,'without it');
 const change=(f)=>{const x=structuredClone(r);f(x.values.warnings);return M.isCadModesRecord(x);};
 assert.equal(change(w=>w.reverse()),false,'before the engine\'s warning');
 assert.equal(change(w=>{w[1].params.share=0.1;}),false,'a tenth or less');
 assert.equal(change(w=>{w[1].params.pair='~body6|body9';}),false,'a pair not separated');
 assert.equal(change(w=>{delete w[1].params;}),false,'no params');
 assert.equal(change(w=>{w.push(structuredClone(w[1]));}),false,'the same pair twice');
 const notes=M.modesResultNotes(r,b=>b==='body3'?'Base':b);
 assert.deepEqual(notes.filter(n=>n.warn&&/^(warning|separated):/.test(n.key)).map(n=>n.key),['warning:W-P1-LOCKING','separated:~body3|body6']);
 const n=notes.find(x=>x.key==='separated:~body3|body6');
 assert.equal(n.en,'The separated pair Base · body6: on 100 % of its touching area the mesh is too coarse to show the two bodies apart, so there they are not apart in this run. Give the touching faces a smaller mesh size and run again.');
 assert.match(n.ko,/^분리 쌍 Base · body6: 맞닿은 면적 가운데 100 %에서 /);
 assert.equal(notes.some(x=>/W-SEPARATED-COARSE/.test(x.en)),false,'not also as a solver warning in English');
});
