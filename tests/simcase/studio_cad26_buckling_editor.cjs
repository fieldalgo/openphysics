// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 16 (draft): the study kind `buckling` in Studio's reader and editor, its notes before a
// run and the words of its refusals. The band of cad24_separated_coarse_records.json is the model.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const BAND=JSON.parse(fs.readFileSync(path.join(__dirname,'cad24_separated_coarse_records.json'),'utf8')).structural.document;
const study=x=>({id:'study9',name:'Column',kind:'buckling',...x});
const given=o=>Object.fromEntries(Object.entries(o).filter(([,v])=>v!==undefined));
const withStudy=(s,extra={})=>({...structuredClone(BAND),...extra,studies:[s]});

test('the reader: count, element order, bodies, acceleration and mesh in this order; count 1 to 40; version 17',async()=>{
 const S=await import(root+'workspace-cad-schema.mjs');
 const check=(s,extra)=>{try{S.validateCadDocument(withStudy(s,extra));return 'ok';}catch(e){return `${e.code} ${e.path}`;}};
 assert.equal(check(study({count:4,element_order:2})),'ok');
 assert.equal(check(study({count:4,element_order:2,bodies:['body3','body6'],acceleration_m_s2:[0,0,-9.80665],mesh:{h_mm:3}})),'ok');
 assert.equal(check(study({})),'CAD_SCHEMA /studies/0/count');
 assert.equal(check(study({element_order:2,count:4})),'CAD_SCHEMA /studies/0/count');
 assert.equal(check(study({count:2.5})),'CAD_SCHEMA /studies/0/count');
 assert.equal(check(study({count:0})),'CAD_RANGE /studies/0/count');
 assert.equal(check(study({count:41})),'CAD_RANGE /studies/0/count');
 assert.equal(check(study({count:4,element_order:2,element_shape:'curved'})),'CAD_SCHEMA /studies/0/element_shape');
 assert.equal(check(study({count:4,heat:'study1'})),'CAD_SCHEMA /studies/0/heat');
 assert.equal(check(study({count:4,mesh:{h_mm:3},acceleration_m_s2:[0,0,-9.8]})),'CAD_SCHEMA /studies/0/acceleration_m_s2','the acceleration before the mesh');
});

test('a kind change keeps the order, bodies and acceleration between structural and buckling, not the curved edges',async()=>{
 const P=await import(root+'workspace-cad-physics.mjs'),St=await import(root+'workspace-cad-studies.mjs');
 let doc=withStudy({id:'study9',name:'S',kind:'structural',element_order:2,element_shape:'curved',bodies:['body3','body6'],acceleration_m_s2:[0,0,-9.80665]});
 const change=St.changeKind(doc.studies[0],'buckling');
 assert.deepEqual(given(change.set),{kind:'buckling',count:4},'a new buckling study asks for 4 factors');
 doc=P.editStudy(doc,'study9',change.set);
 assert.deepEqual(doc.studies[0],{id:'study9',name:'S',kind:'buckling',count:4,element_order:2,bodies:['body3','body6'],acceleration_m_s2:[0,0,-9.80665]});
 doc=P.editStudy(doc,'study9',{kind:'modes',count:6});
 assert.deepEqual(doc.studies[0],{id:'study9',name:'S',kind:'modes',count:6,element_order:2,bodies:['body3','body6']});
 assert.deepEqual(given(St.changeKind(doc.studies[0],'buckling').set),{kind:'buckling',count:4},'a count of frequencies is not a count of factors');
 assert.equal(St.studyKinds(17).some(([k])=>k==='buckling'),true);
 assert.equal(St.studyKinds(16).some(([k])=>k==='buckling'),false);
 assert.deepEqual(St.studyText({name:'Column',kind:'buckling',count:4,element_order:2}),{en:'Column · Buckling · 4 lowest load factors · second order',ko:'Column · 좌굴 · 가장 낮은 하중 배수 4개 · 2차'});
 assert.deepEqual(St.studyProblem(study({count:41}),0),{code:'CAD_RANGE',path:'/studies/0/count',params:{}});
 const O=await import(root+'workspace-cad-default-order.mjs');
 assert.deepEqual(O.bornOrder(BAND,'buckling'),{element_order:2},'a new study starts at second order');
});

test('before a run: what buckling is, the one factor on every load, and what the run needs',async()=>{
 const B=await import(root+'workspace-cad-buckling.mjs');
 const keys=(doc,s,o)=>B.bucklingNotes(doc,s,o).map(n=>[n.key,!!n.warn]);
 const s=study({count:4,element_order:2});
 assert.deepEqual(keys(BAND,s,{separated:[['body3','body6']]}),[['what',false],['factor',false],['support',true],['symmetry',false],['separated',false]]);
 const notes=B.bucklingNotes(BAND,s);
 assert.match(notes[0].en,/^Buckling: a thin or long part pressed along its length can suddenly bend or wrinkle sideways under a load its material could still carry\./);
 assert.equal(notes[1].en,'The factor multiplies every load of the study together, its weight included: the part buckles when all of them reach that many times their values.');
 assert.match(notes[1].ko,/무게까지 함께 곱해집니다/);
 const bare={...structuredClone(BAND),conditions:BAND.conditions.filter(c=>!['pressure','force'].includes(c.kind))};
 assert.deepEqual(keys(bare,s).map(k=>k[0]).includes('no_load'),true,'no load: refused');
 assert.deepEqual(keys(bare,{...s,acceleration_m_s2:[0,0,-9.80665]}).map(k=>k[0]).includes('no_load'),false,'the weight loads it');
 const noE={...structuredClone(BAND),materials:BAND.materials.map(m=>{const {young_modulus,...rest}=m;return rest;})};
 const p=B.bucklingNotes(noE,s).find(n=>n.key==='properties');
 assert.equal(p.warn,true);assert.equal(p.bodies[0].property,'young_modulus');
 const C=await import(root+'workspace-cad-contact.mjs');
 const c=C.contactNotes(s,[['body3','body6']]);
 assert.deepEqual(c.map(n=>[n.key,n.warn]),[['contact_kind',true]]);
 assert.match(c[0].en,/^This buckling study solves the pair in contact \(body3 · body6\), and the run is refused/);
 assert.deepEqual(C.contactNotes({...s,bodies:['body3','body9']},[['body3','body6']]),[],'a study that leaves out one of the pair runs');
 const E=await import(root+'workspace-cad-element-order.mjs');
 const first=E.orderNotes(BAND,{...s,element_order:undefined},null,null);
 assert.deepEqual(first.map(n=>[n.key,n.warn]),[['bending',true]]);
 assert.match(first[0].en,/load factors come out too high, on the unsafe side/);
 assert.equal(E.orderNotes(BAND,s,null,null).at(-1).key,'straight');
});

test('the refusals of section 16.7 in plain words, English and Korean',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=params=>W.cadRefusal({code:'CAD_STRUCTURE',params,path:''},null);
 assert.match(R({reason:'buckling_no_load'}).en,/^Nothing loads the part in this buckling study: .*add the load the part carries\.$/);
 const none=R({reason:'buckling_none',limit:2e5});
 assert.match(none.en,/^The part does not buckle under these loads: no load factor was found up to 200,000 times the loads, where the stress would reach Young's modulus\. Either the loads pull the part/);
 assert.match(none.ko,/^이 하중에서는 부품이 좌굴하지 않습니다\. 하중의 200,000배\(응력이 영률에 이르는 곳\)까지 하중 배수를 찾지 못했습니다\./);
 assert.equal(R({reason:'buckling_count',count:4,found:2}).en,'Only 2 of the 4 load factors asked for were found. Ask for 2 or fewer.');
 assert.match(R({reason:'buckling'}).en,/accuracy check/);
 assert.match(R({reason:'buckling_memory'}).ko,/메모리/);
 for(const reason of ['buckling_no_load','buckling_none','buckling_count','buckling','buckling_memory'])
  assert.doesNotMatch(JSON.stringify(R({reason})),/eigen|pencil|K_σ|residual|고유값/i,reason);
});
