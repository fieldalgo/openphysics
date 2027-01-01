// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11 in Studio's screens: the state contact in the list of touching bodies (offered from
// version 17 only, the words of bonded and separated as before), the Undo label of each state, and an entry whose
// bodies do not touch.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let K,S;
test.before(async()=>{K=await import(root+'workspace-cad-contact.mjs');S=await import(root+'workspace-cad-schema.mjs');});

test('contact is offered from version 17, beside bonded and separated with their words as before',()=>{
 assert.equal(K.CONTACT_SINCE,S.CAD_CONTACT_SINCE);
 const v16=K.interfaceStateOptions(16),v17=K.interfaceStateOptions(17);
 assert.deepEqual(v16,[{value:'bonded',en:'bonded: heat passes',ko:'접합: 열이 통함'},{value:'separated',en:'separated: no heat passes',ko:'분리: 열이 통하지 않음'}]);
 assert.deepEqual(v17.slice(0,2),v16);
 assert.deepEqual(v17.map(o=>o.value),['bonded','separated','contact']);
 assert.match(v17[2].en,/^contact: they press, slide and may part; heat passes$/);assert.match(v17[2].ko,/^접촉: /);
 assert.deepEqual(K.interfaceStateOptions(17).map(o=>o.value),S.cadInterfaceStates(17).reduce((a,s)=>a.concat(s),['bonded']),'the schema\'s states and bonded');
});

test('the Undo label says what the state is',()=>{
 assert.deepEqual(K.interfaceLabelWords(['body3','body8'],'contact'),{en:'Put body3 and body8 in contact',ko:'body3·body8 접촉'});
 assert.deepEqual(K.interfaceLabelWords(['body3','body8'],'separated'),{en:'Separate body3 and body8',ko:'body3·body8 분리'});
 assert.deepEqual(K.interfaceLabelWords(['body3','body8'],'bonded'),{en:'Bond body3 and body8',ko:'body3·body8 접합'});
});

test('an entry whose bodies do not touch says its state',()=>{
 assert.equal(K.notTouchingWords('contact').en,'in contact; the bodies do not touch now, so this has no effect.');
 assert.equal(K.notTouchingWords('separated').en,'separated; the bodies do not touch now, so this has no effect.');
 const src=fs.readFileSync(path.join(__dirname,root,'workspace-cad-materials.mjs'),'utf8');
 assert.ok(src.includes('for(const o of interfaceStateOptions(doc.version))choice.add(new Option(word(o.en,o.ko),o.value));'));
});

test('before a run: how each study kind treats the pairs in contact it solves (section 11.4)',()=>{
 const pairs=[['body3','body6']],keys=kind=>K.contactNotes(kind===null?null:{kind},pairs).map(n=>[n.key,n.warn]);
 assert.deepEqual(keys(null),[['contact_heat',false]],'the steady heat run');
 assert.deepEqual(keys('transient_heat'),[['contact_heat',false]]);
 assert.deepEqual(keys('electric'),[['contact_current',false]]);
 assert.deepEqual(keys('joule'),[['contact_current',false]]);
 assert.deepEqual(keys('modes'),[['contact_modes',false]]);
 assert.deepEqual(keys('thermo_structural'),[['contact_kind',true]]);
 assert.deepEqual(keys('structural'),[],'a structural study solves the contact: no note');
 assert.deepEqual(K.contactNotes({kind:'structural',element_order:2},pairs),[],'at second order too: the server solves it');
 assert.deepEqual(keys('sweep'),[],'a sweep\'s note is that of the study it names');
 const heat=K.contactNotes({kind:'transient_heat'},pairs)[0];
 assert.match(heat.en,/^Heat passes across the pair in contact \(body3 · body6\) as across a bonded pair\. The contact's own resistance is not counted/);
 assert.match(heat.ko,/접합 쌍처럼 지나갑니다\. 접촉 자체의 저항은 셈하지 않으므로/);
 assert.match(K.contactNotes({kind:'electric'},pairs)[0].en,/^Current passes across/);
 assert.match(K.contactNotes({kind:'joule'},pairs)[0].en,/^Heat and current pass across/);
 assert.match(K.contactNotes({kind:'modes'},pairs)[0].en,/treat the pair in contact \(body3 · body6\) as separated: .* each side needs its own support/);
 const kindNote=K.contactNotes({kind:'thermo_structural'},pairs)[0];
 assert.match(kindNote.en,/the run is refused: contact is not solved together with heat and stress in this version/);
 assert.match(kindNote.en,/Set the pair to bonded or separated for this study, or leave one of its bodies out under Bodies solved\.$/);
 for(const kind of ['transient_heat','electric','joule','modes','thermo_structural','structural'])
  assert.doesNotMatch(JSON.stringify(K.contactNotes({kind,element_order:2},pairs)),/slave|master|active set|multiplier/i,`${kind}: no solver words`);
});

test('a pair with a body the study leaves out is not named; two pairs are named together; names as the page gives them',()=>{
 const pairs=[['body3','body6'],['body6','body9']];
 assert.deepEqual(K.contactNotes({kind:'thermo_structural',bodies:['body3','body9']},pairs),[],'each pair has a left-out body: it runs');
 const one=K.contactNotes({kind:'thermo_structural',bodies:['body3','body6']},pairs)[0];
 assert.deepEqual(one.pairs,[['body3','body6']]);
 const both=K.contactNotes({kind:'electric'},pairs,b=>`Part ${b}`)[0];
 assert.match(both.en,/^Current passes across the pairs in contact \(Part body3 · Part body6, Part body6 · Part body9\)/);
 assert.deepEqual(K.contactNotes({kind:'electric'},[]),[],'no pair in contact: no note, as before');
});

test('the refusals of section 11.9 in words, each saying what to do, in English and Korean',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=(code,params,doc=null)=>W.cadRefusal({code,params,path:''},doc);
 const move=(bodies,kind,axis,point_mm)=>({bodies,motion:{kind,axis,...point_mm?{point_mm}:{}}});
 const plate={reason:'contact_free',bodies:['body6'],free:[{moves:[move(['body6'],'translation','x')]},{moves:[move(['body6'],'translation','y')]},{moves:[move(['body6'],'rotation','z',[10,5,7.5])]}]};
 let r=R('CAD_STRUCTURE_ANCHOR',plate);
 assert.equal(r.en,'With its supports and the contacts it touches, body6 can still move: moving along x; moving along y; turning about the z axis through (10, 5, 7.5) mm. A contact only pushes: it does not hold bodies against sliding along it, turning on it or moving away from it. Add a support along these motions (a fixed face, a prescribed displacement or a symmetry plane).');
 assert.match(r.ko,/^body6은\(는\) 지지 조건과 서로의 접촉만으로는 아직 움직일 수 있습니다: x 방향 이동; y 방향 이동; \(10, 5, 7\.5\) mm를 지나는 z축 둘레 회전\. .*지지 조건\(고정 면, 변위 지정, 대칭면\)을 더하세요\.$/);
 r=R('CAD_STRUCTURE_ANCHOR',{reason:'contact_free',bodies:['body3','body6'],free:[{moves:[move(['body3'],'translation','z'),move(['body6'],'translation','z')]}]});
 assert.match(r.en,/^With their supports and the contacts between them, body3 and body6 can still move: body3 moving along z together with body6 moving along z\. .* Add a support along this motion/);
 r=R('CAD_STRUCTURE',{reason:'contact_lifts',bodies:['body6'],one_way:true,free:[{moves:[move(['body6'],'translation','z')]}]});
 // an axis without a sense names no motion (the server writes the other form, with its sense)
 assert.match(r.en,/^The load pulls body6 off what holds it\. A contact can only push, so nothing balances this load\. Change the load, or add a support that takes it\.$/);
 assert.match(r.ko,/하중을 바꾸거나, 그것을 받는 지지 조건을 더하세요\.$/);
 // version 17 section 11.6: the other form keeps the sense; a plain motion is named, a mixed one is not
 const lifts=(rotation,translation_mm,extra={},bodies=['body7'])=>R('CAD_STRUCTURE',{reason:'contact_lifts',bodies,one_way:true,free:[{moves:[{bodies,motion:{kind:'other',rotation,translation_mm,...extra}}]}]});
 const tail=' A contact can only push, so nothing balances this load. Change the load, or add a support that takes it.';
 assert.equal(lifts([0,0,0],[0,0,1]).en,'The load pulls body7 off what holds it: upward, along +z.'+tail,'CT8, pulled up');
 assert.match(lifts([0,0,0],[0,0,1]).ko,/^하중이 body7을\(를\) 받치는 곳에서 떼어 놓습니다\(위쪽, \+z 방향\)\. /);
 assert.equal(lifts([0,0,0],[0,0,-1]).en,'The load pulls body7 off what holds it: downward, along −z.'+tail);
 assert.equal(lifts([0,0,0],[-1,0,0]).en,'The load pulls body7 off what holds it: along −x.'+tail,'pulled away from a wall along −x');
 // CT15: a force outside the base tips the T over, a turning about a line along +y (v · ω = 0)
 assert.equal(lifts([0,1,0],[-6.192460317460339,0,9.9047619047619]).en,'The load pulls body7 off what holds it: turning about a line along +y.'+tail);
 // with centroid_mm the line's point nearest the centroid, c + ω × v / |ω|²: CT15's T turns about a line on its top face,
 // which a displacement condition holds in x and y at z = 20 mm
 assert.equal(lifts([0,1,0],[-6.192460317460339,0,9.9047619047619],{centroid_mm:[20.0952380952381,9.999999999999973,13.807539682539653]}).en,
  'The load pulls body7 off what holds it: turning about a line along +y through (30, 10, 20) mm.'+tail);
 assert.match(lifts([0,-2,0],[0,0,4],{centroid_mm:[0,0,0]}).en,/turning about a line along −y through \(-2, 0, 0\) mm\./,'a scaled turning the other way');
 assert.match(lifts([0,1,0],[-6.19,0,9.90]).ko,/\(\+y 방향 선을 축으로 회전\)\. /);
 for(const [w,t,why] of [[[0.2,1,0],[0,0,1],'a turning about no axis'],[[0,1,0],[0,1,0],'a screw: translation along the turning axis'],[[0,0,0],[1,1,0],'a translation along no axis'],[[0,0,0],[0,0,0],'no motion']])
  assert.equal(lifts(w,t).en,'The load pulls body7 off what holds it.'+tail,why);
 const two=R('CAD_STRUCTURE',{reason:'contact_lifts',bodies:['body3','body7'],one_way:true,free:[{moves:[{bodies:['body3'],motion:{kind:'other',rotation:[0,0,0],translation_mm:[0,0,1]}},{bodies:['body7'],motion:{kind:'other',rotation:[0,0,0],translation_mm:[0,0,0.5]}}]}]});
 assert.equal(two.en,'The load pulls body3 and body7 off what holds them: body3 upward, along +z together with body7 upward, along +z.'+tail,'each group by its bodies');
 r=R('CAD_STRUCTURE',{reason:'contact_unfixed',bodies:['body6'],one_way:true,free:[{moves:[move(['body6'],'translation','x')]}]});
 // one way, an axis without a sense names no motion (the server writes the other form, with its sense)
 assert.match(r.en,/^The load is balanced, but body6 can still move one way, away from a contact that only holds it on one side, so where it ends up is not decided\. Add a support along this motion\.$/);
 r=R('CAD_STRUCTURE',{reason:'contact_unfixed',bodies:['body6'],one_way:false,free:[{moves:[move(['body6'],'translation','x')]}]});
 assert.doesNotMatch(r.en,/one way/);
 // one way, the other form keeps the sense away from the contact (CT17's block beside one wall)
 r=R('CAD_STRUCTURE',{reason:'contact_unfixed',bodies:['body12'],one_way:true,free:[{moves:[{bodies:['body12'],motion:{kind:'other',rotation:[0,0,0],translation_mm:[1,0,0],centroid_mm:[15,5,10]}}]}]});
 assert.equal(r.en,'The load is balanced, but body12 can still move one way: along +x, away from a contact that only holds it on one side, so where it ends up is not decided. Add a support along this motion.');
 assert.match(r.ko,/^하중은 평형이지만 body12이\(가\) 아직 한쪽으로 움직일 수 있어\(\+x 방향\) 한쪽만 받치는/);
 r=R('CAD_STRUCTURE',{reason:'contact_unfixed',bodies:['body12'],one_way:true,free:[{moves:[{bodies:['body12'],motion:{kind:'other',rotation:[0,0.3,1],translation_mm:[1,0,0],centroid_mm:[15,5,10]}}]}]});
 assert.equal(r.en,'The load is balanced, but body12 can still move one way, away from a contact that only holds it on one side, so where it ends up is not decided. Add a support along this motion.','a mixed motion is not named');
 assert.match(R('CAD_STRUCTURE',{reason:'contact_settle',iterations:50}).en,/^The solve did not settle where the bodies press on each other after 50 tries\. .*smaller mesh size, and run again\.$/);
 // contact_missed left the contract: its reason now reads as the general contact refusal, with no words of its own
 assert.doesNotMatch(R('CAD_STRUCTURE',{reason:'contact_missed',pair:'~body3|body6',overlap_mm:0.0123}).en,/carried no force/);
 assert.match(R('CAD_STRUCTURE',{reason:'contact_kind',pairs:['~body3|body6']}).en,/^A thermo-structural study cannot solve a pair in contact \(body3 · body6\) in this version: .* or leave one of its bodies out under Bodies solved\.$/);
 r=R('CAD_STRUCTURE',{reason:'contact_memory',unknowns:120000,contact_vertices:4000,need_mb:9000.4,limit_mb:8192,element_order:2});
 assert.match(r.en,/^The contact solve would need about 9,000 MB even without a factor, more than the limit of 8,192 MB \(4,000 vertices on the touching faces, 120,000 unknowns\)\. Nothing was solved\. Use a larger mesh size or first order\.$/);
 assert.match(r.ko,/메시 크기를 키우거나 1차로 푸세요\.$/);
 assert.match(R('CAD_STRUCTURE',{reason:'contact_memory',need_mb:9000,limit_mb:8192,element_order:1}).ko,/메시 크기를 키우세요\.$/);
 // version 17 section 11.10: at order 2 neither the factor nor the solve without one fits; without PyAMG the words name it
 r=R('CAD_STRUCTURE',{reason:'contact_memory',unknowns:1000000,contact_vertices:4000,need_mb:9000,limit_mb:8192,element_order:2});
 assert.match(r.en,/^The contact solve would need about 9,000 MB even without a factor, more than the limit of 8,192 MB \(4,000 vertices on the touching faces, 1,000,000 unknowns\)\. Nothing was solved\. Use a larger mesh size or first order\.$/);
 assert.match(r.ko,/^접촉 풀이에 인수분해 없이도 메모리가 약 9,000 MB/);
 // the server's direct_mb, the factor's count, beside the iteration's
 r=R('CAD_STRUCTURE',{reason:'contact_memory',unknowns:1000000,contact_vertices:4000,need_mb:9000,limit_mb:8192,element_order:2,direct_mb:21000});
 assert.match(r.en,/^The contact solve would need about 9,000 MB even without a factor \(about 21,000 MB factored\), more than the limit of 8,192 MB /);
 assert.match(r.ko,/약 9,000 MB\(인수분해하면 약 21,000 MB\) 필요해/);
 r=R('CAD_STRUCTURE',{reason:'contact_memory',unknowns:1000000,contact_vertices:4000,need_mb:9000,limit_mb:8192,element_order:2,iterative:'unavailable'});
 assert.match(r.en,/^Factoring the contact solve would need about 9,000 MB, more than the limit of 8,192 MB .*needs PyAMG, which is not installed on the server \(pip install pyamg\)\. Nothing was solved\. Install PyAMG, or use a larger mesh size or first order\.$/);
 assert.match(r.ko,/PyAMG가 필요합니다\(pip install pyamg\)/);
 assert.doesNotMatch(R('CAD_STRUCTURE',{reason:'contact_memory',need_mb:9000,limit_mb:8192,element_order:1,iterative:'unavailable'}).en,/PyAMG/,'first order needs no PyAMG');
 // the contact solve stopped itself at the run's time left: how far it got, and what helps
 r=R('CAD_STRUCTURE',{reason:'contact_time',duration_s:1432.6,sets:12,unknowns:301234});
 assert.equal(r.en,'The contact solve of 301,234 unknowns did not finish within the study\'s time limit: it stopped itself after 1,433 s, in its 12th round of finding where the bodies press. Nothing was saved. Use a larger mesh size, fewer bodies in contact, or first order.');
 assert.equal(r.ko,'접촉 풀이(미지수 301,234개)가 스터디의 시간 한도 안에 끝나지 않았습니다: 1,433초 뒤, 바디가 누르는 곳을 찾는 12번째 차례에서 스스로 멈췄습니다. 아무것도 저장하지 않았습니다. 메시 크기를 키우거나, 접촉하는 바디를 줄이거나, 1차로 푸세요.');
 assert.match(R('CAD_STRUCTURE',{reason:'contact_time',duration_s:60,sets:1,unknowns:10}).en,/in its 1st round/);
 assert.match(R('CAD_STRUCTURE',{reason:'contact_time',duration_s:60,sets:22,unknowns:10}).en,/in its 22nd round/);
 assert.match(R('CAD_STRUCTURE',{reason:'contact_time',duration_s:60,sets:13,unknowns:10}).en,/in its 13th round/);
 assert.match(R('CAD_STRUCTURE',{reason:'contact'}).en,/^The contact result failed a check before it was saved .* Nothing was saved\./);
 // contact_not_built left the contract (the server solves contact at both orders): it has no words of its own
 assert.doesNotMatch(R('CAD_STRUCTURE',{reason:'contact_not_built',pairs:['~body3|body6'],element_order:2}).en,/not built yet/);
 // an assembly's bodies by their instance names
 const asm={kind:'assembly',instances:[{id:'inst4',name:'Base'},{id:'inst5',name:'Lid'}]};
 assert.match(R('CAD_STRUCTURE',{reason:'contact_kind',pairs:['~inst4:body3|inst5:body3']},asm).en,/in contact \(Base \(inst4:body3\) · Lid \(inst5:body3\)\)/);
 for(const reason of ['contact_lifts','contact_unfixed','contact_settle','contact_kind','contact_memory','contact_time','contact'])
  assert.doesNotMatch(JSON.stringify(R('CAD_STRUCTURE',{reason,bodies:['body6'],pairs:['~body3|body6'],free:plate.free})),/slave|master|active set|multiplier|Lagrange/i,reason);
 assert.match(R('CAD_STRUCTURE',{reason:'balance',error_rel:1e-3}).en,/^The structural solution failed its force balance/,'other reasons as before');
});

// cad17_contact_record.json: a real cad-structural-v2 record of the server's first-order contact solve: two blocks
// 20 x 10 x 5 mm side by side, the pair in contact, body3 fixed at x = 0, body6 held by two symmetry planes and pushed
// into body3 by 1 MPa on its face at x = 40 mm, so that the contact carries p A = 1 MPa x 50 mm² = 50 N over its whole
// area (h = 4 mm).
const RECORD=JSON.parse(fs.readFileSync(path.join(__dirname,'cad17_contact_record.json'),'utf8'));
const TAG='~body3|body6';

test('the record of a structural run with a pair in contact reads, and its contact keys are held to section 11.8',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs');
 assert.equal(H.isCadStructuralRecord(RECORD),true);
 const c=RECORD.values.contacts[TAG];
 assert.equal(c.slave,'body3');
 assert.ok(Math.abs(c.normal_force_n-50)<1e-9&&Math.abs(c.force_n[0]+50)<1e-9,'p A = 1 MPa x 50 mm²');
 assert.ok(Math.abs(c.area_mm2-50)<1e-9&&Math.abs(c.paired_area_mm2-50)<1e-9);
 assert.deepEqual([c.pressing_vertices,c.vertices],[14,14],'the whole area presses');
 assert.equal(Object.hasOwn(RECORD.values,'warnings'),false,'no warning for this contact');
 const variant=edit=>{const r=structuredClone(RECORD);edit(r);return H.isCadStructuralRecord(r);};
 assert.equal(variant(r=>{r.document.interfaces[0].state='separated';}),false,'contact keys without a pair in contact');
 assert.equal(variant(r=>{r.values.contacts[TAG].slave='body6';}),false,'the pressure is taken on the entry\'s first body');
 assert.equal(variant(r=>{r.values.contacts[TAG].pressing_vertices=15;}),false,'more pressing vertices than vertices');
 assert.equal(variant(r=>{r.values.warnings=[{code:'W-CONTACT-PRESSURE',message:'m'}];}),true,'a warning of section 11.9');
 assert.equal(variant(r=>{r.values.contacts[TAG].normal_force_n=-1;}),false,'a pulling normal force');
 assert.equal(variant(r=>{delete r.values.contact_work_j;}),false,'the contact\'s work kept beside the others');
 assert.equal(variant(r=>{r.values.warnings=[{code:'W-OTHER',message:'x'}];}),false,'a warning of another code');
 assert.equal(variant(r=>{r.values.overlaps={[TAG]:{max_overlap_mm:0}};}),false,'a pair in contact is never in overlaps');
 assert.equal(variant(r=>{delete r.field.contacts;}),false,'the pressure at the vertices');
 assert.equal(variant(r=>{r.surface.contact_pressure_max.value*=2;}),false,'the largest surface pressure is that of its values');
 assert.equal(variant(r=>{delete r.surface.contact_pressure;delete r.surface.contact_pressure_max;}),false,'the pressure on the faces');
 assert.equal(variant(r=>{delete r.values.contacts;delete r.values.contact_work_j;delete r.values.warnings;delete r.field.contacts;
  delete r.surface.contact_pressure;delete r.surface.contact_pressure_max;}),false,'a pair in contact that touches has its keys');
 assert.deepEqual(H.solvedContactTags(RECORD.document,RECORD.document.studies[0],['body3','body6']),[TAG]);
 assert.deepEqual(H.solvedContactTags(RECORD.document,{...RECORD.document.studies[0],kind:'thermo_structural'},['body3','body6']),[],'refused before it solves one');
});

test('the summary, its words and units; the rows, the warnings and the pressure map',async()=>{
 const Y=await import(root+'workspace-cad-summary.mjs'),W=await import(root+'workspace-cad-ko.mjs'),T=await import(root+'workspace-cad-structure-results.mjs');
 const names=Y.cadRecordSummary?Y.cadRecordSummary(RECORD).map(([n])=>n):null;
 if(names){const at=names.indexOf(`contacts/${TAG}/normal_force_n`);
  assert.deepEqual(names.slice(at,at+4),['normal_force_n','area_mm2','max_pressure_pa','max_gap_mm'].map(k=>`contacts/${TAG}/${k}`));}
 assert.deepEqual(['normal_force_n','area_mm2','max_pressure_pa','max_gap_mm'].map(k=>Y.cadSummaryUnit(`contacts/${TAG}/${k}`)),['N','mm²','Pa','mm']);
 assert.equal(Y.cadSummaryUnit('reactions_n/bc1/x'),'N','other names as before');
 assert.deepEqual(W.cadSummaryName(`contacts/${TAG}/normal_force_n`),{en:'body3 · body6: contact normal force',ko:'body3 · body6: 접촉 수직력'});
 assert.deepEqual(K.contactRows(RECORD.values).map(r=>[r.first,r.second,Math.round(r.normal_force_n),r.pressing,r.vertices]),[['body3','body6',50,14,14]]);
 assert.deepEqual(K.contactRows({}),[]);
 for(const code of ['W-CONTACT-COARSE','W-CONTACT-PRESSURE','W-CONTACT-P1-CURVED']){const w=K.contactWarningWords(code);assert.ok(w.en&&w.ko,code);assert.doesNotMatch(w.en+w.ko,/slave|active set|multiplier/i);}
 assert.equal(K.contactWarningWords('W-OTHER'),null);
 assert.equal(K.contactWarningWords('W-CONTACT-MISSED'),null,'left the contract');
 assert.deepEqual(T.structureMaps(RECORD).map(m=>m.key),['von_mises','principal_max','principal_min','displacement','contact_pressure']);
 const surf=T.structureSurface(RECORD,'contact_pressure',0);
 assert.deepEqual([surf.temperature_min.value,surf.temperature_max.unit],[0,'Pa']);
 assert.equal(surf.temperature_max.value,RECORD.surface.contact_pressure_max.value,'from 0 to the largest contact pressure');
 assert.equal(Object.hasOwn(surf,'contact_pressure'),false);
 assert.match(T.structureMapValuesText('contact_pressure').en,/^Colours: the contact pressure on the outer surface\. The touching faces lie between two bodies, so it shows only along their rim; 0 elsewhere\.$/);
 const sep=structuredClone(RECORD);
 assert.deepEqual(T.structureMaps({...sep,surface:(({contact_pressure,contact_pressure_max,...s})=>s)(sep.surface)}).map(m=>m.key),['von_mises','principal_max','principal_min','displacement'],'a record without contact: its maps as before');
});

test('a largest gap at rounding reads as closed (section 11.6: touching up to 1e-9 of the largest displacement)',()=>{
 assert.equal(K.stayedClosed(1.561e-16,4.2e-4),true,'the real record\'s 1.6e-16 mm against 0.42 µm');
 assert.equal(K.stayedClosed(4.2e-13,4.2e-4),true,'exactly at the floor');
 assert.equal(K.stayedClosed(3e-3,4.2e-4),false,'an opened pair');
 assert.equal(K.stayedClosed(0,0),true);
 assert.deepEqual(K.CLOSED_WORDS,{en:'0 (stays closed)',ko:'0 (닫힌 채)'});
});
