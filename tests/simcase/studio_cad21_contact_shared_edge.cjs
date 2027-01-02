// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md sections 11.4 and 11.9, CAD_STRUCTURE reason contact_shared_edge: a study leaves out a body the
// two bodies of a pair in contact are bonded to, and their meshes stay joined where they meet it.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

test('the refusal names the pair and the left-out body, and the bond to set, in English and Korean',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=(params,doc=null)=>W.cadRefusal({code:'CAD_STRUCTURE',params,path:''},doc);
 // the params the server gave for CT17's one_wall model with the floor (body3) left out of the study's bodies
 const p={reason:'contact_shared_edge',pair:'~body8|body12',bodies:['body8','body12'],left_out:['body3']};
 let r=R(p);
 assert.equal(r.en,'The pair body8 · body12 is in contact, but its two bodies are bonded to body3, which this study leaves out, and their meshes stay joined where they meet it, so the contact cannot be solved. Set a bond between one of the two bodies and body3 to contact or separated. Adding body3 under Bodies solved is not enough where both bodies are bonded to it: the pair would then be inside one group of bonded bodies.');
 assert.equal(r.ko,'접촉 쌍(body8 · body12)의 두 바디는 이 스터디가 빼 놓은 body3에 접합되어 있어, 그 바디와 만나는 곳에서 두 메시가 이어진 채로 남으므로 접촉을 풀 수 없습니다. 두 바디 가운데 하나와 body3 사이의 접합을 접촉이나 분리로 두세요. 두 바디가 모두 그 바디에 접합되어 있으면 body3을(를) 푸는 바디에 더하는 것만으로는 안 됩니다. 그러면 그 쌍이 접합된 바디의 한 그룹 안에 들기 때문입니다.');
 r=R({...p,left_out:['body3','body16']});
 assert.match(r.en,/bonded to body3 and body16, which this study leaves out, and their meshes stay joined where they meet them, .* both bodies are bonded to them:/);
 assert.match(r.ko,/빼 놓은 body3, body16에 접합되어 있어, 그 바디들과 만나는 곳에서/);
 // an assembly's bodies by their instance names
 const asm={kind:'assembly',instances:[{id:'inst4',name:'Base'},{id:'inst5',name:'Lid'},{id:'inst6',name:'Plate'}]};
 r=R({reason:'contact_shared_edge',pair:'~inst4:body3|inst5:body3',bodies:['inst4:body3','inst5:body3'],left_out:['inst6:body3']},asm);
 assert.match(r.en,/^The pair Base \(inst4:body3\) · Lid \(inst5:body3\) is in contact, but its two bodies are bonded to Plate \(inst6:body3\),/);
 assert.doesNotMatch(JSON.stringify(R(p)),/slave|master|node split|active set/i);
 // params.joined (the pairs whose meshes stay joined at the left-out bodies): the pair itself reads as before
 assert.deepEqual(R({...p,joined:[['body8','body12']]}),R(p));
 assert.deepEqual(R({...p,joined:[['body12','body8']]}),R(p),'in either order');
 // an indirect case: a plate S, blocks P and Q, a left-out bar E across both; P and S in contact, Q and S bonded
 r=R({reason:'contact_shared_edge',pair:'~S|P',bodies:['P','S'],joined:[['P','Q']],left_out:['E']});
 assert.equal(r.en,'The pair S · P is in contact, but the meshes of the pair P · Q stay joined where they meet E, which this study leaves out, and that joins the pair\'s two bodies, so the contact cannot be solved. Set the bond between E and one body of that pair to contact or separated. Adding E under Bodies solved is not enough where both bodies of that pair are bonded to it: the pair in contact would then be inside one group of bonded bodies.');
 assert.equal(r.ko,'접촉 쌍(S · P)은 이 스터디가 빼 놓은 E과(와) 만나는 곳에서 메시가 이어진 채로 남는 쌍(P · Q)을 거쳐 두 바디가 이어지므로 접촉을 풀 수 없습니다. E과(와) 그 쌍의 한 바디 사이의 접합을 접촉이나 분리로 두세요. 그 쌍의 두 바디가 모두 그 바디에 접합되어 있으면 E을(를) 푸는 바디에 더하는 것만으로는 안 됩니다. 그러면 그 접촉 쌍이 접합된 바디의 한 그룹 안에 들기 때문입니다.');
 r=R({reason:'contact_shared_edge',pair:'~S|P',bodies:['P','S'],joined:[['P','Q'],['Q','T']],left_out:['E','F']});
 assert.match(r.en,/the meshes of the pairs P · Q, Q · T stay joined where they meet E and F, .* one body of each of those pairs .* bonded to them:/);
});
