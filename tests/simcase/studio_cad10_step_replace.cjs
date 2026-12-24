// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Replacing the STEP file of an assembly built from it (cad_document_v16.md section 4.3), on the worker's listings of
// IA1's file and of the replacing files of IA9 and IA18-IA21 (cad10_step_replace_listings.json): an instance the user
// did not move takes the new file's placement (IA18), also when moved and moved back (IA19); one moved, or freed of its
// fixed constraint, keeps its own and is named (IA20), also after a change of the document's unit (IA21); an instance
// whose occurrence vanished keeps its placement, and a product renamed is still found (IA9). One notice, one document.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const L=JSON.parse(fs.readFileSync(path.join(__dirname,'cad10_step_replace_listings.json'),'utf8')).listings;
const ia1Text=fs.readFileSync(path.join(__dirname,'data','cad_step','stage10','ia1_two_levels.step'),'utf8');
let B,A,S,P,D;
test.before(async()=>{
 B=await import(root+'workspace-cad-step-assembly.mjs');A=await import(root+'workspace-cad-assembly.mjs');S=await import(root+'workspace-cad-schema.mjs');
 P=await import(root+'workspace-cad-physics.mjs');D=await import(root+'workspace-cad-document.mjs');
});
const ia1=()=>B.buildStepAssembly('ia1_two_levels.step',ia1Text,L['ia1_two_levels.step']);
const named=(doc,name)=>doc.instances.find(x=>x.name===name);
const moved=(doc,name,placement)=>S.validateCadDocument({...doc,instances:doc.instances.map(x=>x.name===name?(({placement:_,...r})=>({...r,...(placement?{placement}:{})}))(x):x)});
const replace=(doc,to)=>A.replaceCadAssemblyFile(doc,doc.files[0].id,{name:to,text:`${to}: the replacing text`,listed:{before:L['ia1_two_levels.step'],after:L[to]}});
const close=(a,b,tol=1e-12)=>a.length===b.length&&a.every((x,i)=>Math.abs(x-b[i])<=tol);

test('IA18: an instance the user did not move takes the new file\'s placement; the notice names none',()=>{
 const doc=ia1(),next=replace(doc,'ia1_replaced.step');
 assert.deepEqual(named(next,'pin_a').placement.translation,[65,0,0]);
 assert.deepEqual(named(next,'pin_b').placement.translation,[65,0,25]);
 assert.deepEqual(named(next,'block_1').placement.translation,[0,0,45]);
 assert.deepEqual(named(next,'pin_a').placement.rotation,named(doc,'pin_a').placement.rotation);
 assert.equal(P.cadOperationNotice(next)?.moved,undefined);
 assert.equal(next.files[0].text,'ia1_replaced.step: the replacing text');assert.equal(next.files[0].id,doc.files[0].id);
 assert.deepEqual(next.instances.map(x=>x.source),doc.instances.map(x=>x.source),'the same paths');
});

test('IA19: moved and moved back, by a translation or by a turn about (1, 1, 1), counts as not moved',()=>{
 const doc=ia1();
 const a=moved(moved(doc,'block_1',{translation:[5,0,40]}),'block_1',{translation:[5-5,0,40]});
 assert.deepEqual(named(replace(a,'ia1_replaced.step'),'block_1').placement.translation,[0,0,45]);
 // 30 degrees about (1, 1, 1)/sqrt(3) and back composes to the identity exactly here; a turn left a few units in the last
 // place off it (1e-11 degrees about that axis: matrix entries about 2e-13 off) still counts as not moved
 const S3=Math.sqrt(1/3),back={translation:[0,0,40],rotation:{axis:[S3,S3,S3],angle:1e-11}};
 const b=moved(doc,'block_1',back),next=replace(b,'ia1_replaced.step');
 assert.deepEqual(named(next,'block_1').placement,{translation:[0,0,45]});
 assert.equal(P.cadOperationNotice(next)?.moved,undefined);
});

test('IA20: a moved instance and one whose fixed constraint was removed keep their placements and are named',()=>{
 let doc=moved(ia1(),'block_1',{translation:[0,0,70]});
 const pinB=named(doc,'pin_b').id;
 doc=S.validateCadDocument({...doc,constraints:doc.constraints.filter(c=>!(c.kind==='fixed'&&c.instance===pinB))});
 const next=replace(doc,'ia1_replaced.step');
 assert.deepEqual(named(next,'block_1').placement.translation,[0,0,70]);
 assert.deepEqual(named(next,'pin_b').placement.translation,[60,0,25]);
 assert.deepEqual(named(next,'pin_a').placement.translation,[65,0,0]);
 assert.deepEqual(P.cadOperationNotice(next).moved,[pinB,named(doc,'block_1').id],'in instance order');
});

test('IA21: after the unit changed to inches, the unmoved pins take the new placements divided once; block_1 moved keeps its own',()=>{
 let doc=D.changeCadUnit(ia1(),'in');
 assert.ok(close(named(doc,'pin_a').placement.translation,[2.362204724409449,0,0]));
 doc=moved(doc,'block_1',{translation:[0,0,2]});
 const next=replace(doc,'ia1_replaced.step');
 assert.deepEqual(named(next,'pin_a').placement.translation,[65/25.4,0,0]);
 assert.equal(named(next,'pin_a').placement.translation[0],2.5590551181102366);
 assert.deepEqual(named(next,'pin_b').placement.translation,[65/25.4,0,25/25.4]);
 assert.deepEqual(named(next,'block_1').placement.translation,[0,0,2]);
 assert.deepEqual(P.cadOperationNotice(next).moved,[named(doc,'block_1').id]);
});

test('IA9: an occurrence removed keeps its instance where it was, without a source; a renamed product is still found',()=>{
 const doc=ia1(),next=replace(doc,'ia9_replaced.step'),notice=P.cadOperationNotice(next);
 const pinB=named(next,'pin_b');
 assert.deepEqual(notice.vanished,[pinB.id]);
 assert.equal(Object.hasOwn(pinB,'source'),false);assert.deepEqual(pinB.placement,named(doc,'pin_b').placement);
 assert.deepEqual(named(next,'block_1').source.occurrence,[0,1]);assert.deepEqual(named(next,'pin_a').source.occurrence,[0,0,0]);
 // the new text numbers the solids anew: the unplaced imports read the product's solid at its first occurrence
 const brick=next.parts.find(p=>p.name==='block').commands[0];
 assert.equal(brick.item,L['ia9_replaced.step'].tree.products[1].items[0]);assert.equal(brick.unplaced,true);
 assert.deepEqual(notice.remapped.map(r=>r.import).length,2);
 assert.equal(notice.kept_files,undefined,'no product vanished');
});

test('a product the new file no longer has keeps the old text as its own file; the same text changes nothing',()=>{
 const doc=ia1();
 const gone={tree:{products:[L['ia9_replaced.step'].tree.products[0]],occurrences:[L['ia9_replaced.step'].tree.occurrences[0]]},
  solids:L['ia9_replaced.step'].solids.filter(s=>s.occurrence.length===3)};
 const next=A.replaceCadAssemblyFile(doc,doc.files[0].id,{name:'pins.step',text:'pins only',listed:{before:L['ia1_two_levels.step'],after:gone}});
 const block=next.parts.find(p=>p.name==='block');
 assert.equal(block.files.length,1);assert.equal(block.files[0].text,ia1Text);
 assert.ok(block.commands.every(c=>c.file===block.files[0].id));
 assert.deepEqual(P.cadOperationNotice(next).kept_files,[{part:block.id,file:block.files[0].id}]);
 assert.deepEqual(P.cadOperationNotice(next).vanished,[named(doc,'pin_b').id,named(doc,'block_1').id],'the pins file has pin_a only');
 assert.equal(A.replaceCadAssemblyFile(doc,doc.files[0].id,{name:doc.files[0].name,text:ia1Text,listed:null}),doc);
});

test('the notice in words: instances kept, instances the file no longer places, a part kept with the old text',async()=>{
 const I=await import(root+'workspace-cad-import.mjs');
 const doc={instances:[{id:'inst4',name:'pin_a'},{id:'inst6',name:'pin_b'},{id:'inst8'}],parts:[{id:'partdef3',name:'block'}]};
 const lines=I.assemblyReplaceLines({moved:['inst6','inst8'],vanished:['inst4'],kept_files:[{part:'partdef3',file:'file20'}]},doc);
 assert.deepEqual(lines.map(l=>l.key),['moved','vanished','kept_file']);
 assert.equal(lines[0].en,'Kept where you placed them, not moved to the new file\'s positions: pin_b (inst6), inst8 (moved, or held by mates instead of a fixed constraint).');
 assert.equal(lines[1].en,'The new file no longer places pin_a (inst4): kept where they were, with their part, and no longer linked to the file.');
 assert.equal(lines[2].en,'The new file no longer has the part of block (partdef3): it keeps the old file\'s text as its own file file20. Delete it and its instances to drop that text.');
 for(const l of lines)assert.match(l.ko,/[가-힣]/);
 assert.deepEqual(I.assemblyReplaceLines(null,doc),[]);
});
