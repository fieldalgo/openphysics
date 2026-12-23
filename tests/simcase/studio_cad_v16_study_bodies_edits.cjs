// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The edits that take a body out of a study's `bodies` (cad_document_v16.md section 18.1): deleting the feature that
// makes it, a combine that consumes it, a rename, an instance taken out of an assembly, a part edit that no longer
// makes it, and an instance given another part definition. Each drops or renames the entries in the same step; a list
// left empty goes, so the study takes every body again, and the notice says so in words, in English and Korean.
// Undo and redo restore the documents as they were, list included.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const records=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_structure_records.json'),'utf8'));
const pair=JSON.parse(fs.readFileSync(path.join(__dirname,'data','cad_assembly_pair.json'),'utf8'));
let S,P,F,A,K,H;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');F=await import(root+'workspace-cad-features.mjs');
 A=await import(root+'workspace-cad-assembly.mjs');K=await import(root+'workspace-cad-ko.mjs');H=await import(root+'workspace-history.mjs');
});

/** Two boxes, body3 and body7, upgraded to version 16, with a structural study listing `bodies`. */
function twoBoxes(bodies){
 const doc=S.readCadDocument({...structuredClone(records.records.thermo_separated_overlap.document),conditions:[],studies:[]});
 assert.equal(doc.version,16);
 return P.addStudy(doc,{id:'study20',name:'Box',kind:'structural',bodies}).doc;
}
const study=doc=>doc.studies.find(x=>x.id==='study20');

test('deleting the feature that makes a listed body drops it, and an emptied list goes with the notice',()=>{
 const both=F.deleteFeature(twoBoxes(['body3','body7']),'extrude6');
 assert.deepEqual(study(both).bodies,['body3']);
 assert.deepEqual(P.cadOperationNotice(both).studies,[{study:'study20',name:'Box',bodies:['body7'],emptied:false}]);
 const one=F.deleteFeature(twoBoxes(['body7']),'extrude6');
 assert.equal(Object.hasOwn(study(one),'bodies'),false,'the study takes every body again');
 assert.deepEqual(P.cadOperationNotice(one).studies,[{study:'study20',name:'Box',bodies:['body7'],emptied:true}]);
 const words=K.cadStudyBodiesNotice(P.cadOperationNotice(one).studies);
 assert.equal(words.en,'Study Box (study20) now takes every body: the bodies it named are gone (body7).');
 assert.equal(words.ko,'연구 Box (study20)은(는) 이제 모든 바디를 씁니다: 지정했던 바디가 없어졌습니다(body7).');
 assert.equal(K.cadStudyBodiesNotice(P.cadOperationNotice(both).studies).en,'Study Box (study20) no longer names body7, since that body no longer exists.');
});

test('a combine that consumes a listed body drops it; the body it joins stays',()=>{
 const joined=F.addCommands(twoBoxes(['body3','body7']),[{op:'boolean',id:'boolean8',body:'body3',operation:'union',tools:['body7']}]);
 assert.deepEqual(study(joined).bodies,['body3']);
 const only=F.addCommands(twoBoxes(['body7']),[{op:'boolean',id:'boolean8',body:'body3',operation:'union',tools:['body7']}]);
 assert.equal(Object.hasOwn(study(only),'bodies'),false);
 assert.equal(P.cadOperationNotice(only).studies[0].emptied,true);
});

test('a renamed body is renamed in the list, in place, with no notice',()=>{
 const renamed=F.editFeature(twoBoxes(['body3','body7']),'extrude6',{body:'body9'});
 assert.deepEqual(study(renamed).bodies,['body3','body9']);
 assert.equal(P.cadOperationNotice(renamed)?.studies,undefined);
});

test('an edit that leaves every listed body changes no list',()=>{
 const doc=twoBoxes(['body3']);
 const deeper=F.editFeature(doc,'extrude6',{depth:7});
 assert.deepEqual(study(deeper).bodies,['body3']);
 assert.equal(P.cadOperationNotice(deeper)?.studies,undefined);
});

test('undo and redo give back each document as it was, list included',()=>{
 const before=twoBoxes(['body7']),after=F.deleteFeature(before,'extrude6');
 const history=new H.EditHistory(before);history.record(after);
 assert.deepEqual(history.undo().studies,before.studies);
 assert.deepEqual(history.redo().studies,after.studies);
});

/** The two-instance assembly at version 16, with a structural study listing `bodies`. */
function assemblyOf(bodies,free=false){
 const raw=structuredClone(pair);
 if(free){
  // Nothing but the study names inst2, so it may be taken out (section 6 refuses while anything else names it).
  raw.constraints=raw.constraints.filter(c=>c.instance!=='inst2');raw.bodies=raw.bodies.filter(b=>!b.body.startsWith('inst2:'));
  raw.conditions=raw.conditions.filter(c=>!c.faces.some(f=>f.startsWith('inst2:')));
 }
 const doc=S.readCadDocument({...raw,version:16});
 return S.validateCadDocument({...doc,studies:[{id:'study20',name:'Pair',kind:'structural',bodies}]});
}

test('an instance taken out of an assembly leaves the lists that named it',()=>{
 const doc=assemblyOf(['inst1:body3','inst2:body3'],true);
 const out=A.deleteCadInstance(doc,'inst2');
 assert.deepEqual(study(out).bodies,['inst1:body3']);
 assert.deepEqual(P.cadOperationNotice(out).studies,[{study:'study20',name:'Pair',bodies:['inst2:body3'],emptied:false}]);
 const gone=A.deleteCadInstance(assemblyOf(['inst2:body3'],true),'inst2');
 assert.equal(Object.hasOwn(study(gone),'bodies'),false);
 assert.match(K.cadAssemblyNotice(P.cadOperationNotice(gone)).en,/Study Pair \(study20\) now takes every body/);
});

test('an instance given another part definition keeps the entries of a body of the same ID and drops the rest',()=>{
 const doc=assemblyOf(['inst1:body3','inst2:body3']);
 const def=structuredClone(doc.parts[0]);def.id='partdef30';
 const extrude=def.commands.find(c=>c.op==='extrude');extrude.body='body9';
 const two={...doc,parts:[...doc.parts,def],next_id:Math.max(doc.next_id,31)};
 const out=A.replaceCadInstancePart(S.validateCadDocument(two),'inst2','partdef30');
 assert.deepEqual(study(out).bodies,['inst1:body3']);
 assert.deepEqual(P.cadOperationNotice(out).studies,[{study:'study20',name:'Pair',bodies:['inst2:body3'],emptied:false}]);
});

test('a part edit that no longer makes a listed body drops it on every instance',()=>{
 const doc=assemblyOf(['inst1:body3','inst2:body3']);
 const part=doc.parts[0].id,extrude=doc.parts[0].commands.find(c=>c.op==='extrude').id;
 const out=A.editCadPart(doc,part,d=>F.editFeature(d,extrude,{body:'body9'}));
 assert.equal(Object.hasOwn(study(out),'bodies'),false);
 assert.deepEqual(P.cadOperationNotice(out).studies,[{study:'study20',name:'Pair',bodies:['inst1:body3','inst2:body3'],emptied:true}]);
});

test('the notice words for several bodies, and none when no study lost an entry',()=>{
 const words=K.cadStudyBodiesNotice([{study:'study20',name:'Box',bodies:['inst1:body3','inst2:body3'],emptied:false}]);
 assert.equal(words.en,'Study Box (study20) no longer names inst1:body3, inst2:body3, since those bodies no longer exist.');
 assert.equal(words.ko,'연구 Box (study20)은(는) 더 이상 inst1:body3, inst2:body3을(를) 지정하지 않습니다. 그 바디가 더 이상 없기 때문입니다.');
 assert.equal(K.cadStudyBodiesNotice([]),null);
});
