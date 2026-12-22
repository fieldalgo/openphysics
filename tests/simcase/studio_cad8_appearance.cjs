// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 sections 4.1 and 4.3: an import takes the listed solid's name and colour; a file
// replacement keeps them, fills a missing one from the new file and names a difference; a rename or recolour
// moves no geometry; the two refusals of the keys are worded.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let F,S,P,A,T,K,D;
test.before(async()=>{F=await import(root+'workspace-cad-features.mjs');S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
 A=await import(root+'workspace-cad-assembly.mjs');T=await import(root+'workspace-cad-tree.mjs');K=await import(root+'workspace-cad-ko.mjs');D=await import(root+'workspace-cad-document.mjs');});
const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
const solid=(over={})=>({item:1,occurrence:[],names:['Slab'],name:'Slab',faces:6,closed:true,measure:{volume:1000,centroid:[5,5,5]},...over});
const imported=sel=>F.addImport(D.blankCadDocument('m','mm'),{name:'a.step',text,solids:[{item:1,occurrence:[],...sel}]}).doc;

test('addImport writes the name and colour it is given into a version 16 document, and only valid ones',()=>{
 const doc=imported({name:'Slab',appearance:{color:[0.5,0.25,1]}});
 assert.equal(doc.version,16);
 assert.deepEqual(doc.commands.at(-1),{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[],surfaces:'analytic',name:'Slab',appearance:{color:[0.5,0.25,1]}});
 assert.deepEqual(imported({}).commands.at(-1),{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[],surfaces:'analytic'});
 const bad=imported({name:'  ',appearance:{color:[0,0,2]}}).commands.at(-1);
 assert.equal('name' in bad||'appearance' in bad,false,'a blank name and a colour out of range are not written');
});

test('a replacement keeps the import\'s name and colour and names the new file\'s other ones',()=>{
 const doc=imported({name:'Slab',appearance:{color:[0.5,0.25,1]}});
 const out=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:{solids:[solid({color:[0.5,0.25,1]})]},after:{solids:[solid({name:'Lid',color:[1,0,0]})]}}});
 assert.deepEqual(out.commands,doc.commands);
 assert.deepEqual(P.cadOperationNotice(out).appearance,[{import:'import2',name:{kept:'Slab',file:'Lid'},color:{kept:[0.5,0.25,1],file:[1,0,0]}}]);
 // the same name and colour: nothing to say
 const same=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:{solids:[solid({color:[0.5,0.25,1]})]},after:{solids:[solid({color:[0.5,0.25,1]})]}}});
 assert.equal(P.cadOperationNotice(same)?.appearance,undefined);
});

test('an import made before version 16 takes the new file\'s name and colour, and the notice says so',()=>{
 const doc=imported({});
 const out=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:{solids:[solid()]},after:{solids:[solid({name:'',color:[0,0.5,0]})]}}});
 assert.deepEqual(out.commands.at(-1),{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[],surfaces:'analytic',name:'Slab',appearance:{color:[0,0.5,0]}});
 assert.deepEqual(P.cadOperationNotice(out).filled,[{import:'import2',keys:['name','appearance']}]);
 // in an assembly, the part edit's notice carries them
 const asm=A.makeCadAssembly(doc),pid=asm.parts[0].id;
 const res=A.replaceCadPartFile(asm,pid,'file1',{name:'b.step',text:next,listed:{before:{solids:[solid()]},after:{solids:[solid({name:'',color:[0,0.5,0]})]}}});
 assert.deepEqual(P.cadOperationNotice(res).filled,[{import:'import2',keys:['name','appearance']}]);
});

test('renaming or recolouring an import moves no geometry; changing its solid does',()=>{
 const doc=imported({name:'Slab'});
 const edit=f=>({...doc,commands:doc.commands.map(c=>c.op==='import'?f(c):c)});
 assert.equal(T.movesGeometry(doc,edit(c=>({...c,name:'Other',appearance:{color:[1,1,1]}}))),false);
 assert.equal(T.movesGeometry(doc,edit(c=>({...c,item:2}))),true);
});

test('the refusals of the two keys are worded in English and Korean',()=>{
 const doc=imported({name:'Slab'});
 const refusal=over=>{try{S.validateCadDocument({...doc,commands:doc.commands.map(c=>c.op==='import'?{...c,...over}:c)});}catch(e){return K.cadRefusal({code:e.code,params:e.params,path:e.path},doc);}return null;};
 assert.match(refusal({name:' '}).en,/^The import's name must be 1 to 80 characters, not only spaces/);
 assert.match(refusal({name:' '}).ko,/^가져오기 이름은 공백만이 아닌 1~80자여야 합니다/);
 assert.match(refusal({appearance:{color:[0,0,1.5]}}).en,/^Each value of the import's colour must be from 0 to 1/);
 assert.match(refusal({appearance:{colour:[0,0,1]}}).ko,/^가져오기의 표시 설정\(appearance\)은 0~1의 수 세 개로 된/);
});

test('renaming or recolouring an import keeps a saved run current and the mesh shown',async()=>{
 const M=await import(root+'workspace-cad-materials.mjs'),Me=await import(root+'workspace-cad-mesh.mjs');
 const doc=imported({name:'Slab',appearance:{color:[0.5,0.25,1]}});
 const renamed={...doc,commands:doc.commands.map(c=>c.op==='import'?{...c,name:'Lid',appearance:{color:[1,0,0]}}:c)};
 const record={document:doc,settings:{h_mm:2},study:null};
 assert.deepEqual(M.runStatus(record,renamed,{h_mm:2}),{current:true,differs:[]});
 assert.equal(Me.sameApartFromDisplay(doc,renamed),true);
 // another solid is a geometry change: the run is earlier and the mesh is cleared
 const moved={...doc,commands:doc.commands.map(c=>c.op==='import'?{...c,item:2}:c)};
 assert.deepEqual(M.runStatus(record,moved,{h_mm:2}).differs,['geometry']);
 assert.equal(Me.sameApartFromDisplay(doc,moved),false);
});
