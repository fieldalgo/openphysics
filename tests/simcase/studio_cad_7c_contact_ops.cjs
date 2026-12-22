// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7c (docs/packages/simcase/cad_stage7c.md sections 1.4 to 1.6): replaceCadFile, the contact
// matching in the edit's own history entry (applyCadEdit's finish, runCadEdit's contacts), the session's
// flags and the warning before a run, and the record's optional unconfirmed_contacts.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

// ---- replaceCadFile (section 1.4) -------------------------------------------------------------------------
/** A --step-list reply's solids: [item, names, faces, volume, centroid]. */
const listing=(...solids)=>({ok:true,solids:solids.map(([item,names,faces,volume,centroid,occurrence=[]])=>({item,occurrence,names,faces,measure:{volume,centroid}}))});
const SAME=listing([1,['Slab'],6,1000,[5,5,5]]);
test('replaceCadFile: the entry keeps its ID and imports; name, sha256, bytes and text change',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n';
 const doc=S.readCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
 const next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:next}),e=>e.code==='CAD_SCHEMA','a file that imports read needs both lists');
 const out=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:SAME,after:SAME}});
 assert.deepEqual(out.files,[{id:'file1',name:'b.step',...S.fileDigest(next),text:next}]);
 // version 16 section 4.3: an import without a name (made before version 16) takes the new file's part name
 assert.deepEqual(out.commands,doc.commands.map(c=>({...c,surfaces:'analytic',name:'Slab'})));assert.equal(out.next_id,doc.next_id);
 assert.equal(F.replaceCadFile(doc,'file1',{name:'a.step',text}),doc,'the same text and name: unchanged');
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:'bad\u0001'}),e=>e.code==='CAD_IMPORT'&&e.params.reason==='encoding');
 assert.throws(()=>F.replaceCadFile(doc,'file9',{name:'b.step',text}),e=>e.code==='CAD_ID_UNKNOWN'&&e.params.file==='file9');
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:'x'.repeat(10485761)}),e=>e.code==='CAD_IMPORT'&&e.params.reason==='size');
});

test('replaceCadFile in an assembly goes through editCadPart; the file ID is the part definition\'s own',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs'),A=await import(root+'workspace-cad-assembly.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const part=S.readCadDocument({format:'openphysics-cad',version:13,name:'Slab',unit:'mm',next_id:5,files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
 const doc=A.makeCadAssembly(part);
 const pid=doc.parts[0].id;
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:next}),e=>e.code==='CAD_SCHEMA');
 const out=A.editCadPart(doc,pid,d=>F.replaceCadFile(d,'file1',{name:'b.step',text:next,listed:{before:SAME,after:SAME}}));
 assert.deepEqual(out.parts[0].files,[{id:'file1',name:'b.step',...S.fileDigest(next),text:next}]);
 assert.deepEqual(out.parts[0].commands,doc.parts[0].commands.map(c=>({...c,surfaces:'analytic',name:'Slab'})));assert.deepEqual(out.instances,doc.instances);
});

// ---- the record's unconfirmed_contacts (section 1.6) ------------------------------------------------------
test('a record reader accepts unconfirmed_contacts right after versions, and only there',async()=>{
 const R=await import(root+'workspace-cad-heat-record.mjs');
 const pairs=[{contact:'~a|b',status:'ambiguous',state:'bonded'}];
 const r={result:'x',run:'r',versions:{},unconfirmed_contacts:pairs,values:{}};
 assert.deepEqual(R.withoutUnconfirmed(r),{result:'x',run:'r',versions:{},values:{}});
 assert.equal(R.withoutUnconfirmed({result:'x',unconfirmed_contacts:pairs,versions:{}}),null,'before versions');
 assert.equal(R.withoutUnconfirmed({versions:{},unconfirmed_contacts:[]}),null,'an empty list');
 assert.equal(R.withoutUnconfirmed({versions:{},unconfirmed_contacts:[{...pairs[0],state:'glued'}]}),null,'an unknown state');
 const plain={result:'x',versions:{}};assert.equal(R.withoutUnconfirmed(plain),plain);
});

// ---- one history entry (section 1.3: "in the same history entry") -----------------------------------------
const fs=require('node:fs'),path=require('node:path');
// the version 13 fixture read as the current version (readCadDocument upgrades it where the current one is newer)
const fixture=async()=>(await import(root+'workspace-cad-schema.mjs')).readCadDocument(JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8')));
const box=(id,d=100)=>({id,measure:{bbox:{min:[0,0,0],max:[d/Math.sqrt(3),d/Math.sqrt(3),d/Math.sqrt(3)]}}});
const reply=pairs=>({ok:true,protocol:10,bodies:[...new Set(pairs.flatMap(([a,b])=>[a,b]))].map(id=>box(id)),
 contacts:pairs.map(([a,b,ps])=>({bodies:[a,b],tag:`~${a}|${b}`,area_mm2:ps.reduce((s,p)=>s+p.area_mm2,0),faces:[],patches:ps}))});
const patch={area_mm2:100,centroid_mm:[5,5,10],normal:[0,0,1],surface:'plane'};

test('runCadEdit with contacts: a replacement and its carried-over entry are one history entry',async()=>{
 const A=await import(root+'workspace-cad-assembly.mjs'),T=await import(root+'workspace-cad-tree.mjs');
 const M=await import(root+'workspace-model3d.mjs'),H=await import(root+'workspace-cad-history.mjs');
 const doc=await fixture(),p=doc.parts.find(x=>x.id==='partdef1');
 doc.parts.push({...JSON.parse(JSON.stringify(p).replaceAll('"body3"','"body9"')),id:'partdef20',name:'Renamed'});
 const h=new M.Model3dHistory(doc,undefined,H.OPEN_LABEL);
 const before=reply([['inst4:body3','inst5:body3',[patch]]]),after=reply([['inst4:body3','inst5:body9',[patch]]]);
 const candidate=A.replaceCadInstancePart(doc,'inst5','partdef20');
 const replays=[];
 const request=async(url,body)=>{replays.push(body.doc);return after;};
 const out=await T.runCadEdit({history:h,doc,reply:before,request,label:{en:'Replace',ko:'교체'},
  contacts:{match:A.applyCadContactMatch,scope:new Set(['inst5'])}},candidate);
 assert.equal(out.status,'recorded');assert.equal(replays.length,1,'one replay: the carried entry changes no geometry');
 assert.deepEqual(out.doc.interfaces,[{bodies:['inst4:body3','inst5:body9'],state:'separated'}]);
 assert.deepEqual(out.contacts.map(c=>[c.status,c.state]),[['remapped','separated']]);
 assert.deepEqual(h.doc.interfaces,out.doc.interfaces,'the recorded document carries the entry');
 h.undo();assert.deepEqual(h.doc.interfaces,doc.interfaces,'one Undo restores both');
});

test('applyCadEdit without finish records the candidate as before',async()=>{
 const M=await import(root+'workspace-model3d.mjs'),H=await import(root+'workspace-cad-history.mjs');
 const doc=await fixture(),h=new M.Model3dHistory(doc,undefined,H.OPEN_LABEL);
 const next={...doc,name:'Renamed'};
 const out=await H.applyCadEdit(h,async()=>({ok:true}),next);
 assert.equal(out.status,'recorded');assert.equal(h.doc.name,'Renamed');
});

test('startCadRun sends the unconfirmed pairs, and nothing without them',async()=>{
 const R=await import(root+'workspace-cad-run.mjs');
 const sent=[];
 const post=async(url,body)=>{sent.push(body);return {ok:false,code:'CAD_HEAT_BUSY',refused:'busy'};};
 const pairs=[{contact:'~a|b',status:'ambiguous',state:'bonded'}];
 await R.startCadRun({post,get:async()=>({}),doc:{},settings:{h_mm:2},unconfirmed:pairs}).done;
 await R.startCadRun({post,get:async()=>({}),doc:{},settings:{h_mm:2},unconfirmed:[]}).done;
 assert.deepEqual(sent[0].unconfirmed_contacts,pairs);assert.equal('unconfirmed_contacts' in sent[1],false);
});

test('resolveCadFileSolids: kept, remapped, or refused (section 1.4)',async()=>{
 const F=await import(root+'workspace-cad-features.mjs');
 const imports=[{op:'import',id:'import2',item:204,occurrence:[0]},{op:'import',id:'import4',item:362,occurrence:[0]}];
 const a=[204,['Boxes'],6,1000,[5,5,5],[0]],b=[362,['Boxes'],6,1000,[15,5,5],[0]];
 const before=listing(a,b).solids,run=after=>F.resolveCadFileSolids(imports,before,listing(...after).solids);
 assert.deepEqual(run([a,b]),{remaps:[],refused:null},'the same file');
 // the same solids at a changed size: kept, items unchanged
 assert.deepEqual(run([[204,['Boxes'],6,1200,[5,5,6],[0]],[362,['Boxes'],6,1200,[15,5,6],[0]]]),{remaps:[],refused:null});
 // written again in the other order: each import remapped to the solid that meets it (two same-named candidates)
 assert.deepEqual(run([[207,['Boxes'],6,1000,[15,5,5],[0]],[362,['Boxes'],6,1000,[5,5,5],[0]]]),{refused:null,remaps:[
  {import:'import2',from:204,to:362,occurrence:[0]},{import:'import4',from:362,to:207,occurrence:[0]}]});
 // one same-named solid with the occurrence path: remapped to it even at a changed size
 const one=F.resolveCadFileSolids([imports[0]],[before[0]],listing([300,['Boxes'],6,2000,[9,9,9],[0]],[301,['Boxes'],6,1000,[5,5,5],[1]]).solids);
 assert.deepEqual(one,{refused:null,remaps:[{import:'import2',from:204,to:300,occurrence:[0]}]},'another occurrence is no candidate');
 // RC13: two candidates, one meets the old solid: the tie-break takes it
 assert.deepEqual(run([[210,['Boxes'],6,1000,[5,5,5],[0]],[211,['Boxes'],6,1000,[40,5,5],[0]],b]).remaps,[{import:'import2',from:204,to:210,occurrence:[0]}]);
 // RC13b: two candidates and both meet, or neither: refused, both named; `item` as 204 names no solid
 const both=run([[210,['Boxes'],6,1000,[5,5,5],[0]],[211,['Boxes'],6,1000,[5,5,5],[0]],b]);
 assert.deepEqual(both.refused,{reason:'item',import:'import2',item:204,occurrence:[0],candidates:[{item:210,occurrence:[0]},{item:211,occurrence:[0]},{item:362,occurrence:[0]}]});
 assert.equal(run([[210,['Boxes'],6,2000,[1,1,1],[0]],[211,['Boxes'],6,3000,[2,2,2],[0]],b]).refused.reason,'item');
 // another solid at the number (other names), no same-named candidate with the path: renumbered, refused
 const other=F.resolveCadFileSolids([imports[1]],[before[1]],listing(a,[362,['Other'],6,1000,[15,5,5],[0]]).solids);
 assert.deepEqual(other,{remaps:[{import:'import4',from:362,to:204,occurrence:[0]}],refused:null},'the one same-named solid with the path is taken');
 const none=F.resolveCadFileSolids([imports[1]],[before[1]],listing([362,['Other'],6,1000,[15,5,5],[0]]).solids);
 assert.deepEqual(none.refused,{reason:'renumbered',import:'import4',item:362,occurrence:[0],candidates:[]});
 // the tolerances for files from other CAD systems decide the tie-break: volume 1e-5, centroid 1e-3 mm
 const tie=(dv,dc)=>run([[210,['Boxes'],6,1000*(1+dv),[5+dc,5,5],[0]],[211,['Boxes'],6,1000,[40,5,5],[0]],b]);
 assert.equal(tie(0.9e-5,0).remaps[0].to,210);assert.equal(tie(1.1e-5,0).refused.reason,'item');
 assert.equal(tie(0,0.9e-3).remaps[0].to,210);assert.equal(tie(0,1.1e-3).refused.reason,'item');
 // the solid at the number missing the old measures while a same one meets them: renumbered, then remapped
 assert.deepEqual(run([a,[362,['Boxes'],6,1000,[25,5,5],[0]],[400,['Boxes'],6,1000,[15,5,5],[0]]]).remaps,[{import:'import4',from:362,to:400,occurrence:[0]}]);
});

test('the solid at the number with another face count and no other candidate: a remap from N to N',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs'),P=await import(root+'workspace-cad-physics.mjs');
 const imports=[{op:'import',id:'import2',item:250,occurrence:[0]}];
 const before=listing([250,['Slab'],6,1000,[5,5,5],[0]]).solids;
 assert.deepEqual(F.resolveCadFileSolids(imports,before,listing([250,['Slab'],7,874,[5,5,5],[0]]).solids),
  {refused:null,remaps:[{import:'import2',from:250,to:250,occurrence:[0]}]});
 // the document: the item stays, the faces go unresolved, the notice lists the remap
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const doc=S.readCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:250,occurrence:[0]}],materials:[],bodies:[],interfaces:[],
  conditions:[{id:'bc4',kind:'fixed_temperature',kelvin:300,faces:['body3/import2/face/7'],unresolved:[]}],studies:[]});
 const out=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:{ok:true,solids:before},after:listing([250,['Slab'],7,874,[5,5,5],[0]])}});
 assert.equal(out.commands[0].item,250);
 assert.deepEqual(out.conditions[0],{...doc.conditions[0],faces:[],unresolved:[{face:'body3/import2/face/7',reason:'deleted',candidates:[]}]});
 assert.deepEqual(P.cadOperationNotice(out).remapped,[{import:'import2',from:250,to:250}]);
});

test('a remap rewrites the import in the same edit, unresolves its faces and lists it; features on its faces refuse',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs'),P=await import(root+'workspace-cad-physics.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const doc=S.readCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],
  conditions:[{id:'bc4',kind:'fixed_temperature',kelvin:300,faces:['body3/import2/face/7'],unresolved:[]}],studies:[]});
 const listed={before:listing([1,['Slab'],6,1000,[5,5,5]]),after:listing([9,['Slab'],6,1000,[5,5,5]])};
 const out=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed});
 assert.deepEqual(out.commands,[{op:'import',id:'import2',file:'file1',body:'body3',item:9,occurrence:[],surfaces:'analytic',name:'Slab'}]);
 assert.deepEqual(out.conditions[0].faces,[]);
 assert.deepEqual(out.conditions[0].unresolved,[{face:'body3/import2/face/7',reason:'deleted',candidates:[]}]);
 assert.deepEqual(P.cadOperationNotice(out).remapped,[{import:'import2',from:1,to:9}]);
 // a fillet on the remapped import's edges refuses the replacement, as any edit whose edge no longer resolves
 const filleted={...doc,next_id:7,commands:[...doc.commands,{op:'fillet',id:'fillet5',body:'body3',radius:1,
  edges:[{id:'e6',faces:['body3/import2/face/7','body3/import2/face/8']}]}]};
 assert.throws(()=>F.replaceCadFile(filleted,'file1',{name:'b.step',text:next,listed}),
  e=>e.code==='CAD_REF_UNRESOLVED'&&e.path==='/commands/1/edges/0/faces/0'&&e.params.face==='body3/import2/face/7');
});

test('a refused replacement changes nothing and remaps no item',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const doc=S.readCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
 const copy=JSON.stringify(doc);
 // two same-named candidates, neither meeting the old solid
 const after=listing([2,['Slab'],6,2000,[1,1,1]],[3,['Slab'],6,3000,[2,2,2]]);
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:SAME,after}}),
  e=>e.code==='CAD_IMPORT'&&e.params.reason==='item'&&e.params.import==='import2'&&JSON.stringify(e.params.candidates)==='[{"item":2,"occurrence":[]},{"item":3,"occurrence":[]}]'&&e.path==='/commands/0');
 assert.equal(JSON.stringify(doc),copy);
});

test('the refusal is worded in English and Korean with the candidates',async()=>{
 const K=await import(root+'workspace-cad-ko.mjs');
 const t=K.cadRefusal({code:'CAD_IMPORT',params:{reason:'renumbered',import:'import4',item:362,occurrence:[0],candidates:[{item:207,occurrence:[0]},{item:362,occurrence:[0]}]},path:'/commands/1'},null);
 assert.equal(t.en,"This STEP file cannot replace the old one: another solid is at number 362 in the new file, not the one import4 reads: it numbers its solids differently. The file was not replaced; solids of the same name in the new file: #207 [0], #362 [0]. Choose the import's solid again to use it.");
 assert.match(t.ko,/이 STEP 파일로 이전 파일을 바꿀 수 없습니다: 새 파일의 362번은 import4/);
 const m=K.cadRefusal({code:'CAD_IMPORT',params:{reason:'item',import:'import2',item:204,occurrence:[0],candidates:[]},path:'/commands/0'},null);
 assert.match(m.en,/the new file has no solid 204 at the placement import2 reads: it numbers its solids differently\. The file was not replaced; the new file has no solid of the same name\.$/);
 // the import's own refusal of version 7 keeps its words
 assert.match(K.cadRefusal({code:'CAD_IMPORT',params:{reason:'item',item:5},path:'/commands/0'},null).en,/^The import cannot be made.*the file has no solid 5 at that placement/);
});

test('in an assembly the remapped import\'s faces go unresolved on every instance, and the notice lists the remap',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs'),A=await import(root+'workspace-cad-assembly.mjs'),P=await import(root+'workspace-cad-physics.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const part=S.readCadDocument({format:'openphysics-cad',version:13,name:'Slab',unit:'mm',next_id:5,files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],
  conditions:[{id:'bc4',kind:'fixed_temperature',kelvin:300,faces:['body3/import2/face/7'],unresolved:[]}],studies:[]});
 const doc=A.makeCadAssembly(part),pid=doc.parts[0].id,inst=doc.instances[0].id;
 assert.deepEqual(doc.conditions[0].faces,[`${inst}:body3/import2/face/7`]);
 const listed={before:listing([1,['Slab'],6,1000,[5,5,5]]),after:listing([9,['Slab'],6,1000,[5,5,5]])};
 const out=A.replaceCadPartFile(doc,pid,'file1',{name:'b.step',text:next,listed});
 assert.equal(out.parts[0].commands[0].item,9);
 assert.deepEqual(out.conditions[0].faces,[]);
 assert.deepEqual(out.conditions[0].unresolved,[{face:`${inst}:body3/import2/face/7`,reason:'deleted',candidates:[]}]);
 assert.deepEqual(P.cadOperationNotice(out).remapped,[{import:'import2',from:1,to:9}]);
 // without a remap it is the part edit alone
 const same=A.replaceCadPartFile(doc,pid,'file1',{name:'b.step',text:next,listed:{before:listed.before,after:listed.before}});
 assert.deepEqual(same.conditions,doc.conditions);assert.equal(P.cadOperationNotice(same)?.remapped,undefined);
});

test('runCadEdit: after the transfer a remapped import\'s faces are unresolved even where a number is reused',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs'),T=await import(root+'workspace-cad-tree.mjs');
 const M=await import(root+'workspace-model3d-history.mjs'),P=await import(root+'workspace-cad-physics.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const doc=S.readCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],
  conditions:[{id:'bc4',kind:'fixed_temperature',kelvin:300,faces:['body3/import2/face/7'],unresolved:[]}],studies:[]});
 const listed={before:listing([1,['Slab'],6,1000,[5,5,5]]),after:listing([9,['Slab'],6,1000,[5,5,5]])};
 const candidate=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed});
 // both replies name face/7: a transfer by number alone would keep the condition on it
 const table=n=>({ok:true,protocol:10,bodies:[{id:'body3',face_table:[{index:0,reference:`body3/import2/face/${n}`,sources:[]}]}]});
 const h=new M.Model3dHistory(doc,undefined,null);
 const out=await T.runCadEdit({history:h,doc,reply:table(7),request:async()=>table(7)},candidate);
 assert.equal(out.status,'recorded');
 assert.deepEqual(out.doc.conditions[0].faces,[]);
 assert.deepEqual(out.doc.conditions[0].unresolved,[{face:'body3/import2/face/7',reason:'deleted',candidates:[]}]);
 assert.deepEqual(P.cadOperationNotice(out.doc).remapped,[{import:'import2',from:1,to:9}]);
 // one Undo restores the text and the import: the document byte-identical to the one before
 h.undo();assert.equal(h.doc.commands[0].item,1);assert.equal(h.doc.files[0].text,text);
 assert.equal(h.text,JSON.stringify(doc));
});

test('kept unless: the solid at the number against a second same solid that meets the old one exactly',async()=>{
 const F=await import(root+'workspace-cad-features.mjs');
 const imports=[{op:'import',id:'import4',item:362,occurrence:[0]}];
 const old=[362,['Boxes'],6,1000,[15,5,5],[0]],before=listing(old).solids;
 // at 362 a solid of the same names and face count with the given measures; at 400 a solid that meets exactly
 const run=(volume,centroid,other=[400,['Boxes'],6,1000,[15,5,5],[0]])=>
  F.resolveCadFileSolids(imports,before,listing([362,['Boxes'],6,volume,centroid,[0]],other).solids);
 const kept={remaps:[],refused:null},away={remaps:[{import:'import4',from:362,to:400,occurrence:[0]}],refused:null};
 // volume relative 1e-5
 assert.deepEqual(run(1000*(1+0.9e-5),[15,5,5]),kept);
 assert.deepEqual(run(1000*(1+1.1e-5),[15,5,5]),away);
 // centroid 1e-3 mm
 assert.deepEqual(run(1000,[15+0.9e-3,5,5]),kept);
 assert.deepEqual(run(1000,[15+1.1e-3,5,5]),away);
 // both meet: kept
 assert.deepEqual(run(1000,[15,5,5]),kept);
 // neither meets: kept (a resized part)
 assert.deepEqual(run(2000,[15,5,10],[400,['Boxes'],6,3000,[15,5,15],[0]]),kept);
 // the other meets but has another face count: no same solid meets, kept
 assert.deepEqual(run(2000,[15,5,10],[400,['Boxes'],7,1000,[15,5,5],[0]]),kept);
});
