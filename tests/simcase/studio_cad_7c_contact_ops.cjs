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
 const doc=S.validateCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
 const next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:next}),e=>e.code==='CAD_SCHEMA','a file that imports read needs both lists');
 const out=F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:SAME,after:SAME}});
 assert.deepEqual(out.files,[{id:'file1',name:'b.step',...S.fileDigest(next),text:next}]);
 assert.deepEqual(out.commands,doc.commands);assert.equal(out.next_id,doc.next_id);
 assert.equal(F.replaceCadFile(doc,'file1',{name:'a.step',text}),doc,'the same text and name: unchanged');
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:'bad\u0001'}),e=>e.code==='CAD_IMPORT'&&e.params.reason==='encoding');
 assert.throws(()=>F.replaceCadFile(doc,'file9',{name:'b.step',text}),e=>e.code==='CAD_ID_UNKNOWN'&&e.params.file==='file9');
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:'x'.repeat(10485761)}),e=>e.code==='CAD_IMPORT'&&e.params.reason==='size');
});

test('replaceCadFile in an assembly goes through editCadPart; the file ID is the part definition\'s own',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs'),A=await import(root+'workspace-cad-assembly.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const part={format:'openphysics-cad',version:13,name:'Slab',unit:'mm',next_id:5,files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
 const doc=A.makeCadAssembly(S.validateCadDocument(part));
 const pid=doc.parts[0].id;
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:next}),e=>e.code==='CAD_SCHEMA');
 const out=A.editCadPart(doc,pid,d=>F.replaceCadFile(d,'file1',{name:'b.step',text:next,listed:{before:SAME,after:SAME}}));
 assert.deepEqual(out.parts[0].files,[{id:'file1',name:'b.step',...S.fileDigest(next),text:next}]);
 assert.deepEqual(out.parts[0].commands,doc.parts[0].commands);assert.deepEqual(out.instances,doc.instances);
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
const fixture=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8'));
const box=(id,d=100)=>({id,measure:{bbox:{min:[0,0,0],max:[d/Math.sqrt(3),d/Math.sqrt(3),d/Math.sqrt(3)]}}});
const reply=pairs=>({ok:true,protocol:10,bodies:[...new Set(pairs.flatMap(([a,b])=>[a,b]))].map(id=>box(id)),
 contacts:pairs.map(([a,b,ps])=>({bodies:[a,b],tag:`~${a}|${b}`,area_mm2:ps.reduce((s,p)=>s+p.area_mm2,0),faces:[],patches:ps}))});
const patch={area_mm2:100,centroid_mm:[5,5,10],normal:[0,0,1],surface:'plane'};

test('runCadEdit with contacts: a replacement and its carried-over entry are one history entry',async()=>{
 const A=await import(root+'workspace-cad-assembly.mjs'),T=await import(root+'workspace-cad-tree.mjs');
 const M=await import(root+'workspace-model3d.mjs'),H=await import(root+'workspace-cad-history.mjs');
 const doc=fixture(),p=doc.parts.find(x=>x.id==='partdef1');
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
 const doc=fixture(),h=new M.Model3dHistory(doc,undefined,H.OPEN_LABEL);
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

test('checkCadFileSolids: each import must still read the same solid (section 1.4)',async()=>{
 const F=await import(root+'workspace-cad-features.mjs');
 const imports=[{op:'import',id:'import2',item:204,occurrence:[0]},{op:'import',id:'import4',item:362,occurrence:[0]}];
 const a=[204,['Boxes'],6,1000,[5,5,5],[0]],b=[362,['Boxes'],6,1000,[15,5,5],[0]];
 const before=listing(a,b).solids,check=after=>F.checkCadFileSolids(imports,before,listing(...after).solids);
 assert.equal(check([a,b]),null,'the same file');
 // the same solids at a changed size: allowed
 assert.equal(check([[204,['Boxes'],6,1200,[5,5,6],[0]],[362,['Boxes'],6,1200,[15,5,6],[0]]]),null);
 // written again in the other order: 204 names no solid
 assert.deepEqual(check([[207,['Boxes'],6,1000,[15,5,5],[0]],[362,['Boxes'],6,1000,[5,5,5],[0]]]),
  {reason:'item',import:'import2',item:204,occurrence:[0],candidates:[{item:207,occurrence:[0]},{item:362,occurrence:[0]}]});
 // another solid at 362 while the true one (at 400) meets the old measures: renumbered
 assert.equal(check([a,[362,['Boxes'],6,1000,[5,5,5],[1]],[362,['Boxes'],6,1000,[25,5,5],[0]],[400,['Boxes'],6,1000,[15,5,5],[0]]]).reason,'renumbered');
 // other product names or another face count at the number: renumbered
 assert.equal(check([a,[362,['Other'],6,1000,[15,5,5],[0]]]).reason,'renumbered');
 assert.deepEqual(check([a,[362,['Other'],6,1000,[15,5,5],[0]]]).candidates,[{item:204,occurrence:[0]}]);
 assert.equal(check([a,[362,['Boxes'],7,1000,[15,5,5],[0]]]).reason,'renumbered');
 // the tolerances for files from other CAD systems: volume relative 1e-5, centroid 1e-3 mm
 const near=(dv,dc)=>check([a,[362,['Boxes'],6,1000*(1+dv),[15+dc,5,5],[0]],[500,['Boxes'],6,1000,[15,5,5],[0]]]);
 assert.equal(near(0.9e-5,0),null,'within: the solid at the number meets the old one');
 assert.equal(near(1.1e-5,0).reason,'renumbered','beyond the volume tolerance while another meets');
 assert.equal(near(0,0.9e-3),null);
 assert.equal(near(0,1.1e-3).reason,'renumbered','beyond the centroid tolerance while another meets');
});

test('a refused replacement changes nothing and remaps no item',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n',next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const doc=S.validateCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
 const copy=JSON.stringify(doc);
 assert.throws(()=>F.replaceCadFile(doc,'file1',{name:'b.step',text:next,listed:{before:SAME,after:listing([2,['Slab'],6,1000,[5,5,5]])}}),
  e=>e.code==='CAD_IMPORT'&&e.params.reason==='item'&&e.params.import==='import2'&&JSON.stringify(e.params.candidates)==='[{"item":2,"occurrence":[]}]'&&e.path==='/commands/0');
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
