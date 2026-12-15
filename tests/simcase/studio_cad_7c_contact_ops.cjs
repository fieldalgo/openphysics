// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7c (docs/packages/simcase/cad_stage7c.md sections 1.4 to 1.6): replaceCadFile, the contact
// matching in the edit's own history entry (applyCadEdit's finish, runCadEdit's contacts), the session's
// flags and the warning before a run, and the record's optional unconfirmed_contacts.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

// ---- replaceCadFile (section 1.4) -------------------------------------------------------------------------
test('replaceCadFile: the entry keeps its ID and imports; name, sha256, bytes and text change',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),S=await import(root+'workspace-cad-schema.mjs');
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n';
 const doc=S.validateCadDocument({format:'openphysics-cad',version:13,name:'File',unit:'mm',next_id:5,
  files:[{id:'file1',name:'a.step',...S.fileDigest(text),text}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:1,occurrence:[]}],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
 const next='ISO-10303-21;\nHEADER;\nEND-ISO-10303-21;\n';
 const out=F.replaceCadFile(doc,'file1',{name:'b.step',text:next});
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
 const out=A.editCadPart(doc,pid,d=>F.replaceCadFile(d,'file1',{name:'b.step',text:next}));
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
