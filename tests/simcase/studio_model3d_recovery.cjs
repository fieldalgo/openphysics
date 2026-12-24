// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Browser recovery of the 3D model, slice R1 (decision 2026-11-29, option C1): the store on its own
// keys (model3d, model3d-earlier) in the notebook recovery database, the capped capture and the
// reader. Pre-registered checks (fixed before implementation; never loosened):
// - RC1: the record text for cards 1 and 2 with 0, 1 and 10 runs is byte for byte
//   writeModel3dSession's, and its SHA-256 is projectEntry's digest.
// - RC2: ten records with 1.8 MB maps, Run 4 shown: the record is at most 16,777,216 bytes; maps kept
//   for Run 4, then 10, 9, … while they fit; the rest values-only, read back by readModel3dSession;
//   canonicalDigest of values, document and mesh equal.
// - RC3 (browser half; the server half is test_studio_model3d_recovery_values_only.py): the
//   values-only form of the fixture is F3's (maps "not kept", counts from its map).
// - RC4: with the fake IndexedDB, 3D saves, conflicts, moves and reviews leave latest/earlier
//   unchanged; 2D sequences leave model3d* unchanged; the first save after a read moves the stored
//   record (at most 3, by sessionKey); a conflicting write is recovery-conflict and writes nothing.
// - RC5: today's reader reads 2D exactly as without model3d* keys; a model3d record of a newer
//   session version is not offered and is replaced only after review.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const {createHash}=require('node:crypto');const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURE=path.join(__dirname,'studio_session_fixtures','model3d-run-record.json');
let R,M,NR,PF,A;
before(async()=>{
 R=await import(STATIC+'workspace-model3d-recovery.mjs');M=await import(STATIC+'workspace-model3d-session.mjs');
 NR=await import(STATIC+'workspace-notebook-recovery.mjs');PF=await import(STATIC+'workspace-project-file.mjs');A=await import(STATIC+'workspace-applications.mjs');
});
const LIMIT=16777216;
const cardDoc=name=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,name),'utf8'));
const CARDS=[['layer-stack-3d','model3d-layer-stack-3d.json'],['via-slab-3d','model3d-via-slab-3d.json']];
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const fixture=()=>JSON.parse(fs.readFileSync(FIXTURE,'utf8'));
// the fixture with a distinct run id (h3d- and 12 hex digits)
function runRecord(i,base=fixture()){
 const id='h3d-'+(0xa00000000000+i).toString(16);
 const r=structuredClone(base);r.run=id;r.values.run=id;if(r.surface)r.surface.run=id;return r;
}
// a record whose map is 1.8 MB: n surface nodes and 2n triangles (base64 of f4 temperature,
// 3n f4 positions, 6n u4 indices, 2n u4 triangle faces and regions: 4/3 * 56 n bytes)
function bigRecord(i){
 const r=runRecord(i),n=24100,b64=bytes=>Buffer.alloc(bytes,i+1).toString('base64');
 Object.assign(r.surface,{temperature:b64(4*n),positions:b64(12*n),indices:b64(24*n),triangle_faces:b64(4*2*n),triangle_regions:b64(4*2*n)});
 return r;
}

// The fake IndexedDB of studio_workspace_notebook_recovery.cjs (keyed values; requests in one
// transaction are ordered; the transaction completes after the last request's handler has run;
// abort discards its writes), started from any keys.
function database(initial={}){
 const data=new Map(Object.entries(initial));let tail=Promise.resolve();
 return {data,open(){const opening={};queueMicrotask(()=>{
  opening.result={close(){},transaction(){
   let finish,aborted=false,pending=0;const writes=new Map();
   const ready=tail;tail=new Promise(resolve=>finish=resolve);
   const settle=()=>queueMicrotask(()=>{if(pending>0)return;if(!aborted){for(const [key,value] of writes)data.set(key,value);tx.oncomplete?.();}finish();});
   const tx={objectStore:()=>({get(key){const request={};pending++;ready.then(()=>{
    const value=writes.has(key)?writes.get(key):data.get(key);request.result=value===undefined?undefined:structuredClone(value);
    request.onsuccess?.();pending--;settle();
   });return request;},put(record,key){writes.set(key,structuredClone(record));}}),abort(){aborted=true;queueMicrotask(()=>tx.onabort?.());}};
   return tx;
  }};opening.onsuccess();
 });return opening;}};
}
const snapshot=(db,keys)=>JSON.stringify(keys.map(k=>[k,db.data.get(k)]));
const rec2d=(session,savedAt='2026-11-29T00:00:00Z')=>({version:1,savedAt,session});
const rec3d=(text,savedAt='2026-11-29T01:00:00Z')=>({version:1,savedAt,session:text});
const session3d=(doc,runs=[])=>M.writeModel3dSession(doc,null,runs);

test('RC1: the record text is Save\'s text for cards 1 and 2 with 0, 1 and 10 runs, and projectEntry\'s digest',()=>{
 for(const [card,file] of CARDS){
  const doc=cardDoc(file);
  for(const n of [0,1,10]){
   const runs=Array.from({length:n},(_,i)=>runRecord(i));
   assert.equal(new Set(runs.map(r=>r.run)).size,n);
   const saved=M.writeModel3dSession(doc,null,runs),out=R.model3dRecoveryText(doc,runs,{shown:n?0:null});
   assert.equal(out.ok,true);assert.deepEqual(out.notKept,[]);
   assert.ok(Buffer.from(out.text,'utf8').equals(Buffer.from(saved,'utf8')),`${card}, ${n} runs: bytes`);
   assert.equal(out.bytes,Buffer.byteLength(saved,'utf8'));
   const entry=PF.projectEntry({id:'m3',kind:'model3d',title:doc.name,card,text:saved});
   assert.equal('sha256:'+sha(out.text),entry.digest,`${card}, ${n} runs: digest`);
  }
 }
});

test('RC2: ten 1.8 MB maps, Run 4 shown: at most 16 MiB, maps of Run 4 then 10, 9, … while they fit',()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json'),runs=Array.from({length:10},(_,i)=>bigRecord(i));
 for(const r of runs){const map=Buffer.byteLength(JSON.stringify(r.surface));assert.ok(map>1.79e6&&map<1.81e6,String(map));}
 assert.throws(()=>M.writeModel3dSession(doc,null,runs),/over the 16 MiB session limit/);
 const out=R.model3dRecoveryText(doc,runs,{shown:3});
 assert.equal(out.ok,true);
 const bytes=Buffer.byteLength(out.text,'utf8');assert.ok(bytes<=LIMIT,String(bytes));assert.equal(out.bytes,bytes);
 const read=M.readModel3dSession(JSON.parse(out.text));
 assert.equal(read.runs.length,10);
 const order=[3,9,8,7,6,5,4,2,1,0];
 const kept=order.filter(i=>read.runs[i].maps==='kept');
 assert.ok(kept.length>0&&kept.length<10);
 assert.deepEqual(kept,order.slice(0,kept.length),'kept maps are Run 4, then the newest first');
 // the next run of the order would not have fit
 const next=order[kept.length],more=runs.map((r,i)=>kept.includes(i)||i===next?r:R.valuesOnlyRecord(r));
 const moreBytes=Buffer.byteLength(JSON.stringify({format:'openphysics-studio-session',version:1,application:'model3d',document:doc,runs:more}),'utf8');
 assert.ok(moreBytes>LIMIT,String(moreBytes));
 assert.deepEqual(out.notKept,order.slice(kept.length).sort((a,b)=>a-b).map(i=>`Run ${i+1}`));
 read.runs.forEach((r,i)=>{
  if(kept.includes(i))assert.equal(JSON.stringify(r),JSON.stringify(runs[i]));
  else{assert.equal(r.maps,'not kept');assert.equal('surface' in r,false);assert.deepEqual(r.counts,{surface_nodes:24100,surface_triangles:48200});}
  for(const k of ['values','document','mesh'])assert.equal(M.canonicalDigest(r[k]),M.canonicalDigest(runs[i][k]),`Run ${i+1} ${k}`);
  assert.equal(r.document_sha256,runs[i].document_sha256);
 });
 assert.match(R.notKeptText(out.notKept),/^kept for recovery in this browser without the maps of Run 1$|^kept for recovery in this browser without the maps of Run .+ and Run \d+$/);
});

test('RC2: over 16 MiB even values-only, nothing is written (recovery-over-limit)',()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json'),runs=[runRecord(0)];
 const out=R.model3dRecoveryText(doc,runs,{shown:0,limit:2000});
 assert.equal(out.ok,false);assert.equal(out.code,'recovery-over-limit');assert.equal('text' in out,false);
 assert.match(out.message,/over the 16 MiB recovery limit/);
});

test('RC3 (browser): the values-only form of the fixture is F3\'s',()=>{
 const kept=fixture(),bare=R.valuesOnlyRecord(kept);
 assert.deepEqual(Object.keys(bare),['result','run','document','document_sha256','values','mesh','maps','counts']);
 assert.equal(bare.maps,'not kept');
 const count=(b64,size)=>Buffer.from(b64,'base64').length/size;
 assert.deepEqual(bare.counts,{surface_nodes:count(kept.surface.temperature,4),surface_triangles:count(kept.surface.indices,4)/3});
 assert.equal(bare.counts.surface_triangles,kept.surface.counts.triangles);
 const {surface,maps,...rest}=kept;
 for(const k of Object.keys(rest))assert.deepEqual(bare[k],rest[k],k);
 assert.equal(R.valuesOnlyRecord(bare),bare,'a values-only record is returned as it is');
 M.readModel3dSession(JSON.parse(M.writeModel3dSession(cardDoc('model3d-layer-stack-3d.json'),null,[bare])));
});

test('RC4: 3D saves, moves, conflicts and reviews leave latest/earlier unchanged',async()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json');
 const db=database({latest:rec2d('{"optical":"A"}'),earlier:[rec2d('{"optical":"E1"}'),rec2d('{"multi":"E2"}')]});
 const before2d=snapshot(db,['latest','earlier']);
 // page 1: reads, saves twice
 let page=R.model3dRecoveryStore(db);page.adopt(await page.load());
 await page.save(rec3d(session3d(doc)));await page.save(rec3d(session3d(doc,[runRecord(0)])));
 // pages 2 to 5 each save new work after a read: the stored record moves (at most 3, newest first)
 for(let n=2;n<=5;n++){page=R.model3dRecoveryStore(db);page.adopt(await page.load());await page.save(rec3d(session3d(doc,Array.from({length:n},(_,i)=>runRecord(i)))));}
 const earlier=await page.loadEarlier();
 assert.equal(earlier.length,3);
 assert.deepEqual(earlier.map(r=>M.readModel3dSession(JSON.parse(r.session)).runs.length),[4,3,2]);
 assert.equal(M.readModel3dSession(JSON.parse((await page.load()).session)).runs.length,5);
 // the same session saved again after a read is not kept twice (sessionKey)
 const same=session3d(doc,Array.from({length:5},(_,i)=>runRecord(i)));
 page=R.model3dRecoveryStore(db);page.adopt(await page.load());await page.save(rec3d(same,'2026-11-29T02:00:00Z'));
 assert.deepEqual((await page.loadEarlier()).map(r=>M.readModel3dSession(JSON.parse(r.session)).runs.length),[4,3,2]);
 // a move between models (keepPrevious) keeps the stored record on the next save
 page.keepPrevious();await page.save(rec3d(session3d(cardDoc('model3d-via-slab-3d.json'))));
 assert.deepEqual((await page.loadEarlier()).map(r=>M.readModel3dSession(JSON.parse(r.session)).runs.length),[5,4,3]);
 // a conflicting write: recovery-conflict, nothing written on either 3D key
 const other=R.model3dRecoveryStore(db);other.adopt(await other.load());await page.save(rec3d(session3d(doc,[runRecord(7)])));
 const before3d=snapshot(db,['model3d','model3d-earlier']);
 await assert.rejects(other.save(rec3d(session3d(doc))),{code:'recovery-conflict'});
 assert.equal(snapshot(db,['model3d','model3d-earlier']),before3d);
 // a review replaces it
 const saver=new NR.NotebookAutosave(other,{setTimer:()=>1,clearTimer:()=>{}});
 await saver.replaceReviewed(await other.load(),'reviewed',()=>session3d(doc,[runRecord(9)]));
 assert.equal(M.readModel3dSession(JSON.parse((await other.load()).session)).runs[0].run,runRecord(9).run);
 // relink on the 3D keys names the file on 3D records only
 await other.relink([session3d(doc,[runRecord(9)])],{name:'p.json',savedAt:'2026-11-29T03:00:00Z',current:true});
 assert.equal(snapshot(db,['latest','earlier']),before2d,'latest/earlier unchanged by every 3D step');
});

test('RC4: 2D saves, moves, conflicts, reviews and relinks leave model3d* unchanged',async()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json');
 const db=database({model3d:rec3d(session3d(doc,[runRecord(0)])),'model3d-earlier':[rec3d(session3d(doc))]});
 const before3d=snapshot(db,['model3d','model3d-earlier']);
 let page=NR.indexedNotebookStore(db);page.adopt(await page.load());await page.save(rec2d('A1'));await page.save(rec2d('A2'));
 for(const name of ['B','C','D','E']){page=NR.indexedNotebookStore(db);page.adopt(await page.load());await page.save(rec2d(name));}
 assert.deepEqual((await page.loadEarlier()).map(r=>r.session),['D','C','B']);
 page.keepPrevious();await page.save(rec2d('F'));
 const other=NR.indexedNotebookStore(db);other.adopt(await other.load());await page.save(rec2d('G'));
 await assert.rejects(other.save(rec2d('H')),{code:'recovery-conflict'});
 const saver=new NR.NotebookAutosave(other,{setTimer:()=>1,clearTimer:()=>{}});
 await saver.replaceReviewed(await other.load(),'r',()=>'reviewed');
 await other.relink(['reviewed'],{name:'p.json',savedAt:'2026-11-29T03:00:00Z',current:true});
 assert.equal((await other.load()).savedFile.name,'p.json');
 assert.equal(snapshot(db,['model3d','model3d-earlier']),before3d,'model3d* unchanged by every 2D step');
});

test('RC5: today\'s reader reads 2D exactly as without model3d* keys',async()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json');
 const two={latest:rec2d('{"optical":"A"}','2026-11-29T00:00:02Z'),earlier:[rec2d('{"optical":"E1"}','2026-11-29T00:00:01Z')]};
 const plain=database(structuredClone(two)),mixed=database({...structuredClone(two),model3d:rec3d(session3d(doc,[runRecord(0)]),'2026-11-29T09:00:00Z'),'model3d-earlier':[rec3d(session3d(doc))]});
 const a=NR.indexedNotebookStore(plain),b=NR.indexedNotebookStore(mixed);
 assert.deepEqual(await b.load(),await a.load());assert.deepEqual(await b.loadEarlier(),await a.loadEarlier());
 assert.deepEqual(NR.distinctRecords(await b.load(),await b.loadEarlier()),NR.distinctRecords(await a.load(),await a.loadEarlier()));
});

test('RC5: a model3d record of a newer session version is not offered and is replaced only after review',async()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json');
 const newer=rec3d(JSON.stringify({format:'openphysics-studio-session',version:4,application:'model3d',document:doc}));   // stage 5a reads version 3
 const db=database({model3d:{...newer,revision:'r-newer'}});
 const store=R.model3dRecoveryStore(db),read=await R.loadModel3dRecovery(store);
 assert.equal(read.offer,null);assert.equal(read.review,true);assert.match(read.message,/version 4, newer than this Studio reads/);
 // the automatic save is refused (the record was not adopted) and the stored record stays
 const phases=[];const saver=new NR.NotebookAutosave(store,{setTimer:()=>1,clearTimer:()=>{},onState:s=>phases.push(s)});
 saver.schedule('a',()=>session3d(doc));await saver.flush();
 assert.equal(phases.at(-1).phase,'error');assert.equal(db.data.get('model3d').revision,'r-newer');
 // after review it is replaced
 await saver.replaceReviewed(read.record,'b',()=>session3d(doc));
 assert.equal(db.data.get('model3d').session,session3d(doc));
 // a readable record is offered and adopted
 const ok=await R.loadModel3dRecovery(R.model3dRecoveryStore(db));
 assert.equal(ok.review,false);assert.deepEqual(ok.offer.session.document,doc);
 assert.deepEqual(R.readModel3dRecovery(null),{offer:null,review:false,message:''});
});

test('the read gate: without extra reads it is today\'s gate; with them it waits for each',()=>{
 const plain=A.recoveryReadGate();
 assert.deepEqual(Object.keys(plain),['latestRead','earlierRead','ready']);
 const gate=A.recoveryReadGate(['model3d']);
 gate.latestRead();gate.earlierRead();assert.equal(gate.ready,false);
 gate.read('model3d');assert.equal(gate.ready,true);
 const none=A.recoveryReadGate([]);none.latestRead();none.earlierRead();assert.equal(none.ready,true);
});

test('a run without its map: its length unit is the document component\'s, and the words for the map',()=>{
 const metres=runRecord(0),bare=R.valuesOnlyRecord(metres);
 assert.equal(R.runLengthUnit(metres),'um');assert.equal(R.runLengthUnit(bare),'um');
 const m=structuredClone(bare);m.document.geometry.components.stack3d.length_unit='m';
 assert.equal(R.runLengthUnit(m),'m','a metre-unit model without its map is not shown in µm');
 assert.equal(R.NO_MAP_TEXT,'Recompute this run to show its surface map.');
});

test('the 3D view: a run without its map shows its document\'s unit (no µm fallback) and says how to get the map',()=>{
 const view=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8');
 assert.ok(!view.includes("r.surface?.unit||'um'"),'no µm fallback for a run without its map');
 assert.equal(view.split('runLengthUnit(r)').length-1,2,'the Results list and the run pane');
 assert.ok(view.includes("(r.surface?'':`<p class=\"muted\" id=\"m3-map-why\">${esc(NO_MAP_TEXT)}</p>`)"));
 assert.ok(view.includes('Recompute this run to cut, probe or export CSV.'),'the existing words stay');
});

// ---- R2a: the tab writes the 3D record (pre-registered RC6, RC7, RC10, RC12; node half) ----
test('R2a: when the tab writes a 3D record: a project with a 3D model, after a run or a committed edit since it was opened; never in a fresh tab',()=>{
 const w=o=>R.model3dRecoveryWanted({inProject:true,runs:0,committedSinceOpen:false,fresh:false,...o});
 assert.equal(w({}),false,'a card just opened, or a file opened without runs');
 assert.equal(w({runs:1}),true,'a run (or a file opened with runs)');
 assert.equal(w({committedSinceOpen:true}),true,'a committed edit');
 assert.equal(w({runs:2,fresh:true}),false,'a ?fresh=1 tab keeps none');
 assert.equal(w({runs:2,inProject:false}),false,'no 3D model in the project');
});
test('R2a: the stamp is the content stamp with the saved file, the opened file\'s match and the project',()=>{
 const s=(extra)=>R.model3dStamp('d|h3d-1',{savedFile:null,openedCurrent:null,project:{name:'P',from:'user'},...extra});
 assert.equal(s({}),s({}));
 assert.notEqual(s({}),s({savedFile:{name:'a.json',savedAt:'2026-11-29T00:00:00Z',current:true}}));
 assert.notEqual(s({openedCurrent:true}),s({openedCurrent:false}));
 assert.notEqual(s({}),s({project:{name:'Q',from:'user'}}));
 assert.notEqual(R.model3dStamp('d|h3d-1',{}),R.model3dStamp('d|h3d-1,h3d-2',{}));
});
test('R2a: the record\'s file fields from the project file (saved or opened, and whether the model still matches it)',()=>{
 const project={name:'Study',from:'user'};
 assert.deepEqual(R.model3dRecordExtra({file:null,current:false,project}),{savedFile:null,openedFile:null,openedCurrent:null,project});
 assert.deepEqual(R.model3dRecordExtra({file:{name:'s.json',how:'saved',savedAt:'2026-11-29T02:00:00Z'},current:true,project}),
  {savedFile:{name:'s.json',savedAt:'2026-11-29T02:00:00Z',current:true},openedFile:null,openedCurrent:null,project});
 assert.deepEqual(R.model3dRecordExtra({file:{name:'o.json',how:'opened'},current:false,project}),{savedFile:null,openedFile:'o.json',openedCurrent:false,project});
 // R3: a project file brought back by a restore keeps the record's save (its time): still a saved file, so the
 // next record says "newer than s.json, saved here F" (string 4), not "as opened"; without a time it was opened
 assert.deepEqual(R.model3dRecordExtra({file:{name:'s.json',how:'recovered',savedAt:'2026-11-29T02:00:00Z'},current:false,project}),
  {savedFile:{name:'s.json',savedAt:'2026-11-29T02:00:00Z',current:false},openedFile:null,openedCurrent:null,project});
 assert.deepEqual(R.model3dRecordExtra({file:{name:'o.json',how:'recovered'},current:true,project}),{savedFile:null,openedFile:'o.json',openedCurrent:true,project});
});
test('R2a: the footer: unsaved names browser recovery; saved stays as it is',()=>{
 assert.equal(R.model3dFooter({saved:false,recovery:null}),'3D model · not saved to a file');
 assert.equal(R.model3dFooter({saved:false,recovery:'kept'}),'3D model · not saved to a file · kept for recovery in this browser');
 assert.equal(R.model3dFooter({saved:false,recovery:'updating'}),'3D model · not saved to a file · updating browser recovery');
 assert.equal(R.model3dFooter({saved:false,recovery:'unavailable'}),'3D model · not saved to a file · browser recovery unavailable');
 assert.equal(R.model3dFooter({saved:true,recovery:'kept'}),'3D model saved in the project file');
});
test('R2a: the restore words',()=>{
 assert.equal(R.restoredModel3dText('Via in a layer stack (3D heat)',2),'Restored Via in a layer stack (3D heat) (2 runs) from this browser, not recomputed.');
 assert.equal(R.restoredModel3dText('Copper via through a slab (3D heat)',0),'Restored Copper via through a slab (3D heat) (no runs) from this browser, not recomputed.');
 assert.equal(R.restoredModel3dText('Via in a layer stack (3D heat)',1),'Restored Via in a layer stack (3D heat) (1 run) from this browser, not recomputed.');
});
test('R2a: keepPrevious before Replace or File › Open: the next 3D write keeps the stored record as an earlier copy',async()=>{
 const db=database(),store=R.model3dRecoveryStore(db),doc=cardDoc('model3d-layer-stack-3d.json');
 store.adopt(await store.load());
 await store.save(rec3d(session3d(doc),'2026-11-29T01:00:00Z'));
 await store.save(rec3d(session3d(doc,[runRecord(1)]),'2026-11-29T01:01:00Z'));
 assert.equal((db.data.get('model3d-earlier')||[]).length,0,'the same piece of work: no earlier copy');
 store.keepPrevious();
 const other=cardDoc('model3d-via-slab-3d.json');
 await store.save(rec3d(session3d(other),'2026-11-29T01:02:00Z'));
 assert.equal(db.data.get('model3d-earlier').length,1);
 assert.equal(db.data.get('model3d-earlier')[0].session,session3d(doc,[runRecord(1)]),'the earlier copy is the record before Replace');
 assert.equal(db.data.get('latest'),undefined,'2D keys untouched');
});
// ---- R2b: several tabs (4.4) ----
test('R2b: the footer after another tab\'s write; the review words are the 2D replace-review dialog\'s, with "3D model" for "notebook"',()=>{
 assert.equal(R.model3dFooter({saved:false,recovery:'conflict'}),'3D model · not saved to a file · browser recovery changed in another tab');
 assert.equal(R.model3dFooter({saved:true,recovery:'conflict'}),'3D model saved in the project file','saved: as before');
 const w=R.model3dReviewWords({prior:'2 runs · 11/29/2026, 10:00:00 AM',runs:1,title:'Via in a layer stack (3D heat)'});
 assert.equal(w.title,'Replace browser recovery?');
 assert.equal(w.description,'This replaces the shared 3D recovery snapshot for this browser and server address. Save either 3D model to a session file first if you need both. Current inputs, results and Undo stay in this tab.');
 assert.deepEqual(w.rows,[['Stored recovery','2 runs · 11/29/2026, 10:00:00 AM'],['Replace with','1 run · Via in a layer stack (3D heat)'],['Current inputs and Undo','Kept'],['Other tabs','Their next automatic save will detect this replacement']]);
 assert.deepEqual([w.keep,w.replace,w.cancelled],['Keep stored recovery','Replace browser recovery','Browser recovery replacement cancelled. Both 3D models kept.']);
 assert.equal(R.model3dReviewWords({prior:null,runs:0,title:'T'}).rows[0][1],'No stored 3D model');
 assert.equal(R.model3dReviewWords({prior:null,runs:0,title:'T'}).rows[1][1],'no runs · T');
});
test('R2b: a write after another tab\'s is refused (recovery-conflict), writes nothing, and a reviewed replacement wins',async()=>{
 const db=database(),doc=cardDoc('model3d-layer-stack-3d.json');
 const A=R.model3dRecoveryStore(db),B=R.model3dRecoveryStore(db);
 A.adopt(await A.load());await A.save(rec3d(session3d(doc,[runRecord(1)]),'2026-11-29T01:00:00Z'));
 const aText=db.data.get('model3d').session;
 B.adopt(await B.load());await B.save(rec3d(session3d(doc,[runRecord(2)]),'2026-11-29T01:01:00Z'));
 assert.equal(db.data.get('model3d-earlier')[0].session,aText,'B\'s first write keeps A\'s last session');
 const before=snapshot(db,['model3d','model3d-earlier','latest','earlier']);
 await assert.rejects(()=>A.save(rec3d(session3d(doc,[runRecord(3)]),'2026-11-29T01:02:00Z')),e=>e.code==='recovery-conflict');
 assert.equal(snapshot(db,['model3d','model3d-earlier','latest','earlier']),before,'nothing written');
 const auto=new NR.NotebookAutosave(A,{setTimer:()=>1,clearTimer:()=>{}});      // the timer never fires: replaceReviewed's flush writes
 await auto.replaceReviewed(await A.load(),'s',()=>session3d(doc,[runRecord(3)]));
 assert.equal(db.data.get('model3d').session,session3d(doc,[runRecord(3)]));
 assert.equal(db.data.get('latest'),undefined,'2D keys untouched');
});

// R2c (4.3): over the 16 MiB limit the record leaves out some maps; the footer names those runs and
// Messages says so once. The capture the tab schedules (model3dRecoveryMake) hands the left-out runs and
// the words to NotebookAutosave as its 2D capture does (make.dropped, make.note).
test('R2c: the words when maps are left out: the footer and the one message',()=>{
 assert.equal(R.notKeptMessage(['Run 1']),'Save the project to keep the result maps: browser recovery keeps only the runs\' values.');
 // the same line whichever runs are left out, so that a new run does not say it again
 assert.equal(R.notKeptMessage(['Run 1','Run 2']),R.notKeptMessage(['Run 1']));
 assert.equal(R.notKeptMessage([]),'');
 assert.equal(R.model3dFooter({saved:false,recovery:R.notKeptText(['Run 1'])}),
  '3D model · not saved to a file · kept for recovery in this browser without the maps of Run 1');
});
test('R2c: the capture hands the left-out runs and the message to the autosave; under the limit, none',async()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json'),big=Array.from({length:10},(_,i)=>bigRecord(i));
 const states=[];const db=database(),store=R.model3dRecoveryStore(db);store.adopt(await store.load());
 const auto=new NR.NotebookAutosave(store,{onState:s=>states.push(s),setTimer:()=>1,clearTimer:()=>{}});
 const over=R.model3dRecoveryMake(doc,big,{shown:9});
 auto.schedule('over',over);await auto.flush();
 const saved=states.find(s=>s.phase==='saved');
 assert.deepEqual(saved.dropped,['Run 1'],'Run 10 shown, then 9, 8, …: Run 1 does not fit');
 assert.equal(saved.note,'Save the project to keep the result maps: browser recovery keeps only the runs\' values.');
 assert.equal(db.data.get('model3d').session,R.model3dRecoveryText(doc,big,{shown:9}).text);
 assert.ok(Buffer.byteLength(db.data.get('model3d').session,'utf8')<=LIMIT);
 states.length=0;
 auto.schedule('under',R.model3dRecoveryMake(doc,[runRecord(0)],{shown:0}));await auto.flush();
 const under=states.find(s=>s.phase==='saved');assert.deepEqual(under.dropped,[]);assert.equal(under.note,'');
 const refused=R.model3dRecoveryMake(doc,[runRecord(0)],{shown:0,limit:2000});
 assert.throws(()=>refused(),e=>e.code==='recovery-over-limit');
});

// R3 (4.6): the Library offers the 3D record as its own piece of work: #resume-model3d with its detail
// line (strings 1-6 of resumeDetail), earlier 3D copies under "Earlier copies in this browser (N)" with
// the 2D ones, and the 3D card's line. The button is primary only when the box has no 2D piece.
const at='2026-12-06T09:00:00.000Z',when=t=>'T'+t.slice(11,16);
test('R3: the 3D offer\'s item from a stored record: title, runs, names and its file',()=>{
 const doc=cardDoc('model3d-layer-stack-3d.json'),offer=R.readModel3dRecovery(rec3d(session3d(doc,[runRecord(1),runRecord(2)]),at)).offer;
 assert.deepEqual(R.model3dOfferItem(offer,'Via in a layer stack (3D heat)'),{title:'Via in a layer stack (3D heat)',runs:2,names:['Run 1','Run 2'],savedAt:at,file:null,fileCurrent:null,fileSavedAt:null});
 const saved=R.model3dOfferItem({...offer,savedFile:{name:'p.json',savedAt:'2026-12-06T08:00:00.000Z',current:true}},'X');
 assert.deepEqual([saved.file,saved.fileCurrent,saved.fileSavedAt],['p.json',true,'2026-12-06T08:00:00.000Z']);
 const opened=R.model3dOfferItem({...offer,openedFile:'q.json',openedCurrent:false},'X');
 assert.deepEqual([opened.file,opened.fileCurrent,opened.fileSavedAt],['q.json',false,null]);
});
test('R3: the 3D offer\'s words: the button, its detail (strings 1-6), earlier copies and the card line',()=>{
 const item={title:'Via in a layer stack (3D heat)',runs:2,names:['Run 1','Run 2'],savedAt:at,file:null,fileCurrent:null,fileSavedAt:null};
 const out=A.model3dResumeChoices(item,[{...item,runs:0,names:[],index:0}],when);
 assert.equal(out.piece.label,'Restore from this browser: Via in a layer stack (3D heat) · 2 runs · Run 1, Run 2');
 assert.equal(out.piece.detail,'Kept in this browser T09:00 · not saved to a file');
 assert.deepEqual(out.earlier,[{index:0,label:'Restore Via in a layer stack (3D heat) · no runs',detail:'Older copy · kept in this browser T09:00 · not saved to a file'}]);
 assert.equal(A.model3dResumeChoices({...item,runs:0,names:[]},[],when).piece.label,'Restore from this browser: Via in a layer stack (3D heat) · no runs');
 const file={file:'p.json',fileSavedAt:'2026-12-06T08:00:00.000Z'};
 assert.equal(A.model3dResumeChoices({...item,...file,fileCurrent:true},[],when).piece.detail,'Kept in this browser T09:00 · same as p.json, saved T08:00','string 2');
 assert.equal(A.model3dResumeChoices({...item,...file,fileCurrent:false},[],when).piece.detail,'Kept in this browser T09:00 · newer than p.json, saved here T08:00','string 4');
 assert.equal(A.model3dResumeChoices(null,[],when).piece,null);
 assert.equal(A.model3dCardKeptText(2),'Kept in this browser · 2 runs · Restore at the top of the page');
 assert.equal(A.model3dCardKeptText(0),'Kept in this browser · no runs · Restore at the top of the page');
});
// a small DOM for renderApplications (the parts it uses)
function fakeDocument(){
 const make=tag=>{const el={tagName:tag.toUpperCase(),children:[],dataset:{},attributes:{},style:{},className:'',textContent:'',
  append(...c){for(const x of c)if(x&&typeof x==='object')this.children.push(x);},after(x){this.parent?.children.splice(this.parent.children.indexOf(this)+1,0,x);},
  replaceChildren(...c){this.children=[];this.append(...c);},setAttribute(k,v){this.attributes[k]=v;},addEventListener(){},
  querySelector(sel){return all(this).find(e=>match(e,sel))||null;},querySelectorAll(sel){return all(this).filter(e=>match(e,sel));}};return el;};
 const all=el=>el.children.flatMap(c=>[c,...all(c)]);
 const match=(e,sel)=>sel.startsWith('#')?e.id===sel.slice(1):sel.startsWith('[data-')?Object.keys(e.dataset).some(k=>sel===`[data-${k.replace(/[A-Z]/g,m=>'-'+m.toLowerCase())}]`):e.className.split(' ').includes(sel.replace(/^\./,''));
 return {createElement:make,createTextNode:t=>({textContent:t}),getElementById:()=>null};
}
test('R3: the box: #resume-model3d after the 2D pieces, primary only without them; earlier copies counted together',()=>{
 const prev=globalThis.document;globalThis.document=fakeDocument();
 try{
  const item={title:'Via in a layer stack (3D heat)',runs:1,names:['Run 1'],savedAt:at,file:null,fileCurrent:null,fileSavedAt:null};
  const m3={latest:item,earlier:[{...item,index:0}],onRestore(){},onEarlier(){},onStartNew(){}};
  let host=document.createElement('div');host.ownerDocument=document;
  A.renderApplications(host,null,null,{model3d:m3});
  const own=host.querySelector('#resume-model3d');
  assert.ok(own,'offered without a 2D piece');assert.equal(own.className,'primary');
  assert.equal(own.textContent,'Restore from this browser: Via in a layer stack (3D heat) · 1 run · Run 1');
  assert.equal(host.querySelector('#resume-model3d-detail').textContent,'Kept in this browser '+A.offerTime(at)+' · not saved to a file');
  assert.equal(host.querySelector('#earlier-copies').children[0].textContent,'Earlier copies in this browser (1)');
  const twoD={latest:{model:'Optical waveguide',runs:2,names:['Run 1','Run 2'],savedAt:at},earlier:[{model:'Optical waveguide',runs:1,names:['Run 1'],savedAt:at,index:0}],onLatest(){},onEarlier(){},onStartNew(){}};
  host=document.createElement('div');host.ownerDocument=document;
  A.renderApplications(host,twoD,null,{model3d:m3});
  const ids=host.querySelectorAll('.resume-piece').map(p=>p.children[0].id).filter(Boolean);
  assert.deepEqual(ids,['resume-newest','resume-model3d']);
  assert.notEqual(host.querySelector('#resume-model3d').className,'primary');
  assert.equal(host.querySelector('#earlier-copies').children[0].textContent,'Earlier copies in this browser (2)');
  host=document.createElement('div');host.ownerDocument=document;
  A.renderApplications(host,null,null,{});
  assert.equal(host.querySelector('#resume-box'),null,'nothing stored: no box');
 }finally{globalThis.document=prev;}
});
