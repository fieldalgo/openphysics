// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7c in Studio (docs/packages/simcase/cad_stage7c.md section 1.5): the session's contact rows and
// flags, the warning before a run (CAD_CONTACT_UNCONFIRMED, which never blocks), and the rows' choices.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const fixture=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8'));
const box=(id,d=100)=>({id,measure:{bbox:{min:[0,0,0],max:[d/Math.sqrt(3),d/Math.sqrt(3),d/Math.sqrt(3)]}}});
const reply=pairs=>({ok:true,protocol:10,bodies:[...new Set(pairs.flatMap(([a,b])=>[a,b]))].map(id=>box(id)),
 contacts:pairs.map(([a,b,ps])=>({bodies:[a,b],tag:`~${a}|${b}`,area_mm2:ps.reduce((s,p)=>s+p.area_mm2,0),faces:[],patches:ps}))});
const patch={area_mm2:100,centroid_mm:[5,5,10],normal:[0,0,1],surface:'plane'};

test('the session flags changed and ambiguous rows until confirmed, and inert entries after a reopen',async()=>{
 const C=await import(root+'workspace-cad-contacts.mjs');
 const s=C.createCadContactSession(),doc=fixture();
 s.afterMatch([{before:'~inst4:body3|inst5:body3',after:'~inst4:body3|inst5:body3',status:'changed',state:'separated',area_before_mm2:100,area_after_mm2:90},
  {before:null,after:'~inst3:body3|inst4:body3',status:'appeared',state:'bonded',area_before_mm2:null,area_after_mm2:50}],doc);
 assert.deepEqual(s.flags(),[{contact:'~inst4:body3|inst5:body3',status:'changed',state:'separated'}]);
 const w=C.cadContactWarning(s.flags());
 assert.deepEqual(w,{code:'CAD_CONTACT_UNCONFIRMED',params:{pairs:[{contact:'~inst4:body3|inst5:body3',status:'changed',state:'separated'}]}});
 assert.match(C.cadContactWarningText(w).en,/~inst4:body3\|inst5:body3 changed → separated/);
 assert.match(C.cadContactWarningText(w).ko,/바뀜 → 분리/);
 // the rows: flagged first
 assert.deepEqual(C.contactRows(s).map(r=>[r.tag,r.flagged]),[['~inst4:body3|inst5:body3',true],['~inst3:body3|inst4:body3',false]]);
 s.confirm('~inst4:body3|inst5:body3');assert.deepEqual(s.flags(),[]);assert.equal(C.cadContactWarning(s.flags()),null);
 // a later change that brings it back into question flags it again
 s.afterMatch([{before:'~inst4:body3|inst5:body3',after:'~inst4:body3|inst5:body3',status:'ambiguous',state:'separated',area_before_mm2:100,area_after_mm2:100}],doc);
 assert.equal(s.flags()[0].status,'ambiguous');
 // a reopen: only the entries whose bodies do not touch, inert, state none
 s.reopen(doc,reply([]));
 assert.deepEqual(s.flags(),[{contact:'~inst4:body3|inst5:body3',status:'inert',state:'none'}]);
 assert.match(C.cadContactWarningText(C.cadContactWarning(s.flags())).en,/inert → no effect/);
 // Remove (setInterfaceState bonded deletes the entry): refresh drops the flag
 s.refresh({...doc,interfaces:[]},reply([]));assert.deepEqual(s.flags(),[]);
 // or the bodies touch again
 s.reopen(doc,reply([]));s.refresh(doc,reply([['inst4:body3','inst5:body3',[patch]]]));assert.deepEqual(s.flags(),[]);
});


test('a before-only ambiguous row is listed flagged, with no pair after it',async()=>{
 const C=await import(root+'workspace-cad-contacts.mjs');
 const s=C.createCadContactSession(),doc=fixture();
 s.afterMatch([{before:'~inst4:body3|inst5:body3',after:null,status:'ambiguous',state:'none',area_before_mm2:100,area_after_mm2:null}],doc);
 const rows=C.contactRows(s);
 assert.deepEqual(rows.map(r=>[r.tag,r.status,r.flagged]),[['~inst4:body3|inst5:body3','ambiguous',true]]);
});

test('a dropped separated entry of an ambiguous pair stays flagged for the session, and the save prompt names it',async()=>{
 const C=await import(root+'workspace-cad-contacts.mjs');
 const s=C.createCadContactSession(),doc={...fixture(),interfaces:[]};
 assert.equal(C.contactSavePrompt(s),null,'nothing flagged: no prompt');
 s.afterMatch([{before:'~inst4:body3|inst5:body3',after:null,status:'ambiguous',state:'none',area_before_mm2:100,area_after_mm2:null}],doc,[['inst4:body3','inst5:body3']]);
 assert.equal(s.rows()[0].dropped,true);
 s.refresh(doc,reply([]));
 assert.deepEqual(s.flags(),[{contact:'~inst4:body3|inst5:body3',status:'ambiguous',state:'none'}],'still warned before every run');
 const p=C.contactSavePrompt(s);
 assert.match(p.en,/~inst4:body3\|inst5:body3 ambiguous → no effect \(separated entry dropped\)/);
 assert.match(p.en,/not flagged again after the document is reopened\. Save anyway\?$/);
 assert.match(p.ko,/분리 항목 삭제됨/);
 // a reopen cannot derive it again: the document no longer holds the entry
 s.reopen(doc,reply([]));assert.deepEqual(s.flags(),[]);
});

test('Results says which unconfirmed pairs a run used, and nothing for a run without them',async()=>{
 const C=await import(root+'workspace-cad-contacts.mjs');
 const t=C.unconfirmedRunText({versions:{},unconfirmed_contacts:[{contact:'~a|b',status:'ambiguous',state:'bonded'}]});
 assert.deepEqual(t,{en:'Run with contacts not confirmed: ~a|b ambiguous → bonded (default).',ko:'확인하지 않은 접촉으로 실행함: ~a|b 모호함 → 접합(기본값).'});
 assert.equal(C.unconfirmedRunText({versions:{}}),null);
});

test('each history entry keeps its contact flags: Undo and Redo bring them back with the document',async()=>{
 const C=await import(root+'workspace-cad-contacts.mjs'),M=await import(root+'workspace-model3d-history.mjs');
 const doc=fixture(),h=new M.Model3dHistory(doc,undefined,null),s=C.createCadContactSession();
 // the opened document: no flags, kept in its entry
 s.reopen(doc,reply([['inst4:body3','inst5:body3',[patch]]]));h.setState({contacts:s.snapshot()});
 assert.deepEqual(s.flags(),[]);
 // a replacement flags a changed pair, in the new entry
 const next={...doc,name:'Replaced'};h.record(next,{en:'Replace',ko:'교체'});
 s.afterMatch([{before:'~inst4:body3|inst5:body3',after:'~inst4:body3|inst5:body3',status:'changed',state:'separated',area_before_mm2:100,area_after_mm2:70}],next);
 h.setState({contacts:s.snapshot()});
 assert.equal(s.flags().length,1);
 // Undo: the opened entry's flags
 h.undo();s.restore(h.state.contacts);assert.deepEqual(s.flags(),[]);assert.deepEqual(s.rows(),[]);
 // Redo: the replacement's flags and rows
 h.redo();s.restore(h.state.contacts);
 assert.deepEqual(s.flags(),[{contact:'~inst4:body3|inst5:body3',status:'changed',state:'separated'}]);
 assert.equal(s.rows()[0].area_after_mm2,70);
 // a snapshot is a copy: confirming later does not change the stored entry
 s.confirm('~inst4:body3|inst5:body3');assert.equal(h.state.contacts.flags.length,1);
 // a new entry after Undo discards the Redo branch's state with its document
 h.undo();h.record({...doc,name:'Other'},null);assert.equal(h.state,null);assert.equal(h.canRedo,false);
});

test('the history keeps a state per entry beside the labels, and trims it with them',async()=>{
 const M=await import(root+'workspace-model3d-history.mjs');
 const h=new M.Model3dHistory({n:0},3,null);
 h.setState('s0');
 for(let n=1;n<=3;n++){h.record({n},null);h.setState('s'+n);}
 assert.equal(h.length,3);assert.equal(h.state,'s3');
 h.undo();assert.equal(h.state,'s2');h.undo();assert.equal(h.state,'s1');assert.equal(h.canUndo,false);
 const r=h.revision;h.setState('x');assert.equal(h.revision,r,'setting the state is not a change of the document');
});
