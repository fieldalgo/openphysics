// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Save of a 3D model over 16 MiB (S16). Pre-registered checks (fixed before implementation;
// never loosened; decided 2026-11-29):
// - S16-1: ten card 1 records at 6.4 um, Run 10 (and Run 4) shown: Keep writes at most 16,777,216
//   bytes, maps kept for the shown run then the newest while they fit, the rest values-only; the
//   question and the notices name the runs without maps.
// - S16-3: card 1 at 40 um with 0, 1 and 10 runs, card 2 with 0 and 1: the text is byte for byte
//   writeModel3dSession's, the project entry digest unchanged, no question.
// (S16-2, the file read back and Compare, and S16-4, the full Node run, are reported with the PR.)
//
// The 6.4 um record is measured, not committed in full: on main 2b101aa (Linux, Python 3.12) card 1
// (model3d-layer-stack-3d.json) with mesh.element_size "6.4 um" was run through POST
// /api/model3d/run with the TestClient, and GET /api/model3d/runs/{id}/record with and without
// ?maps=not kept was saved (468,472 tetrahedra, 89,302 nodes, 47,317 surface triangles, 23,510
// surface nodes). The values-only record is committed
// (studio_session_fixtures/model3d-run-record-6.4um-values-only.json); its map is synthesised here
// to the measured length: base64 strings of the measured sizes (temperature 4 x 23,510 bytes,
// positions 12 x 23,510, indices 12 x 47,317, triangle faces and regions 4 x 47,317 each), the face
// list of the 40 um fixture, and the positions padded so that the record's compact text is the
// measured 1,771,241 bytes (the values-only one is 2,522). The sizes asserted below are those of
// our own writer on these synthetic maps.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const {createHash}=require('node:crypto');const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let SV,M,N,PF,R;
before(async()=>{
 SV=await import(STATIC+'workspace-model3d-save.mjs');M=await import(STATIC+'workspace-model3d-session.mjs');
 N=await import(STATIC+'workspace-notebook.mjs');PF=await import(STATIC+'workspace-project-file.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');
});
const LIMIT=16777216,RECORD_BYTES=1771241,VALUES_ONLY_BYTES=2522;
const json=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const cardDoc=name=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,name),'utf8'));
const len=text=>Buffer.byteLength(text,'utf8');
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const withId=(r,i)=>{const c=structuredClone(r),id='h3d-'+(0xa00000000000+i).toString(16);c.run=id;c.values.run=id;if(c.surface)c.surface.run=id;return c;};
// the measured 6.4 um record with a synthetic map of the measured length
function record64(){
 const bare=json('model3d-run-record-6.4um-values-only.json'),skeleton=json('model3d-run-record.json').surface;
 const {surface_nodes:n,surface_triangles:t}=bare.counts,b64=(bytes,fill)=>Buffer.alloc(bytes,fill).toString('base64');
 const surface={component:skeleton.component,unit:skeleton.unit,origin_m:skeleton.origin_m,faces:skeleton.faces,regions:skeleton.regions,region_names:skeleton.region_names,
  counts:{faces:22,triangles:t,vertices:n,edges:70823},positions:b64(12*n,1),indices:b64(12*t,2),triangle_faces:b64(4*t,3),triangle_regions:b64(4*t,4),ok:true,run:bare.run,
  temperature:b64(4*n,5),temperature_min:{value:300.0,unit:'K'},temperature_max:{value:1174.7133525901502,unit:'K'}};
 const {maps,counts,...rest}=bare,kept={...rest,maps:'kept',surface};
 const short=RECORD_BYTES-len(JSON.stringify(kept));
 assert.ok(short>=0&&short%4===0,`padding ${short}`);
 kept.surface.positions+='A'.repeat(short);
 assert.equal(len(JSON.stringify(kept)),RECORD_BYTES);
 return kept;
}
const card64=()=>{const d=cardDoc('model3d-layer-stack-3d.json');d.mesh.element_size='6.4 um';return d;};
const ten=()=>{const r=record64();return Array.from({length:10},(_,i)=>withId(r,i));};

test('S16-1: the measured 6.4 um record and its values-only form',()=>{
 const kept=record64(),bare=R.valuesOnlyRecord(kept);
 assert.equal(JSON.stringify(bare),JSON.stringify(json('model3d-run-record-6.4um-values-only.json')),'the browser\'s form is the server\'s');
 assert.equal(len(JSON.stringify(bare)),VALUES_ONLY_BYTES);
});

test('S16-1: ten 6.4 um runs: Save asks, then Keep writes at most 16 MiB without the map of Run 1',()=>{
 const doc=card64(),runs=ten();
 assert.throws(()=>M.writeModel3dSession(doc,null,runs),/The 3D model is 18 MB, over the 16 MiB session limit\./,'today\'s refusal');
 const ask=SV.model3dSaveText(doc,runs,{shown:9});
 // both sizes grew by 52 bytes when the card took its via mesh control ("select": "via", 4 um), in the document each run keeps
 assert.deepEqual(ask,{ok:false,bytes:17713659,notKept:[1],question:'Session is 18 MB; the limit is 16 MiB. Keep the maps that fit and save Run 1 without its surface map? It keeps its temperatures, heat rates and mesh counts; Recompute brings a map back.'});
 assert.equal(SV.MODEL3D_KEEP_TEXT,'Keep the maps that fit');
 for(const [shown,keptRuns] of [[9,[10,9,8,7,6,5,4,3,2]],[3,[4,10,9,8,7,6,5,3,2]],[null,[10,9,8,7,6,5,4,3,2]]]){
  const out=SV.model3dSaveText(doc,runs,{shown,keep:true});
  assert.equal(out.ok,true);assert.equal(out.bytes,15944940);assert.equal(len(out.text),out.bytes);assert.ok(out.bytes<=LIMIT);
  assert.deepEqual(out.notKept,[1]);
  const read=M.readModel3dSession(JSON.parse(out.text));
  assert.deepEqual(read.runs.map((r,i)=>r.maps==='kept'?i+1:null).filter(Boolean).sort((a,b)=>a-b),[...keptRuns].sort((a,b)=>a-b),String(shown));
  assert.equal(read.runs[0].maps,'not kept');assert.deepEqual(read.runs[0].counts,{surface_nodes:23510,surface_triangles:47317});
 }
 assert.equal(SV.mapsNotKeptText([1]),' Maps not kept for Run 1; its temperatures, heat rates and mesh counts were.');
 assert.equal(SV.mapsNotKeptText([1,2]),' Maps not kept for Runs 1 and 2; their temperatures, heat rates and mesh counts were.');
 assert.equal(SV.mapsNotKeptText([]),'');
});

test('S16-1: the prefix rule: a later run is written without its map even when its smaller map would fit',()=>{
 const doc=card64(),big=record64();big.surface.positions+='A'.repeat(4*40000);   // a 1.93 MB record
 const runs=[withId(json('model3d-run-record.json'),0),...Array.from({length:9},(_,i)=>withId(big,i+1))];   // Run 1 small (98 KB)
 const out=SV.model3dSaveText(doc,runs,{shown:9,keep:true});
 assert.equal(out.ok,true);assert.ok(out.bytes<=LIMIT);
 // Runs 10 to 3 fit (eight big maps); Run 2's does not, so Run 2 and Run 1 are written without maps,
 // although Run 1's 96 KB map alone would have fitted
 assert.deepEqual(out.notKept,[1,2]);
 const read=M.readModel3dSession(JSON.parse(out.text));
 assert.deepEqual(read.runs.map(r=>r.maps),['not kept','not kept',...Array(8).fill('kept')]);
 const withSmall=runs.map((r,i)=>i===0||i>=2?r:R.valuesOnlyRecord(r));
 assert.ok(len(M.writeModel3dSession(doc,null,withSmall))<=LIMIT,'Run 1\'s map would have fitted');
});

test('S16-3: at the card sizes nothing is dropped and the bytes are today\'s',()=>{
 for(const [card,file,counts] of [['layer-stack-3d','model3d-layer-stack-3d.json',[0,1,10]],['via-slab-3d','model3d-via-slab-3d.json',[0,1]]]){
  const doc=cardDoc(file);
  for(const n of counts){
   const runs=Array.from({length:n},(_,i)=>withId(json('model3d-run-record.json'),i));
   const today=M.writeModel3dSession(doc,null,runs),out=SV.model3dSaveText(doc,runs,{shown:n?0:null});
   assert.equal(out.ok,true);assert.equal('question' in out,false);assert.deepEqual(out.notKept,[]);
   assert.ok(Buffer.from(out.text).equals(Buffer.from(today)),`${card}, ${n} runs`);
   const entry=text=>PF.projectEntry({id:'m3',kind:'model3d',title:doc.name,card,text}).digest;
   assert.equal(entry(out.text),entry(today));assert.equal(entry(out.text),'sha256:'+sha(today));
   assert.equal(N.parseSession(out.text).runs.length,n);
  }
 }
 // card 1 at 40 um with ten runs, as measured: 981,736 bytes on main 2b101aa (server records)
});

test('S16-1: the project saved notice names the 3D runs saved without maps; the other models keep their words',()=>{
 const models=[{title:'Via in a layer stack (3D heat)',parts:['the 3D model']}];
 const say=notKept=>PF.projectSavedNotice({name:'p.json',file:'p.json',via:'picker',models,notKept});
 assert.ok(say([{title:'Via in a layer stack (3D heat)',kind:'model3d',runs:[1]}]).endsWith(' Via in a layer stack (3D heat) keeps values only for Run 1, without maps.'));
 assert.ok(say([{title:'Heated silicon waveguide',kind:'multiphysics',runs:[2]}]).endsWith(' Heated silicon waveguide keeps values only for Run 2, without maps.'));
 assert.ok(say([{title:'Optical waveguide',kind:'workspace',runs:[3]}]).endsWith(' Optical waveguide keeps values only for Run 3, without fields.'));
});

// This test guards source strings of the wiring only. The behaviour (the 16 MiB question, Keep, Cancel,
// a failed write, and Save and replace waiting for them) is checked in a real browser by
// tools/studio_browser/model3d_overflow_browser.mjs (B1a-B1f).
test('S16-1: File › Save and the project save use the 3D save text; the dialog has the 3D Keep words',()=>{
 const app=fs.readFileSync(path.join(STATIC_DIR,'workspace-app.mjs'),'utf8'),view=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8');
 assert.ok(!app.includes('m3View.sessionText()'),'no path writes the 3D session without the 16 MiB rule');
 assert.equal(app.split('model3dSaveText(m3View.document(),m3View.records(),{shown:m3View.shownRun(),').length-1,2,'session Save and project Save');
 assert.ok(app.includes("askProjectOverflow(m,out.question,'model3d',{saveAs,keep})"));
 assert.ok(app.includes("setOverflowKeepText('model3d')"));
 assert.ok(app.includes("multi==='model3d'?MODEL3D_KEEP_TEXT:multi?'Keep maps for selected and pinned runs':'Keep fields for selected and pinned runs'"),'the other models\' Keep words are unchanged');
 assert.ok(app.includes('notKept:out.notKept,mark:()=>{m3Slot().savedRuns=ids;}'));
 assert.ok(app.includes('.then(r=>notice(model3dSessionSaveNotice(r,out.notKept,savedWhere)))'),'the 3D session Save says what happened');
 assert.ok(view.includes('shownRun:()=>heat.shown,'));
});

test('the 3D session Save says what happened: the saved line, or the not-written message',async()=>{
 const F=await import(STATIC+'workspace-files.mjs');
 const where=r=>`Saved to ${r.name}`;
 assert.equal(SV.model3dSessionSaveNotice({written:true,name:'via.json',via:'picker',after:''},[1],where),'Saved to via.json. Maps not kept for Run 1; its temperatures, heat rates and mesh counts were.');
 assert.equal(SV.model3dSessionSaveNotice({written:true,name:'via.json',via:'picker',after:''},[],where),'Saved to via.json.');
 for(const result of [{status:'cancelled'},{status:'failed',name:'via.json',error:'disk full',fresh:false},{status:'other'}]){
  const message=F.notWrittenNotice(result,{saveAs:false});
  assert.equal(SV.model3dSessionSaveNotice({written:false,message},[1],where),message);
 }
 assert.equal(SV.model3dSessionSaveNotice({written:false,message:'Save cancelled; nothing was written.'},[],where),'Save cancelled; nothing was written.');
});

test('S16-2: a file saved with Keep reads back; Compare on a run without its map says to recompute',async()=>{
 const C=await import(STATIC+'workspace-model3d-compare.mjs');
 const doc=card64(),runs=ten(),out=SV.model3dSaveText(doc,runs,{shown:9,keep:true});
 const entry=PF.projectEntry({id:'m3',kind:'model3d',title:'Via in a layer stack (3D heat)',card:'layer-stack-3d',text:out.text});
 const file=PF.writeProject({name:'Heater study',savedAt:'2026-11-29T09:00:00.000Z',studio:'0.0.2',active:'m3',entries:[entry]});assert.equal(file.ok,true);
 const model=PF.readProject(file.text).models[0];assert.equal(model.text,out.text);
 for(const read of [N.parseSession(model.text),M.readModel3dSession(JSON.parse(model.text))]){
  assert.equal(read.runs.length,10);
  assert.equal(read.runs[0].maps,'not kept');assert.deepEqual(read.runs[0].counts,{surface_nodes:23510,surface_triangles:47317});
  read.runs.forEach((r,i)=>{for(const k of ['values','document','mesh'])assert.equal(M.canonicalDigest(r[k]),M.canonicalDigest(runs[i][k]),`Run ${i+1} ${k}`);
   assert.equal(r.document_sha256,runs[i].document_sha256);});
 }
 const read=M.readModel3dSession(JSON.parse(model.text));
 const decode=(text,Type)=>new Type(new Uint8Array(Buffer.from(text,'base64')).buffer);
 assert.deepEqual(C.surfaceComparison(read.runs[0],read.runs[1],decode),{notice:null,d:null,why:'Recompute to compare the surface.'});
 assert.deepEqual(C.surfaceComparison(read.runs[1],read.runs[0],decode).why,'Recompute to compare the surface.');
 const both=C.surfaceComparison(read.runs[1],read.runs[2],decode);
 assert.equal(both.notice,null);assert.equal(both.why,'');assert.equal(both.d.delta.length,23510);
 // the view takes the decision from the compare module
 const view=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8');
 assert.ok(view.includes('const {notice,d,why}=surfaceComparison(A,B,decode);'));
 assert.ok(!view.includes("why='Recompute to compare the surface.'"));
});

// S16 (R2, R3): the question names the runs Keep writes without maps, and Keep writes
// nothing the question did not name; the Replace question says when the file lacks maps the tab holds.
test('S16 R3: the size question names every run Keep leaves without its map, and Keep writes only what it named',()=>{
 const doc=card64(),big=record64();big.surface.positions+='A'.repeat(4*40000);   // a 1.93 MB record
 const runs=[withId(json('model3d-run-record.json'),0),...Array.from({length:9},(_,i)=>withId(big,i+1))];
 const ask=SV.model3dSaveText(doc,runs,{shown:9});
 assert.deepEqual(ask.notKept,[1,2]);
 assert.equal(ask.question.split('; the limit is 16 MiB. ')[1],'Keep the maps that fit and save Runs 1 and 2 without their surface maps? They keep their temperatures, heat rates and mesh counts; Recompute brings a map back.');
 const kept=SV.model3dSaveText(doc,runs,{shown:9,keep:true,named:[1,2]});
 assert.equal(kept.ok,true);assert.deepEqual(kept.notKept,ask.notKept,'the runs named are the runs written without maps');
 const read=M.readModel3dSession(JSON.parse(kept.text));
 assert.deepEqual(read.runs.map((r,i)=>r.maps==='not kept'?i+1:null).filter(Boolean),[1,2]);
 // the capped result changed after the question (another run shown): Keep asks again, naming the new runs
 const again=SV.model3dSaveText(doc,runs,{shown:0,keep:true,named:[1,2]});
 assert.equal(again.ok,false);assert.deepEqual(again.notKept,[2]);assert.match(again.question,/save Run 2 without its surface map\?/);
});

test('S16 R2: the Replace question says a file was saved without maps the tab holds',async()=>{
 const W=await import(STATIC+'workspace-model3d.mjs');
 const base={from:'Via in a layer stack (3D heat)',runs:2,file:'untitled-project.json'};
 assert.equal(W.replaceLines({...base,saved:'mapless',mapless:[1]})[1],'It is saved in untitled-project.json without the surface maps of Run 1; if you replace this model, reopening that file gives Run 1 with values only, and Recompute brings its map back.');
 assert.equal(W.replaceLines({...base,saved:'mapless',mapless:[1,2]})[1],'It is saved in untitled-project.json without the surface maps of Runs 1 and 2; if you replace this model, reopening that file gives Runs 1 and 2 with values only, and Recompute brings their maps back.');
 assert.deepEqual(W.openOtherQuestion({...base,to:'Copper via through a slab (3D heat)',saved:'mapless',mapless:[1]}).lines.slice(1),W.replaceLines({...base,saved:'mapless',mapless:[1]}));
});
